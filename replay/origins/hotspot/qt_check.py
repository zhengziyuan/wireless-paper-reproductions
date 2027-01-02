"""Check retained active and passive terminals without rerunning the optimizers."""
import csv
import io
import json
from pathlib import Path
import numpy as np
from channel import need,link,config
from screen import settings

HERE=Path(__file__).resolve().parent


def read(p):return json.loads(p.read_bytes())


def inspect(q):
    p,i,j=q['panel'],q['index'],q['draw']
    data=link(config(p,i),j,j+1)
    h,g,r,t=[x[0]for x in data]
    k=16-len(r)
    a=np.asarray(q['path'])
    d=np.asarray(q['diagnostics'])
    need((q['steps'],a.shape,d.shape)==(100,(100,20),(100,4)) and
         np.isfinite(a).all()and np.isfinite(d).all(),'history')
    need(q['minimum']>=.001-1.e-9,'initialization')
    previous=np.r_[q['initial'],a[:-1,1]]
    need(min(a[:,0]-previous)>=-1.e-6 and min(a[:,11]-previous)>=-1.e-6,'active lower bound')
    need(np.max(a[:,3:5])<=1.e-7 and min(a[:,9])>=-1.e-8 and max(a[:,10])<=25+1.e-7,'bounds')
    need(min(a[:,0]-a[:,11])>=-1.e-7 and min(a[:,5]-a[:,17])>=-1.e-6 and
         min(a[:,1]-a[:,17])>=-1.e-7 and min(a[:,2]-a[:,0])>=-1.e-7,'minorant checks')
    need(min(a[:,12:17].ravel())>=0. and max(a[:,12:16].ravel())<=2000 and max(a[:,16])<=1000,
         'Gaussian trials')
    need(max(a[:,14]+a[:,15])<=2000 and max(d[:,3])<1.e-8,'PSD projection')
    need([z['step']for z in q['snapshots']]==[1,20,100],'snapshots')
    err=0.
    for z in q['snapshots']:
        row=a[z['step']-1]
        W=np.asarray(z['W'])
        w=np.roll(W[...,0]+1j*W[...,1],k,axis=1)
        need(abs((abs(w)**2).sum()-row[10])<1.e-7,'power')
        for index,key in enumerate(('old','angles')):
            phi=np.exp(1j*np.array(z[key]))
            c=h.copy()
            for u in range(len(r)):
                c[k+u]+=(r[u]*phi)@g
            y=c@w
            s=y.diagonal().copy()
            np.fill_diagonal(y,0.)
            den=1+(abs(y)**2).sum(axis=1)
            ratio=abs(s)**2/den
            level=np.log2(1+ratio[k:]).sum()
            err=max(err,abs(level-row[index]),abs(ratio[:k].min()-2.-row[9]))
            if index==0:weights=s[k:]/den[k:]
            else:
                value=1.+2.*(weights.conj()*s[k:]).real-abs(weights)**2*den[k:]
                need(min(value)>0.,'log domain')
                err=max(err,abs(np.log2(value).sum()-row[17]))
    need(err<1.e-7,'state replay')
    return dict(panel=p,index=i,draw=j,start=q['initial'],step1=a[0,0],
        before20=a[19,0],after20=a[19,1],before100=a[99,0],after100=a[99,1],
        max_active_gap=a[:,3].max(),max_sdp_gap=a[:,4].max(),minimum_margin=a[:,9].min(),
        power=a[:,10].max(),multiple_columns=int(sum(a[:,6]>1)),
        high_rank=int(a[:,6].max()),max_rounding_gap=max(a[:,5]-a[:,17]),
        changed_by_extra_1000=int(sum(a[:,18]>1.e-7)),largest_gain=max(a[:,18]),
        changed_by_domain=int(sum(a[:,19]>1.e-7)),domain_gain=max(a[:,19]),
        active_retries=int(sum(d[:,0])),lift_retries=int(sum(d[:,1])),
        incumbent_reject=int(sum(d[:,2])),decreases=int(sum(a[:,1]<a[:,0]-1.e-7)),
        root_error=max(d[:,3]),replay=err)


def examples(folder=HERE/'qt'):
    rows=[]
    for j,setting in enumerate(settings()):
        q=read(folder/f'trial-{j:04d}.json')
        need(q['row']==j and setting==(q['panel'],q['index']) and q['draw']==0,'draw zero')
        rows.append(inspect(q))
    buf=io.StringIO()
    w=csv.DictWriter(buf,fieldnames=rows[0],lineterminator='\n')
    w.writeheader();w.writerows(rows)
    return rows,buf.getvalue()


if __name__=='__main__':
    rows,table=examples()
    with (HERE/'qt-examples.csv').open(encoding='utf8')as f:
        expected=list(csv.DictReader(f))
    for q,y in zip(rows,expected,strict=True):
        need(set(y)==set(q)and y['panel']==q['panel'],'identity')
        for key,value in q.items():
            if key!='panel':need(abs(float(y[key])-value)<1.e-9,'entry '+key)
    print(len(rows),'draws checked, maximum discrepancy',max(r['replay'] for r in rows))
