"""Audit corrected trials without revising the archived paired observations."""
import numpy as np
from pathlib import Path
from check_bank import config,link,combine,base_power,rows,settings,need,read,evaluate,\
    downlink,residuals,derivatives,penalty
from channel_tables import export
from instant_solver import P

ROOT=Path(__file__).resolve().parent
FAMILY=('Direct','Random','Joint','Trust','Polished')


def check(row,q,x):
    key=row['method']
    panel,index=row['panel'],row['index']
    i=row['draw']
    need(key in FAMILY and panel==q['panel'] and index==q['index'],'profile')
    cfg=config(panel,index)
    k=16-cfg['user']
    H,G,B,t=link(cfg,i,i+1)
    p=base_power(H,k)
    r=q if key in q['methods']else x
    m=r['methods'][key]
    lost=q['admission']['excluded']
    prev=r['raw'][key][i-sum(n<i for n in lost)]
    need(i not in lost and abs(row['reference']-prev)<1.e-10,'original observation')
    need(i in m['blocked']or i in m['budget'],'flagged')
    a=np.asarray(row['angles'])[None,:]
    w=np.asarray(row['shares'])[None,:]
    price=np.asarray(row['prices'])[None,:]
    need(w.min()>=-1.e-10 and abs(w.sum()-1.)<1.e-8 and price.min()>=-1.e-8,'power shares')
    if key=='Direct':need(np.max(abs(a))==0,'direct')
    if key=='Random':need(np.max(abs(t-a))<1.e-8,'random')
    f=key!='Direct'
    y=evaluate(H,G,B,a,w,p,f)
    z=combine(H,G,B,a)if f else H
    W,rates,margin,power=downlink(z,y,k)
    # Reconstruct each SINR from the complex field and the physical noise.
    gain=abs(z[0]@W[0])**2
    sinr=np.diag(gain)/(1.+(gain*(1.-np.eye(16))).sum(axis=1))
    score=np.log2(1.+sinr[k:]).sum()
    gap,angle=residuals(y,w,key in ('Joint','Polished'))
    err=max(abs(row['rate']-score),abs(score-rates.sum()),max(abs(sinr[:k]-2.)),
            abs(power[0]-P),abs(row['spent']-P),abs(row['margin']-margin[0]),
            abs(row['angle']-angle[0]),abs(row['gap']-gap[0]),np.max(abs(price-y['p'])))
    need(err<1.e-7,'solution')
    phase=row['phase']
    if key=='Trust':
        T=B*np.exp(1j*a[:,None,:])
        _,grad,hess=derivatives(z[:,k:],G,T,penalty(H,k))
        norm=np.linalg.norm(grad)
        cur=np.linalg.eigvalsh(hess).max()
        need(max(abs(phase['norm']-norm),abs(phase['curvature']-cur))<1.e-6,'curvature')
        if phase['passed']:need(max(norm,cur)<1.01e-6,'phase stop')
    else:
        need(phase is None and abs(row['first_gap'])<1.e-6,'same start')
    path=row['path']
    need(len(path)==row['steps']+1 and 0<=row['steps']<=40 and
         abs(path[0]['physical']-prev-row['first_gap'])<1.e-9 and
         abs(path[-1]['physical']-score)<1.e-8 and
         all(a['physical']-b['physical']<1.01e-10 for a,b in zip(path,path[1:])),'path')
    good=max(row['gap'],row['angle'])<=1.e-5
    need((row['status']=='tolerance')==good and
            row['passed']==(good and(phase is None or phase['passed'])),'final status')
    return dict(panel=panel,index=index,method=key,draw=i,
                first='blocked'if i in m['blocked']else 'limit',
                old=prev,initial_delta=row['first_gap'],new=row['rate'],gain=row['rate']-prev,
                iterations=row['steps'],gap=row['gap'],angle=row['angle'],
                phase=phase['passed']if phase else None,exit=row['status'],passes=row['passed'])


def audit(folder=ROOT/'continued',channels=ROOT/'channels'):
    entries=[];means=[];summary={}
    for p,i in settings():
        q,x,_=rows(p,i,channels)
        pending={(k,t)for k in FAMILY
              for r in [(q if k in q['methods']else x)['methods'][k]]
              for t in r['budget']+r['blocked']}
        results=read(folder/f'{p}-{i}.json')
        need(len(results)==len(pending)and pending=={(r['method'],r['draw']) for r in results},'complete set')
        z=[check(r,q,x) for r in results]
        entries+=z
        for key in FAMILY:
            before=(q if key in q['raw']else x)['raw'][key]
            group=[v for v in z if v['method']==key]
            delta=sum(v['gain']for v in group)/len(before)
            count=sum(v['passes']for v in group)
            means.append(dict(panel=p,index=i,scheme=key,n=len(before),original=sum(before)/len(before),
                              flagged=len(group),resolved=count,effect=delta,
                              with_continuation=sum(before)/len(before)+delta))
    for key in FAMILY:
        m=[t for t in means if t['scheme']==key]
        summary[key]=dict(n=sum(t['n']for t in m),flagged=sum(t['flagged']for t in m),
                         resolved=sum(t['resolved']for t in m),
                         largest_change=max(abs(t['effect'])for t in m))
    return dict(summary=summary,tables=dict(recovery=export(entries),effect=export(means)))


if __name__=='__main__':
    result=audit()
    need(result['summary']==read(ROOT/'continued-summary.json'),'summary')
    for k,r in result['tables'].items():
        need(r==(ROOT/f'continued-{k}.csv').read_text('utf8'),'audit '+k)
    print(result['summary'])
