"""Compare MRT locations with identical fast decisions and check the last power step."""
import json
import csv
import io
import argparse
from pathlib import Path
import numpy as np
from channels import HERE,load_bank,require
from metrics import interval
from user_policy import case,read,settings,replay,evaluate,clustered
from plots import Frame,lane,GREEN,BLUE,RED,PURPLE
from power_challenge import data,newton,polish,TOL


def selected(q):
    return np.where(np.array(q['selected'])[:,None]>0,q['support'],q['amplitude'])


def exceptional(root=HERE):
    bank=load_bank(root)
    for key in settings():
        entry=read(root,'loading/'+key)
        _,a,_=case(key,bank,root)
        for label,h in a.items():
            p=selected(entry[label])
            r,g=replay(h,p)
            for i in np.flatnonzero(g>TOL):
                yield key,label,int(i),h[i],p[i],r[i],g[i]


def refine(root=HERE):
    corrections=[]
    for key,label,i,h,x,v,g in exceptional(root):
        _,c,d=data(h[None])
        w,a,ok=newton(c[0],d[0],x)
        log=dict(first=a,optimizer=0,code=0,last=0)
        if not ok:
            w,b,code=polish(c[0],d[0],w)
            w,it,ok=newton(c[0],d[0],w)
            log.update(optimizer=b,code=code,last=it)
        r,z=replay(h[None],w[None])
        require(r[0]>=v-1.e-9 and z[0]<=TOL,'power continuation')
        corrections.append(dict(key=key,location=label,slot=i,old=v,initial_gap=g,new=r[0],
               gap=z[0],power=w.tolist(),stages=log))
    return corrections


def verify(corrections,root=HERE):
    seen={}
    for e,q in zip(exceptional(root),corrections,strict=True):
        key,label,i,h,x,v,g=e
        need=(q['key'],q['location'],q['slot'])
        require(need==(key,label,i)and need not in seen,'complete list')
        w=np.asarray(q['power'])
        r,t=replay(h[None],w[None])
        y=evaluate(h[None],w[None])
        require(max(abs(y[0]-r[0]),abs(r[0]-q['new']),abs(v-q['old']),
                abs(q['initial_gap']-g),abs(t[0]-q['gap']))<1.e-7,'refit verification')
        require(t[0]<=TOL and q['new']>=q['old']-1.e-9,'accepted')
        seen[need]=q
    rows=[]
    bank=load_bank(root)
    for key in settings():
        t=read(root,'loading/'+key)
        raw,models,ma=case(key,bank,root,True)
        cfg=raw['setup']
        row=dict(key=key,N=cfg['n'],M=cfg['m'],kappa=cfg['kappa'])
        tests={}
        for label,h in models.items():
            x=selected(t[label])
            amp=replay(h,np.asarray(t[label]['amplitude']))[0]
            wl=(abs(h)**2).sum(axis=1)
            z=wl/wl.sum(axis=1,keepdims=True)
            uniform=replay(h,z)[0]
            for (k,side,i),q in seen.items():
                if k==key and side==label:x[i]=q['power']
            r,g=replay(h,x)
            require(max(g)<TOL and np.min(r-amp)>-1.e-8 and max(abs(r-evaluate(h,x)))<1.e-7,'all final states')
            require(np.min(r-uniform)>-1.e-7,'dominates proportional allocation')
            tests[label]=dict(proportional=clustered(uniform),amplitude=clustered(amp),selected=clustered(r))
            row[label+'_max_gap']=float(max(g))
            for name,nums in tests[label].items():row[label+'_'+name]=float(np.mean(nums))
        require(max(abs(tests['mobile']['proportional']-ma))<1.e-7,'same slow choice')
        for name,m,f in [('same_proportional','proportional','proportional'),
                         ('same_selected','selected','selected'),
                         ('as_plotted','proportional','selected'),('earlier','proportional','amplitude')]:
            z=interval(tests['mobile'][m]-tests['fixed'][f])
            row[name]=z['mean']
            row[name+'_se']=z['se']
        rows.append(row)
    return rows


def products(corrections,root=HERE):
    rows=verify(corrections,root)
    file=io.StringIO()
    w=csv.DictWriter(file,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    a=Frame('MA   /   Which gains come from placement?',
        'Figs. 11–12    ·    Movable minus fixed MRT, bit/s/Hz    ·    50 layouts × 10 slots at 1 W',
        'Both matched policies use the same channel, power budget and beam rule at each location. Only the positions differ.',4)
    options=[('same_proportional','Both proportional',GREEN,False),
             ('same_selected','Both optimized',BLUE,False),
             ('as_plotted','Only fixed optimized',RED,True),('earlier','Only fixed QT',PURPLE,'dotted')]
    a.legend([(s,c,d)for k,s,c,d in options])
    for i,(k,n) in enumerate([(100,6),(100,8),(6,6),(6,8)]):
        subset=[q for q in rows if q['N']==n and q['kappa']==k]
        ticks=list(range(1,n))
        require([r['M']for r in subset]==ticks,'full user range')
        series=[lane([(r['M'],r[key])for r in subset],c,d)for key,_,c,d in options]
        a.panel(i,f'N = {n}   ·   κ = {k}','Users',series,ticks,
                list(range(-4,21,4))if k==100 else list(range(-2,9,2)))
    return file.getvalue(),a.close()


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--solve',action='store_true')
    p=cli.parse_args()
    corrections=refine() if p.solve else read(HERE,'loading-repairs')
    sheet,chart=products(corrections)
    def numbers(t):
        return csv.reader(io.StringIO(t))
    for a,b in zip(numbers(sheet),numbers((HERE/'loading-checked.csv').read_text('utf8')),strict=True):
        for x,y in zip(a,b,strict=True):
            if x!=y:require(abs(float(x)-float(y))<1.e-7,'matched rate')
    require((HERE/'plots/loading.svg').read_bytes()==chart.encode(),'matched comparison')
    print('Verified matched controls with',len(corrections),'additional power steps.')
