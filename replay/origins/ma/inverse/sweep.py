"""Reoptimize Figure 7 slow ZF where all five fast streams have equal power.

The direct expected-rate branch uses contour.py and is always rescored by
projector.py. No fast draws enter the optimizer. The 10 and 1000 draw
estimates are retained for a paired assessment of sampling effects.
"""
import argparse
import time
import json
from pathlib import Path

from experiment import (N,M,POWER,TAGS,LEVELS,MA,require,load_bank,population,
                        np,baseline,setting,Geometry,region,Criterion,MeanBound,
                        lattice,mobile,bounds,sum_rate,empirical)
from contour import FastRate

SEARCH=48
RESCORE=72
CHECK=96


def single(bank,db,i,order=SEARCH,root=MA):
    source,k=baseline(db,root)
    u,b,raw=population(bank,N,M,[i])
    u,b,raw=u[0],b[0],raw[0]
    incoming=source[i]
    geo=Geometry(N,region(N,2.))
    params=(N,u,b,k,POWER)
    base=Criterion('ZF',*params)
    exact=MeanBound(*params)
    direct=FastRate(*params,order)
    check=FastRate(*params,CHECK,step=.051)
    trials={'fixed':(lattice(N,.5),{}),'original':(incoming,{})}
    for tag,fn in zip(TAGS[2:],(base,exact,direct),strict=True):
        trials[tag]=mobile(fn,geo,incoming)
    fresh=population(bank,N,M,[i],fresh=1000)[2][0]
    record={}
    draws={}
    for tag,(t,log) in trials.items():
        a,c,d,h=bounds(t,u,b,k)
        reference=sum_rate(t,u,b,k,POWER,order=RESCORE)
        value,g=check(t)
        low,v=direct(t)
        margin,residual,comp=geo.residuals(t.ravel(),g)
        previous=empirical(t,u,b,k,raw)
        mc=draws[tag]=empirical(t,u,b,k,fresh)
        require(max(a-c,c-d,d-reference,reference-h)<1.e-7,'bounds')
        require(abs(reference-value)<1.e-7 and abs(low-reference)<5.e-6,'convergence of quadrature')
        require(abs(base(t.ravel())[0]-a)<1.e-7 and margin>=-2.e-9,'matched surrogate and feasibility')
        score=dict(L0=a,L1=c,mean_bound=d,upper=h,rate=reference,
                   order_change=low-reference,check_change=value-reference,
                   gradient_change=float(np.max(abs(g-v))),
                   physical_residual=max(residual,comp),margin=margin,
                   legacy=float(previous.mean()),mc=float(mc.mean()),
                   mc_se=float(mc.std(ddof=1)/np.sqrt(len(mc))))
        record[tag]=dict(position=t.tolist(),log=log,**score)
    for tag,row in record.items():
        diff=draws[tag]-draws['original']
        row['paired_se']=float(diff.std(ddof=1)/np.sqrt(len(diff)))
    require(record['rate']['rate']>=record['original']['rate']-1.e-6,'retained start')
    return dict(db=db,layout=i,key=setting(db),order=order,kappa=k,designs=record)


def run(db,first,stop,order=SEARCH,root=MA,budget=None):
    require(0<=first<stop<=50 and order>=16 and db in LEVELS,'range')
    bank=load_bank(root)
    start=time.monotonic()
    records=[]
    for i in range(first,stop):
        records.append(single(bank,db,i,order,root))
        if budget and time.monotonic()-start>=budget:
            break
    return records


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db',type=int,choices=LEVELS,default=20)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--stop',type=int,default=1)
    p.add_argument('--order',type=int,default=SEARCH)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    data=run(a.db,a.first,a.stop,a.order)
    for r in data:
        print(r['db'],r['layout'],{tag:round(z['rate'],8)for tag,z in r['designs'].items()})
    if a.output:
        with a.output.open('x',encoding='utf8')as f:
            json.dump(data,f,allow_nan=False)
