"""Deterministic multi-start placement using user geometry only.

This entry point takes no historical positions or simulated fading.
All branches see exactly the same 32 feasible arrays. Scores are the
conditional rate for the fixed geometry. Units are wavelengths and W.
"""
import argparse
import json
from pathlib import Path
import time

from frame import (np,N,M,POWER,LEVELS,SEARCH,CHECK,RESCORE,MA,require,lattice,region,
                   Coherence,Centered,Geometry,FastRate,mobile,sum_rate)
from accelerate import Criterion

BASES=(2,3,5,7,11,13,17,19,23,29,31,37)
STARTS=32
BUDGETS=(1,4,16,STARTS)
TAGS=('weak','strong')


def radical(index,base):
    value=0.
    factor=1./base
    while index:
        index,r=divmod(index,base)
        value+=r*factor
        factor/=base
    return value


def initial(geo):
    """The common lattice followed by the first 31 feasible Halton points."""
    out=[(0,lattice(N,.5))]
    for j in range(1,10000):
        v=(2.*np.array([radical(j,k)for k in BASES])-1.)*geo.b
        if geo.slack(v).min()<0.:continue
        out.append((j,v.reshape(N,2)))
        if len(out)==STARTS:return out
    raise ArithmeticError('insufficient geometric starts')


def make_bank(geo,u,b):
    # One computation of each cheap surrogate per start, then reuse the
    # same positions over the entire physical factor sweep.
    fn=(Coherence(N,u,b,POWER),Criterion('ZF',N,u,b,1000.,POWER))
    records=[]
    for j,t in initial(geo):
        row=dict(index=j)
        for tag,f in zip(TAGS,fn,strict=True):
            a,y=mobile(f,geo,t)
            row[tag]=dict(position=a.tolist(),log=y)
        records.append(row)
    return records


def search_level(geo,u,b,records,db):
    k=10.**(db/10.)
    args=(N,u,b,k,POWER)
    physical=FastRate(*args,SEARCH)
    high=FastRate(*args,CHECK,step=.051)
    row=dict(db=db)
    for tag in TAGS:
        z=np.array([v[tag]['position']for v in records])
        candidate=[physical.at(x,False) for x in z]
        idx=int(np.argmax(candidate))
        a,log=mobile(Centered(physical,z[idx],k),geo,z[idx])
        y=sum_rate(a,u,b,k,POWER,order=RESCORE)
        f,g=high(a)
        m,r,c=geo.residuals(a.ravel(),g)
        require(abs(f-y)<1.e-7 and m>=-2.e-9 and y>=max(candidate)-1.e-6,
                'rescored feasible search')
        row[tag]=dict(scores=candidate,best=idx,position=a.tolist(),log=log,rate=y,
                      margin=m,residual=max(r,c),change=f-y)
    row['chosen']=max(TAGS,key=lambda tag:row[tag]['rate'])
    return row


def solve(geometry,j):
    u=np.asarray(geometry['folded'][j],float)[:M]
    b=np.asarray(geometry['gain'][j],float)[:M]
    geo=Geometry(N,region(N,2.))
    records=make_bank(geo,u,b)
    levels=[search_level(geo,u,b,records,db)for db in LEVELS]
    return dict(layout=j,initial=records,levels=levels)


def run(first,stop,root=MA,budget=None):
    require(0<=first<stop<=100,'layout range')
    geometry=json.loads((root/'inputs/geometry.json').read_bytes())
    begin=time.monotonic()
    for j in range(first,stop):
        yield solve(geometry,j)
        if budget and time.monotonic()-begin>budget:
            return


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--stop',type=int,default=1)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    for r in run(a.first,a.stop):
        path=a.output/('start-%02d.json'%r['layout'])
        with path.open('x',encoding='utf8')as f:
            json.dump(r,f,allow_nan=False,separators=(',',':'))
        for t in r['levels']:
            print(r['layout'],t['db'],t['chosen'],t[t['chosen']]['rate'])
