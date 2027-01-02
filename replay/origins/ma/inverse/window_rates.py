"""Geometry-only upper references at the eleven Figure 7 factors."""
import argparse
import json
from pathlib import Path
import numpy as np
from orthogonal import windows,min_correlation,require
from projector import evaluate
from experiment import N,M,POWER,LEVELS,region,MA,HERE


def run(root=MA,first=0):
    require(first in (0,50),'geometry bank')
    bank=json.loads((root/'inputs/geometry.json').read_bytes())
    box=region(N,2.)
    data=[]
    for j in range(first,first+50):
        u=np.asarray(bank['folded'][j],float)[:M]
        b=np.asarray(bank['gain'][j],float)[:M]
        corr=min_correlation(N,u,box,.5)
        vals=[]
        for db in LEVELS:
            k=10.**(db/10.)
            args=(N,u,b,box,.5,k,POWER)
            x=windows(*args,order=80)
            y=windows(*args,order=112)
            delta=max(float(max(abs(x[key]-y[key])))for key in x)
            orth=evaluate(N,(k*N)*np.eye(M),b*POWER/(M*(1.+k)),96)
            diff=float(max(abs(orth-y['orthogonal'])))
            require(delta<1.e-7 and diff<1.e-7,'reference convergence')
            vals.append(dict(db=db,**{name:v.tolist()for name,v in y.items()},
                             degree_change=delta,independent=diff))
        data.append(dict(layout=j,correlation=corr.tolist(),values=vals))
    return data


def verify(root=MA,folder=HERE,first=0):
    name='reference-window.json' if first==0 else 'reference-other.json'
    old=json.loads((folder/name).read_bytes())
    q=run(root,first)
    for a,b in zip(q,old,strict=True):
        require(a['layout']==b['layout'] and
                np.max(abs(np.array(a['correlation'])-b['correlation']))<1.e-10,'geometry')
        for v,w in zip(a['values'],b['values'],strict=True):
            require(v['db']==w['db'],'Rician factor')
            for k in ('simple','orthogonal','box','spaced','degree_change','independent'):
                require(np.max(abs(np.array(v[k])-w[k]))<1.e-7,'reference values')
    return len(q)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--first',type=int,choices=(0,50),default=0)
    args=parser.parse_args()
    if args.output:
        with args.output.open('x',encoding='utf8')as f:
            json.dump(run(first=args.first),f,separators=(',',':'),allow_nan=False)
    else:print('Verified geometry bounds on',verify(first=args.first),'layouts.')
