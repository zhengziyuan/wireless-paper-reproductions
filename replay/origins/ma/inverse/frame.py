"""Test a K-independent placement and its use as a deterministic warm start.

All alternatives start from the same half-wavelength 2 by 3 array. No
physical trials, edited plots or earlier winning positions enter the solve.
The factor-sweep branches are selected separately at each physical level.
"""
import argparse
import json
from pathlib import Path
import time
from sweep import (np,FastRate,MA,POWER,N,M,LEVELS,Geometry,region,require,mobile,
                   lattice,SEARCH,RESCORE,CHECK,sum_rate)
from limits import Coherence


class Centered:
    """Normalize the objective variation without changing its maximizer."""
    def __init__(self,model,start,k):
        self.m=model.m
        self.model=model
        self.norm=min(1.,k*k)
        self.offset=model.at(start,False)

    def __call__(self,x):
        f,g=self.model(x)
        return (f-self.offset)/self.norm,g/self.norm


def design(bank,i):
    u=np.asarray(bank['folded'][i],float)[:M]
    b=np.asarray(bank['gain'][i],float)[:M]
    geo=Geometry(N,region(N,2.))
    anchor=lattice(N,.5)
    criterion=Coherence(N,u,b,POWER)
    common,log=mobile(criterion,geo,anchor)
    return (u,b,geo,anchor),common,log


def run_case(bank,i):
    (u,b,geo,anchor),common,log=design(bank,i)
    rows=[]
    for j,db in enumerate(LEVELS):
        k=10.**(db/10.)
        params=(N,u,b,k,POWER)
        score=FastRate(*params,SEARCH)
        fine=FastRate(*params,CHECK,step=.051)
        positions={'common':(common,{})}
        for key,start in [('lattice',anchor),('warm',common)]:
            positions[key]=mobile(Centered(score,start,k),geo,start)
        measures={}
        for tag,(t,info) in positions.items():
            y=sum_rate(t,u,b,k,POWER,order=RESCORE)
            f,g=fine(t)
            v,w=score(t)
            m,r,c=geo.residuals(t.ravel(),g)
            require(m>=-2.e-9 and abs(f-y)<1.e-7 and abs(v-y)<5.e-6,'physical comparison')
            a=dict(rate=y,check_change=f-y,order_change=v-y,gradient_change=float(max(abs(g-w))),
                   physical_residual=max(r,c),margin=m)
            if tag!='common':
                a.update(position=t.tolist(),log=info)
            measures[tag]=a
        require(measures['warm']['rate']>=measures['common']['rate']-1.e-6,'include common')
        rows.append(dict(db=db,**measures))
    return dict(layout=i,common=common.tolist(),log=log,records=rows)


def run(first,stop,root=MA,budget=None):
    require(0<=first<stop<=50,'indices')
    bank=json.loads((root/'inputs/geometry.json').read_bytes())
    start=time.monotonic()
    rows=[]
    for i in range(first,stop):
        rows.append(run_case(bank,i))
        if budget and time.monotonic()-start>=budget:
            break
    return rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--first',type=int,default=0)
    parser.add_argument('--stop',type=int,default=1)
    parser.add_argument('--output',type=Path)
    a=parser.parse_args()
    rows=run(a.first,a.stop)
    for r in rows:
        for line in r['records']:
            print(r['layout'],line['db'],*[round(line[k]['rate'],9) for k in ('common','lattice','warm')])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:
            json.dump(rows,f,allow_nan=False)
