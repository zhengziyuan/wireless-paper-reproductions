"""SINR experiments for the catalogue and additional preprint directions."""
import json
import argparse
from pathlib import Path
import numpy as np
from aperture import SENSE,read,need,HERE,unpack
from sensing import solve,random_starts,Echo,chirp,DECLARED,RECOVERED,envelope

COUNT=6000
TOP=3
OUTER=20
INNER=100
REFINE=600
KINDS={'single_PRI':DECLARED,'archive':RECOVERED}


def cases(root=SENSE):
    rows=read(root/'settings.json')['points']
    extra=read(root/'preprint/additional.json')
    points=rows+[{k:v for k,v in z.items()if k!='key'}for z in extra]
    need(len(rows)==92 and len(set(json.dumps(q,sort_keys=True)for q in points))==150,'unique points')
    return points


def check_corr(model):
    rng=np.random.default_rng(191)
    d,dual=rng.uniform(-1,1,(2,model.k))
    weights=abs(dual)/abs(dual).sum()
    v=next(random_starts(model,1))[1][0]
    f,ids=model.choose(v)
    h=1.e-5
    error=0.
    for rho in [.1,5.,150.]:
        value,w,eta=envelope(f,weights,rho)
        need(np.allclose(np.maximum(weights+rho*(eta-f),0.),w,rtol=1.e-10,atol=1.e-10),
             'epigraph projection')
        a,b=[envelope(f+t*d,weights,rho)[0]for t in (-h,h)]
        error=max(error,abs((b-a)/(2*h)+d@w))
    need(error<1.e-5,'epigraph directional slope')
    return float(error),model.finite(v)


def experiment(scene):
    q=solve(scene,count=COUNT,top=TOP,outer=OUTER,inner=INNER,cap=REFINE)
    checks={}
    for tag,z in q.items():
        model=Echo(scene,KINDS[tag])
        checks[tag]=check_corr(model)
        x=np.angle(np.r_[unpack(z['phi']),unpack(z['theta'])])
        chosen=np.asarray(z['solution']['schedule'])
        values,J=model.gradient(x,chosen)
        w=np.asarray(z['certificate']['multipliers'])
        need(abs(np.linalg.norm(w@J)-z['certificate']['gradient'])<1.e-8 and
             abs(float(w@(values-values.min()))-z['certificate']['slack'])<1.e-8,'binary stationarity')
    return dict(scene=scene,checks=checks,designs=q)


def get(folder=None):
    src=folder or HERE/'echo'
    records={}
    for path in sorted(src.glob('cases-*.json')):
        for r in read(path):
            i=r['index']
            need(i not in records,'one case per index')
            records[i]=r
    return [records[j]for j in sorted(records)]


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--case',type=int,choices=range(150),default=0,metavar='0..149')
    a.add_argument('--output',type=Path)
    b=a.parse_args()
    q=experiment(cases()[b.case])
    for label,z in q['designs'].items():
        print(label,'min SINR in dB',z['solution']['worst'],'fixed offset gradient',z['certificate']['gradient'])
    if b.output:
        with b.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)


if __name__=='__main__':main()
