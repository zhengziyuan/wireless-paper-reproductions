"""Ordered finite-sample controls in the first 3 by 3 grid geometry."""
import itertools
import math
from pathlib import Path
import sys
import json
import numpy as np

HERE=Path(__file__).resolve().parent
if __name__=='__main__':
    sys.path.insert(0,str(HERE.parent))
from physics import scenario,channel,mobile,generated

MODES=('MRT','ZF')


def need(x,message):
    if not x:raise ValueError(message)


def grid(n):
    need(n in (4,6),'array size')
    second=np.linspace(-1.6,1.6 if n==4 else 2.4,3)
    return np.array([[x,y]for x in (-1.6,0.,1.6) for y in second])


def permutations(n):
    a=grid(n)
    need(np.min(np.linalg.norm(a[:,None]-a,axis=2)[np.triu_indices(9,1)])>=.5,'all placements feasible')
    return list(itertools.permutations(range(9),n))


def make(n):
    r,t,p,z,_=generated(n,n-1,0)
    return dict(N=n,M=n-1,kappa=100,power=1,nlos_re=z.real.tolist(),nlos_im=z.imag.tolist(),
                geometry=dict(elevation=t.tolist(),azimuth=p.tolist(),distances_m=r.tolist()))


def evaluate(n,start,end,limit=math.inf):
    import time
    clock=time.monotonic()
    picks=permutations(n)
    need(0<=start<end<=len(picks),'range')
    bank=scenario(n,n-1,0,100.)
    t=grid(n)
    err=leak=0.
    totals=[]
    for ix in picks[start:end]:
        h=channel(t[list(ix)],bank)
        avg=[]
        for m in MODES:
            r,p,l=mobile(h,1.,m)
            need(np.min(r)>0 and np.isfinite(r).all() and len(r)==1000,'receiver')
            err=max(err,float(abs(p-1.).max()))
            if m=='ZF':leak=max(leak,float(l.max()))
            avg.append(float(np.mean(r)))
        totals.append(avg)
        if time.monotonic()-clock>limit:break
    need(err<1.e-8 and leak<1.e-9,'power or leakage')
    return dict(N=n,begin=start,next=start+len(totals),means=totals,power=err,leak=leak,
                elapsed=time.monotonic()-clock)


def read(path):
    return json.loads(path.read_text('utf8'))


def reduce(n,X,reference):
    x=np.asarray(X)
    keys=permutations(n)
    need(len(keys)==math.perm(9,n) and x.shape==(len(keys),2,2),'all ordered placements')
    need(np.isfinite(x).all() and x.min()>0.,'rates')
    diff=abs(x[:,0,:]-x[:,1,:])
    need(diff.max()<1.e-8,'independent mean')
    groups={}
    for j,k in enumerate(keys):
        groups.setdefault(tuple(sorted(k)),[]).append(j)
    need(len(groups)==math.comb(9,n) and all(len(v)==math.factorial(n)for v in groups.values()),'partition')
    table={}
    for j,l in enumerate(('python','matlab')):
        table[l]={}
        for a,m in enumerate(MODES):
            col=x[:,j,a]
            best=int(col.argmax())
            ref=reference[l][m]
            selection=tuple(ref['indices'])
            pos=keys.index(selection)
            need(abs(col[pos]-ref['mean'])<=1.e-8,'statistical winner rate')

            idx=groups[selection]
            centered=col[idx]
            winners=groups[tuple(sorted(keys[best]))]
            ranked=np.sort(col)
            table[l][m]=dict(choice=list(keys[best]),rate=float(col[best]),runner_up_gap=float(ranked[-1]-ranked[-2]),
                canonical_rate=float(col[winners[0]]),winning_set_span=float(np.ptp(col[winners])),
                statistical_choice=list(selection),rate_at_statistical_choice=float(col[pos]),
                statistical_set_best_order=list(keys[idx[int(centered.argmax())]]),
                statistical_set_span=float(np.ptp(centered)),best_rate_on_statistical_set=float(centered.max()),
                ordering_gain=float(centered.max()-col[pos]),set_gain=float(col[best]-centered.max()),
                different_set=tuple(sorted(keys[best]))!=selection,total_gain=float(col[best]-col[pos]))
    return dict(N=n,grid=3,geometry=0,permutations=len(keys),sets=len(groups),draws=len(keys)*2000,
                maximum_mean_gap=float(diff.max()),table=table)


def reference(n,root=HERE.parent):
    if n==4:
        record=read(root/'lattice'/FOUR)[0]
        return {l:{m:dict(indices=record[l][m]['winner'],mean=record[l][m]['mean'])for m in MODES}
                for l in ('python','matlab')}
    return read(root/'six-antenna'/SIX)[0]


def read_means(n):
    if n==4:
        py=read(HERE.parent/'lattice'/'ordered.json')['means']
        mat=read(HERE/'native-four.json')
        return np.stack((py,mat),axis=1)
    return np.asarray([t for j in range(0,60480,2016)for t in read(HERE/f'both-{j:05d}.json')])



FOUR='points-000.json'
SIX='scores-0000.json'


def compare_all():
    for n in (4,6):
        X=read_means(n)
        q=read(HERE/f'summary-{n}.json')
        need(reduce(n,X,reference(n))==q['comparison'],'fixed sample table')
        for lane in ('python','matlab'):
            proof=q[lane]
            need(0<=proof['power']<1e-8 and 0<=proof['leak']<1e-9,'receiver tests')


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('N',type=int,choices=(4,6))
    p.add_argument('--exchange')
    p.add_argument('--all-draws',action='store_true')
    a=p.parse_args()
    n=a.N
    if a.exchange:
        with Path(a.exchange).open('x',encoding='utf-8') as out:json.dump(make(n),out,separators=(',',':'))
    compare_all()
    if a.all_draws:
        q=evaluate(n,0,math.perm(9,n))
        need(abs(np.array(q['means'])-read_means(n)[:,0]).max()<1.e-8,'recomputed means')
    print(json.dumps(reduce(n,read_means(n),reference(n)),indent=2))

