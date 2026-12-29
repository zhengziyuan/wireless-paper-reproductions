"""Inspect one solved subproblem or compute it afresh on the same draws."""
import argparse
from instant import HERE, read, need
from rebuild import decode,scene,stream,c2
from lifted import affine,solve,randomized
from check_lift import check_one


def run(i,compute=False):
    cfg=read(HERE/'setup.json')
    rows=read(HERE/'recovery.json')['records']
    p,=[r for r in rows if r['index']==i]
    phase=read(HERE/f'phase-{i}.json')
    gap=check_one(cfg,p,phase)
    print('Sample',i,'at AO step',p['iteration'],'stored SDP gap',gap)
    if not compute:
        return
    f,rng=scene(cfg,p['prior'])
    x,a,w=[decode(p[k])for k in ('phi','a','w')]
    args=f['direct'],f['cascade'],w,a,1.
    for j,z in enumerate(stream(rng),1):
        if j==p['iteration']:
            break
    V,report=solve(*affine(*args),x)
    y=randomized(V,z,*args,x,report)
    need(report['objective']<=phase['report']['upper']+1e-10 and phase['report']['objective']<=report['upper']+1e-10,'disjoint primal-dual intervals')
    from rebuild import evaluate
    s,r,power,_=evaluate(f,y,w)
    unsaved=dict(index=i,iteration=p['iteration'],V=c2(V),report=report,
                 selected=c2(y),rate=r,power=power,sinr=s.tolist())
    gap=check_one(cfg,p,unsaved)
    print('New full SDP bound',gap,'selected HU sum',r,'candidate count',report['candidates'])
    return unsaved


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('index',type=int,choices=[356,398,403,824])
    a.add_argument('--solve',action='store_true')
    args=a.parse_args()
    run(args.index,args.solve)
