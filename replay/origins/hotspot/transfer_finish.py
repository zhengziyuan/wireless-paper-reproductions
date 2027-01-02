"""Second-order continuation for numerical exceptions in the power comparison."""
import argparse
import numpy as np
from channel import need
from transfer import grid,limits,parameters,generate,describe
from transfer_check import DIR,read
from physical_sweep import solve_stage,LIMIT,run,joint,solve
from channel_finish import optimize


def iterate(H,G,B,t,p,mode,c):
    stages=mode in ('Trust','Normalized')
    if stages:z=solve_stage(H,G,B,t,p,c)
    elif mode=='Joint':z=joint(H,G,B,t,p,LIMIT)
    else:z=run(H,G,B,t,p,mode,iterations=LIMIT)
    a=z['theta']
    s=z['weights']
    phase=None
    before=float(np.sum(z['rates']))
    if stages:
        a,info=solve(H*c,G*c,B,a,cap=1500)
        phase=dict(passed=bool(info['stopped'][0]),norm=float(info['raw'][0]),
                   curvature=float(info['curvature'][0]),steps=int(info['steps'][0]),voltage=c)
        if np.max(abs(a-z['theta']))>0.:
            s=run(H,G,B,a,p,'Random',iterations=LIMIT)['weights']
    r=optimize((H,G,B,p),a,s,mode)
    need(abs(r['margin'])<1.e-6,'protected margin')
    return dict(before=before,phase=phase,passed=r['status']=='tolerance'and (not phase or phase['passed']),**r)


def flags(q):
    for mode,r in q['methods'].items():
        if mode=='Alternating':continue
        ids=sorted(set(r['limited']+r['blocked']))
        need(q['n']-r['stops']==len(ids),'flagged count')
        for i in ids:yield mode,i


def extend(j,folder=DIR):
    q=read(folder/f'case-{j:02}.json')
    pending=list(flags(q))
    if not pending:return []
    panel,index=grid()[j]
    need([panel,index]==[q['panel'],q['index']],'input order')
    cfg=parameters(panel,index);info=describe(cfg)
    out=[]
    with limits(info['watts'],info['threshold']):
        values,ids,admit=generate(cfg,q['n'])
        need(not admit['excluded'] and np.array_equal(ids,np.arange(q['n'])),'accepted population')
        for mode,i in pending:
            c=float(np.sqrt(info['watts']/25.))if mode=='Normalized' else 1.
            r=iterate(*(v[i:i+1]for v in values),mode,c)
            delta=r['before']-q['raw'][mode][i]
            need(abs(r['spent']-info['watts'])<1.e-7,'power')
            out.append(dict(case=j,panel=panel,index=index,method=mode,draw=i,
                original=q['raw'][mode][i],delta=delta,matched=abs(delta)<1.e-6,**r))
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',type=int,default=3,choices=range(48))
    x=p.parse_args()
    result=extend(x.case)
    print('Outside the original limits',len(result))
    for t in result:
        print(t['method'],t['draw'],t['original'],t['rate'],t['matched'],t['passed'])
