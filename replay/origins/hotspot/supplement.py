"""Higher-accuracy two-stage and alternating endpoints on the same draws."""
import time
import numpy as np
from trust_phase import solve
from phase_design import passive
from instant_solver import run
from channel import link,config,need
from joint import joint
from alternating import alternate
from screen import validate,base_power


def extend(inputs,ao):
    from instant_study import compact,stats,LIMIT
    h,g,b,t,q,ids=inputs
    start=time.perf_counter()
    a,z=solve(h,g,b,t)
    phase=time.perf_counter()-start
    stage=run(h,g,b,a,q,'Random',iterations=LIMIT)
    stage_elapsed=time.perf_counter()-start
    pre=dict(stopped=int(z['stopped'].sum()),blocked=ids[z['blocked']].tolist(),
             budget=ids[~z['blocked']&~z['stopped']].tolist(),
             mean_steps=float(z['steps'].mean()),mean_calls=float(z['evaluations'].mean()),
             before=float(z['before'].mean()),after=float(z['after'].mean()),
             residual=float(z['raw'].max()),curvature=float(z['curvature'].max()),
             active_stopped=int(stage['stopped'].sum()))
    stage['blocked']|=z['blocked']
    stage['stopped']&=z['stopped']
    start=time.perf_counter()
    y=joint(h,g,b,ao['theta'],q,LIMIT,initial=ao['weights'])
    joint_elapsed=time.perf_counter()-start
    v,grad=passive(h,g,b,y['theta'],y['W'])
    norm=np.linalg.norm(grad,axis=1)
    need(max(abs(v-y['path'][:,-1]))<1.e-7,'fixed beam phase score')
    gain=y['path'][:,-1]-ao['path'][:,-1]
    discrepancy=np.max(abs(y['path'][:,0]-ao['path'][:,-1]))
    need(discrepancy<1.e-7 and min(gain)>-1.e-7,'continuation identity')
    results=dict(Trust=compact(stage,ids,True),Polished=compact(y,ids,True))
    results['Polished'].update(fixed_W_max=float(norm.max()),fixed_W_small=int(sum(norm<=1.e-4)))
    raw=dict(Trust=stage['path'][:,-1].round(9).tolist(),Polished=y['path'][:,-1].round(9).tolist())
    p=dict(phase=pre,methods=results,raw=raw,elapsed=dict(phase=phase,Trust=stage_elapsed,Polished=joint_elapsed),
           matched=float(discrepancy),gain=stats(gain),above_01=int(sum(gain>.1)))
    users={m:r['rates'].round(9).tolist()for m,r in [('Polished',y),('Trust',stage)]}
    users['AO20']=ao['at20'].round(9).tolist()
    return p,users


def prepare(panel,index,n):
    cfg=config(panel,index)
    h,g,b,t=link(cfg,0,n)
    k=16-cfg['user']
    q=base_power(h,k,True)
    ids,_=validate(h,q,k)
    return (*[x[ids]for x in (h,g,b,t,q)],ids)


def benchmark(panel,index,n):
    data=prepare(panel,index,n)
    h,g,b,t,q,ids=data
    start=time.perf_counter()
    ao=alternate(h,g,b,t,q)
    elapsed=time.perf_counter()-start
    p,users=extend(data,ao)
    return dict(refinements=p,per_user=users,phase_time=ao['phase_time'],elapsed=elapsed,
           terminal=ao['path'][:,-1].round(9).tolist(),early=ao['path'][:,20].round(9).tolist())
