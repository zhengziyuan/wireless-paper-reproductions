"""Second-order phase steps for a previously feasible nonsmooth design.

Use the curvature of matched angular maxima, a positive metric for each
quadratic subproblem, and normal corrections on the predicted active set.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from scipy.linalg import eigh,cho_factor,cho_solve
from peak_model import Grid,SIZE,N,K,SCALE,extract,physical,witnesses,read,need,pack
from robust_angles import EdgeSearch
from exchange_step import active,simplex_subproblem,MIN_DUAL,RANGE
from floor_steps import signals,restore,certificate


def initial(data):
    entries=data['test']['active']
    old=dict(owner=np.array([r['target']for r in entries]),
             angle=np.array([r['angles']for r in entries]),
             index=np.array([r['index']for r in entries]))
    a=np.array([r['weight']for r in entries])
    return old,a,None if 'floor'not in data['test']else data['test']['floor']


def increment(model,x,old,a,base,b,decompose=True):
    idx=np.flatnonzero(a>MIN_DUAL)
    def transport(y):
        j=active(old,y,idx)
        valid=j>=0
        z=np.zeros(len(y['level']))
        np.add.at(z,j[valid],a[idx[valid]])
        if z.sum()<.25:return y['weight']
        return z/z.sum()
    y=model.loss(x,RANGE,2,transport)
    key=np.column_stack((y['owner'],np.round(y['angle'],9)))
    _,ix=np.unique(key,axis=0,return_index=True)
    for k in ('level','index','owner','angle','J','weight','angular_error','angular_curvature'):
        if k in y:y[k]=y[k][ix]
    m=float(min(y['level']))
    y['low']=m
    H=y['H']
    G=y['J']
    if base is None:
        h=np.zeros(0)
        J=G
    else:
        h,T,P=signals(model,x,base,b)
        H=H+P
        J=np.vstack((G,T))
        need(min(h)>=-1.e-9,'step starts feasible')
    H[:N,:N]+=1./N
    if not decompose:return y,J,h,np.r_[y['level']-m,h],np.r_[y['weight'],b],H,None
    lam,V=eigh(H,check_finite=False,driver='evd')
    return y,J,h,np.r_[y['level']-m,h],np.r_[y['weight'],b],lam,V


def metric(lam,V,damping):
    inverse=1./np.maximum(lam,damping)
    M=(V*inverse)@V.T
    return .5*(M+M.T)


def normal_step(y,probe,J,weights,d,hstart,htrial):
    """Compensate nonlinear drift between rows predicted to tie.

    Minimize the phase correction norm, allowing one common change in
    predicted log ratio. Floor rows receive no such relaxation.
    """
    n=len(y['level'])
    ix=np.flatnonzero(weights[:n]>MIN_DUAL)
    match=active(y,probe,ix)
    keep=match>=0
    if not np.any(keep):return np.zeros_like(d)
    ix=ix[keep];match=match[keep]
    jx=np.flatnonzero(weights[n:]>MIN_DUAL)
    gradient=J[np.r_[ix,n+jx]]
    e=np.r_[np.ones(len(ix)),np.zeros(len(jx))]
    actual=np.r_[probe['level'][match]-y['level'][ix],htrial[jx]-hstart[jx]]
    discrepancy=actual-gradient@d
    C=gradient@gradient.T
    C[np.diag_indices(len(C))]+=1.e-9
    z=cho_solve(cho_factor(C,check_finite=False),np.column_stack((e,discrepancy)),
                check_finite=False)
    common=float(e@z[:,1])/float(e@z[:,0])
    delta=gradient.T@(common*z[:,0]-z[:,1])
    bound=.55*np.linalg.norm(d)
    return delta*min(1.,bound/max(np.linalg.norm(delta),1.e-16))


def propose(model,x,y,J,w,h,d,base):
    """Line search with separate checks on signal recovery and log ratios."""
    m=y['low'];f=y['level']
    predicted=y['J']@d
    calls=0;repairs=0
    for back in range(12):
        scale=.5**back
        gain=float(min(f-m+scale*predicted))
        if gain<=2.e-14:break
        step=scale*d
        z=x+step
        probe=model.loss(z,RANGE,0)
        calls+=1
        h2=np.zeros(0)if base is None else signals(model,z,base)[0]
        ok=base is None or min(h2)>=-1.e-11
        if ok and probe['low']-m>=.8*gain:
            return z,back,(probe['low']-m)/gain,calls,repairs,False
        correction=normal_step(y,probe,J,w,step,h,h2)
        z+=correction
        if base is not None:
            z,j,slack=restore(model,z,base)
            repairs+=j
            if slack< -1.e-10:continue
        score=model.loss(z,RANGE,0)['low']
        calls+=1
        if score-m>=.04*gain:
            return z,back,(score-m)/gain,calls,repairs,True
    return None,back,0.,calls,repairs,False


def solve(start,cap=620,wall=None):
    now=perf_counter()
    old,w,guard=initial(start)
    x,slots=extract(start)
    model=(Grid if start['mode']=='grid'else EdgeSearch)(slots)
    if guard is None:
        base=None;b=np.zeros(0)
    else:
        base=np.asarray(guard['minimum'])
        b=np.asarray(guard['multipliers'])
    radius=.4;damping=.001;scale=1.
    updates=trials=repairs=corrections=resets=pivots=0
    history=[]
    reason='iteration_cap'
    minimum=-np.inf
    for i in range(cap+1):
        y,J,h,c,dual,lam,V=increment(model,x,old,w,base,b)
        if i==0:
            minimum=y['low'];first=float(SCALE*minimum)
            need(abs(first-start['final']['hard_db'])<1.e-6,'same warm level')
        n=len(y['level'])
        need(y['low']>=minimum-1.e-9,'accepted log objective')
        minimum=y['low']
        M=metric(lam,V,damping)
        a,d,count,gap=simplex_subproblem(J,c,M,scale,dual,n)
        pivots+=count
        norm=float(np.linalg.norm(a@J))
        slack=float(a@c)
        if i<6 or i%10==0 or i==cap:
            history.append(dict(iteration=i,db=float(SCALE*minimum),norm=norm,
                slack=slack,qp_gap=gap,pivots=count,active=int(sum(a[:n]>MIN_DUAL)),
                floors=int(sum(a[n:]>MIN_DUAL)),damping=damping,radius=radius,
                scale=scale,length=float(np.linalg.norm(d)),minimum_curvature=float(lam[0])))
        if norm<2.e-7 and abs(slack)<1.e-8:
            reason='residual'
            break
        if i==cap:break
        if wall is not None and perf_counter()-now>wall:
            reason='wall_budget'
            break
        d*=min(1.,radius/max(np.linalg.norm(d),1.e-16))
        z,back,ratio,calls,j,fix=propose(model,x,y,J,a,h,d,base)
        trials+=calls;repairs+=j
        old=y;w=a[:n];b=a[n:]
        if z is None:
            if scale<.04 or resets>=16:
                reason='limited_model_gain'
                break
            resets+=1
            damping=min(.5,4.*damping)
            scale*=.5
            radius=max(.001,radius*.5)
            continue
        updates+=1
        corrections+=int(fix)
        x=z
        if back>0 or ratio<.2:
            radius=max(.002,.65*radius)
            damping=min(.08,damping*1.7)
        elif ratio>.6:
            radius=min(1.1,1.35*radius)
            damping=max(.00003,damping*.7)
            scale=min(1.,scale*1.2)
    if base is None:
        test=witnesses(dict(y,weight=a,grad=a@J))
    else:test=certificate(y,a[:n],h,J[n:],a[n:],base)
    p,t=model.model.angles(x)
    point,dense=physical(x,model.slots)
    if base is not None:
        need(min(np.array(point['desired'])/base)>1.-1.e-9,'retained powers')
    if model.mode=='grid':
        need(abs(point['min_db']-SCALE*minimum)<1.e-7,'full scan of accepted point')
    return dict(source=start['source'],mode=model.mode,cap=cap,initial=first,
         final=dict(hard_db=float(SCALE*minimum)),test=test,point=point,dense=dense,
         phi=pack(p),theta=pack(t),accepted=updates,calls=trials,pivots=pivots,
         resets=resets,corrections=corrections,power_repairs=repairs,reason=reason,trace=history,
         edge_fallback=getattr(model,'fallback',0),peak_searches=getattr(model,'screened',0))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('start',type=Path)
    p.add_argument('--cap',type=int,default=620)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    q=solve(read(a.start),a.cap)
    q['warm']=a.start.name
    print(q['initial'],q['final'],q['test']['gradient'],q['test']['slack'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)
