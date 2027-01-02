"""Preserve the input's absolute echo power separately at all nine targets."""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from peak_model import (Grid,K,N,SIZE,SCALE,DECLARED,extract,physical,witnesses,read,need,pack,
                        diagonal,pull,weighted_gram)
from robust_angles import EdgeSearch
from exchange_step import (state,active,bfgs,simplex_subproblem,MIN_DUAL,RANGE)


def signals(model,x,baseline,curvature=None):
    cells=model.targets*model.fields(x)
    f=cells.sum(axis=1)
    power=DECLARED*abs(f)**4
    need(min(power)>0. and min(baseline)>0.,'absolute power')
    h=np.log(power/baseline)
    unit=cells/f[:,None]
    lifted=pull(unit,model.cells)
    J=-4.*lifted.imag
    if curvature is None:return h,J
    # Minus the Hessian of the weighted log echo at the nine desired rays.
    H=4.*(diagonal(curvature,unit.real,np.arange(K),model.cells)
           +weighted_gram(lifted.imag,curvature)-weighted_gram(lifted.real,curvature))
    return h,J,H


def restore(model,z,baseline):
    """Correct only a true nonlinear violation, by short normal steps."""
    x=z.copy()
    for i in range(10):
        h,T=signals(model,x,baseline)
        if min(h)>=-1.e-11:break
        # Keep all other log powers fixed to first order. This avoids
        # making a second tight target infeasible while repairing the first.
        delta=np.maximum(1.e-12-h,0.)
        T2=T@T.T
        x+=T.T@np.linalg.solve(T2+np.eye(K)*1.e-14,delta)
    h,_=signals(model,x,baseline)
    return x,i,float(min(h))


def certificate(y,w,h,T,b,baseline):
    combined=w@y['J']+b@T
    z=witnesses(dict(y,weight=w,grad=combined))
    z['sidelobe_slack']=z['slack']
    z['power_slack']=float(b@h)
    z['slack']+=z['power_slack']
    z['floor']=dict(minimum=baseline.tolist(),multipliers=b.tolist(),log_surplus=h.tolist())
    z['passed']=bool(z['gradient']<1.e-5 and abs(z['slack'])<1.e-6 and min(h)>-1.e-8)
    return z


def guarded(source,cap=700,mode='sector',wall=None):
    data=read(source)
    x,slots=extract(data)
    model=(Grid if mode=='grid'else EdgeSearch)(slots)
    baseline=np.array(data['point']['desired'])
    begin=perf_counter()
    h,T=signals(model,x,baseline)
    need(max(abs(h))<1.e-9,'same target powers as source')
    y=state(model,x);initial=y['low']
    M=np.eye(SIZE)
    step=1.;radius=.35
    dual=np.zeros(len(y['level'])+K)
    history=[];reason='iteration_cap'
    accepted=trials=updates=pivots=resets=corrections=0
    for i in range(cap+1):
        f=y['level'];m=y['low'];G=y['J']
        J=np.vstack((G,T))
        c=np.r_[f-m,h]
        a,d,inner,gap=simplex_subproblem(J,c,M,step,dual,len(G))
        pivots+=inner
        w,b=a[:-K],a[-K:]
        g=a@J
        norm=float(np.linalg.norm(g));slack=float(a@c)
        if i<5 or i%10==0 or i==cap:
            history.append(dict(iteration=i,db=float(SCALE*m),active=int(sum(w>MIN_DUAL)),
                norm=norm,slack=slack,qp_gap=gap,pivots=inner,step=step,
                floor_active=int(sum(b>MIN_DUAL)),minimum=float(min(h))))
        if norm<=2.e-7 and abs(slack)<1.e-8 and min(h)>-1.e-8:
            reason='residual'
            break
        if i==cap:break
        if wall is not None and perf_counter()-begin>=wall:
            reason='wall_budget'
            break
        d*=min(1.,radius/max(np.linalg.norm(d),1.e-16))
        change=G@d
        ok=False
        for back in range(18):
            scale=.5**back
            gain=float(min(f-m+scale*change))
            if gain<=1.e-14:break
            z,steps,surplus=restore(model,x+scale*d,baseline)
            corrections+=steps
            if surplus< -1.e-10:continue
            trial=model.loss(z,RANGE,0)
            trials+=1
            improvement=trial['low']-m
            if improvement>=.05*gain:
                ok=True
                break
        if not ok:
            if step<.06 or resets>=20:
                reason='limited_model_gain'
                break
            resets+=1
            M=np.eye(SIZE);radius=.25
            step=max(.04,min(.5,.6*step));dual=a
            continue
        next_state=state(model,z)
        f2,T2=signals(model,z,baseline)
        need(min(f2)>-1.e-10 and next_state['low']>=m-1.e-10,
             'checked physical improvement and echo floor')
        ids=np.flatnonzero(w>MIN_DUAL)
        j=active(y,next_state,ids)
        new=np.zeros(len(next_state['level']))
        use=j>=0
        np.add.at(new,j[use],w[ids[use]])
        dual=np.r_[new,b]
        if w[ids[~use]].sum()<1.e-8:
            delta=w[ids[use]]@(G[ids[use]]-next_state['J'][j[use]])+b@(T-T2)
            M,done=bfgs(M,z-x,delta)
            updates+=int(done)
        ratio=improvement/gain
        if back>1 or ratio<.2:
            step=max(.03,step*.5);radius=max(.02,radius*.75)
        elif back==0:
            step=min(2.,step*1.3)
            radius=min(1.,radius*1.35)
        x=z;y=next_state;h=f2;T=T2
        accepted+=1
    test=certificate(y,w,h,T,b,baseline)
    p,t=model.model.angles(x)
    point,dense=physical(x,model.slots)
    need(min(np.array(point['desired'])/baseline)>=1.-1.e-9,'all target powers retained')
    return dict(source=source.name,mode=mode,cap=cap,initial=float(SCALE*initial),
         final=dict(hard_db=float(SCALE*y['low'])),test=test,point=point,dense=dense,
         phi=pack(p),theta=pack(t),accepted=accepted,calls=trials,pivots=pivots,
         updates=updates,resets=resets,corrections=corrections,reason=reason,trace=history,
         edge_fallback=getattr(model,'fallback',0),peak_searches=getattr(model,'screened',0))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('--mode',choices=('sector','grid'),default='sector')
    p.add_argument('--cap',type=int,default=700)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    q=guarded(a.source,a.cap,a.mode)
    print(q['initial'],q['final'],q['test']['gradient'],q['test']['slack'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)
