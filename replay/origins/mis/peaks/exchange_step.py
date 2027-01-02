"""Max-min phase ascent using an exchanged set of active angular directions.

Every accepted step is tested on the unsmoothed objective. An approximate
simplex QP generates directions. Its returned multipliers are always
checked on the physical, unregularized constraint values.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from peak_model import Grid,SIZE,SCALE,extract,physical,witnesses,read,need,pack
from robust_angles import EdgeSearch as Moving

RANGE=.006
MIN_DUAL=1.e-10


def state(model,x):
    y=model.loss(x,RANGE,1)
    # Other targets also occur in the grid at some of the same angles.
    key=np.column_stack((y['owner'],np.round(y['angle'],9)))
    _,ix=np.unique(key,axis=0,return_index=True)
    for k in ('level','index','owner','angle','J','angular_error','angular_curvature'):
        if k in y:y[k]=y[k][ix]
    y['low']=float(min(y['level']))
    return y


def active(old,new,ids):
    """Retain a multiplier's identity during one displacement in phase."""
    if old['index'][0]>=0:
        rows={(k,j):i for i,(k,j)in enumerate(zip(new['owner'],new['index']))}
        return np.array([rows.get((old['owner'][i],old['index'][i]),-1)for i in ids])
    match=np.full(len(ids),-1,int)
    for k in range(9):
        a=np.flatnonzero(old['owner'][ids]==k)
        b=np.flatnonzero(new['owner']==k)
        if not len(a) or not len(b):continue
        dist=np.sum((old['angle'][ids[a],None,:]-new['angle'][None,b,:])**2,axis=2)
        j=dist.argmin(axis=1)
        ok=dist[np.arange(len(j)),j]<.6**2
        match[a[ok]]=b[j[ok]]
    return match


def simplex_subproblem(G,c,M,step,warm,level_count=None):
    """Dual of a regularized maximin step, with optional echo constraints.

    Each pivot admits a violated constraint or deletes a multiplier at its
    nonnegative boundary. Cache the Gram blocks only for visited indices.
    """
    n=len(c)
    rank=n if level_count is None else level_count
    normal=np.zeros(n);normal[:rank]=1.
    w=warm.copy()
    adv=int(c[:rank].argmin())
    if w[:rank].sum()<1.e-14:w[adv]=1.
    w/=w[:rank].sum()
    support=w>MIN_DUAL
    support[adv]=True
    support[rank:]=True
    known=np.zeros(n,bool)
    cache=np.empty_like(G)
    full=np.empty((n,n))if n<3200 else None
    for iteration in range(1200):
        ids=np.flatnonzero(support)
        new=ids[~known[ids]]
        if len(new):
            known[new]=True
            cache[new]=G[new]@M
            if full is not None:
                visited=np.flatnonzero(known)
                values=step*(cache[new]@G[visited].T)
                full[np.ix_(new,visited)]=values
                full[np.ix_(visited,new)]=values.T
        R=full[np.ix_(ids,ids)]if full is not None else step*(cache[ids]@G[ids].T)
        R=.5*(R+R.T)
        R[np.diag_indices(len(ids))]+=1.e-13*max(1.,float(np.max(R.diagonal())))
        e=normal[ids]
        rhs=np.column_stack((e,c[ids]))
        z=cho_solve(cho_factor(R,check_finite=False),rhs,check_finite=False)
        proposal=z[:,0]*((1.+e@z[:,1])/(e@z[:,0]))-z[:,1]
        # Opposing rows can make the unconstrained inverse enormous even
        # when adding the mass equality gives a well-conditioned system.
        # Check cancellation against the bordered equations themselves.
        lag=R@proposal+c[ids]
        scale=max(1.,float(max(abs(lag))))
        if abs(e@proposal-1.)>1.e-8 or max(abs(lag-e*(e@lag)/(e@e)))>1.e-8*scale:
            H=np.empty((len(ids)+1,len(ids)+1))
            H[:-1,:-1]=R
            H[:-1,-1]=H[-1,:-1]=-e
            H[-1,-1]=0.
            proposal=np.linalg.solve(H,np.r_[-c[ids],-1.])[:-1]
        if min(proposal)<-1.e-11:
            v=w[ids]
            bad=np.flatnonzero(proposal< -1.e-11)
            times=v[bad]/(v[bad]-proposal[bad])
            hit=times.argmin()
            values=np.maximum(0.,v+times[hit]*(proposal-v))
            values[bad[hit]]=0.
            w.fill(0.)
            w[ids]=values/(e@values)
            support=w>1.e-14
            continue
        w.fill(0.)
        w[ids]=np.maximum(0.,proposal)
        w/=w[:rank].sum()
        d=step*(w[ids]@cache[ids])
        score=c+G@d
        cost=score-normal*(w@score)
        cost[support]=np.inf
        j=int(cost.argmin())
        if cost[j]>=-5.e-12:break
        support[j]=True
    need(np.isfinite(w).all() and min(w)>=0. and abs(w[:rank].sum()-1.)<1.e-8,'dual feasibility')
    d=step*((w@G)@M)
    score=c+G@d
    gap=float(-min(score-normal*(w@score)))
    return w,d,iteration+1,gap


def bfgs(M,s,y):
    """Inverse update for negative weighted log curvature."""
    den=float(y@s)
    if den<=max(1.e-16,.015*(s@s),.02*np.linalg.norm(s)*np.linalg.norm(y)):return M,False
    v=M@y
    r=s/den
    t=.5*(den+float(y@v))*r-v
    outer=np.outer(t,r)
    out=M+(outer+outer.T)
    if np.max(out.diagonal())>12. or min(out.diagonal())<=0:return M,False
    return out,True


def prepare(path):
    packet=read(path)
    if 'mode'not in packet:
        need('levels'in packet,'continuous-sector seed')
        packet.update(mode='sector',source=path.name)
    return packet


def solve(warm,cap=650,wall=None):
    need('floor'not in warm['test'],'use the floor-aware solver for protected input')
    x,slots=extract(warm)
    cls=Grid if warm['mode']=='grid'else Moving
    model=cls(slots)
    y=state(model,x)
    begin=perf_counter();initial=y['low']
    M=np.eye(SIZE)
    step=1.
    radius=.5
    dual=np.zeros(len(y['level']))
    history=[]
    calls=0;accepted=0;pivots=0;updates=0;resets=0
    reason='budget'
    for i in range(cap+1):
        f=y['level'];m=y['low'];G=y['J']
        w,d,inner,gap=simplex_subproblem(G,f-m,M,step,dual)
        pivots+=inner
        g=w@G
        norm=float(np.linalg.norm(g));slack=float(w@(f-m))
        if i<4 or i%20==0 or i==cap:
            history.append(dict(iteration=i,db=float(SCALE*m),active=int(sum(w>MIN_DUAL)),
                  dual_norm=norm,slack=slack,qp_gap=gap,pivots=inner,
                  radius=radius,scale=step))
        if norm<=2.e-7 and slack<=1.e-8:
            reason='residual'
            break
        if i==cap:break
        if wall is not None and perf_counter()-begin>wall:
            reason='wall_budget'
            break
        length=np.linalg.norm(d)
        d*=min(1.,radius/max(length,1.e-16))
        change=G@d
        length=np.linalg.norm(d)
        for back in range(17):
            scale=.5**back
            gain=float(min(f-m+scale*change))
            if gain<=2.e-14:break
            candidate=x+scale*d
            trial=model.loss(candidate,RANGE,0)
            calls+=1
            actual=trial['low']-m
            if actual>=.05*gain:break
        else:
            gain=0.
        if gain<=2.e-14 or actual<.05*gain:
            if step<.06 or resets>=24:
                reason='limited_model_gain'
                break
            M=np.eye(SIZE)
            step=max(.04,min(.5,step*.65));radius=.2
            resets+=1
            dual=w
            continue
        next_state=state(model,candidate)
        need(next_state['low']>=m-1.e-10,'guarded hard objective')
        ids=np.flatnonzero(w>MIN_DUAL)
        match=active(y,next_state,ids)
        dual=np.zeros(len(next_state['level']))
        ok=match>=0
        np.add.at(dual,match[ok],w[ids[ok]])
        if w[ids[~ok]].sum()<1.e-8:
            difference=w[ids[ok]]@(G[ids[ok]]-next_state['J'][match[ok]])
            M,done=bfgs(M,scale*d,difference)
            updates+=int(done)
        ratio=actual/gain
        if back>1 or ratio<.2:
            step=max(.03,step*.5)
            radius=max(.02,radius*.75)
        elif back==0 and ratio>.5:
            step=min(2.,step*1.35)
            radius=min(2.,radius*1.4)
        elif back==0:step=min(2.,step*1.15)
        x=candidate
        y=next_state
        accepted+=1
    y.update(weight=w,grad=g)
    p,t=model.model.angles(x)
    point,dense=physical(x,model.slots)
    test=witnesses(y)
    end=float(SCALE*y['low'])
    if warm['mode']=='grid':need(abs(end-point['min_db'])<1.e-7,'checked full scan')
    return dict(source=warm['source'],mode=warm['mode'],cap=cap,initial=float(SCALE*initial),
         final=dict(hard_db=end),test=test,point=point,dense=dense,phi=pack(p),theta=pack(t),
         accepted=accepted,calls=calls,pivots=pivots,updates=updates,resets=resets,
         reason=reason,trace=history,edge_fallback=getattr(model,'fallback',0),
         peak_searches=getattr(model,'screened',0))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('start',type=Path)
    p.add_argument('--cap',type=int,default=650)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    q=solve(prepare(a.start),a.cap)
    q['warm']=a.start.name
    print(q['initial'],q['final'],q['test']['gradient'],q['test']['slack'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)
