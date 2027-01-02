"""Small-dimensional trust-region solver for three coupled design blocks."""
import math
import numpy as np
from second_order import (local,retract,measures,need,N,encode)
from design import stable
from horizon import CUT,orientation,model as branch

TOL=1.e-5
FLOOR=1.e-14
METHOD='Coupled real Hessian with a power-sphere retraction'
RADIUS=.45
MAX_RADIUS=1.8


def spectral(A,g):
    """Trust region in a scaled Euclidean tangent space, maximization sign."""
    # If H has a positive direction, the best local quadratic step
    # reaches the sphere even for zero projected gradient.
    z,Q=np.linalg.eigh(A)
    v=Q.T@g
    floor=max(0.,float(z[-1]))+max(abs(z[0]),abs(z[-1]),1.)*1.e-13
    offset=floor-z
    def propose(radius):
        w=v/offset
        if w@w>radius*radius:
            a,b=0.,np.linalg.norm(v)/radius
            for _ in range(38):
                c=.5*(a+b)
                w=v/(offset+c)
                if w@w>radius**2:a=c
                else:b=c
            w=v/(offset+b)
        elif z[-1]>0:
            w[-1]=math.copysign(math.sqrt(max(0.,radius**2-w[:-1]@w[:-1])),v[-1])
        return Q@w
    return propose,float(z[-1])


def problem(x,z,angle,hold):
    """Eliminate binding outward angle components for the trial step."""
    n=z['dimension']
    a=n+N*int(x.enabled)
    g=z['tangent']
    scale=np.ones(len(g))
    scale[n:a]=3.
    scale[a:]=.18
    loc=angle[z['free']]
    bound=x.limits[z['free']]
    # Leave slack for inward steps. At an active face whose multiplier
    # has the wrong sign the variable is free again on the next model.
    live=np.ones(len(g),bool)
    live[a:]=~(((loc>=bound)&(g[a:]>=0.))|((loc<=-bound)&(g[a:]<=0.)))
    if hold:live[a:]=False
    idx=np.flatnonzero(live)
    s=scale[idx]
    G=g[idx]*s
    A=z['H'][np.ix_(idx,idx)]*s*s[:,None]
    trust,eig=spectral(A,G)
    def propose(radius,steep=False):
        if steep:
            step=G*(radius/max(1.e-24,np.linalg.norm(G)))
        else:
            step=trust(radius)
        q=np.zeros_like(g)
        q[idx]=step*s
        q[a:]=np.clip(loc+q[a:],-bound,bound)-loc
        pred=float((g+.5*z['H']@q)@q)
        return q,pred,float(np.linalg.norm(q/scale))
    return propose,eig


def trials(x,bank):
    a,b,r=[np.stack(t)for t in zip(*bank,strict=True)]
    y=x if len(a)==1 else x.subset(np.zeros(len(a),int))
    cache=y.channels(r)
    f=y.field(cache,b)
    obs=y.metrics(a,f)
    # A candidate tangent to a grazing arrival may change target energy
    # through W and the phase variables alone. If it has tiny, nonzero
    # overlap, try a small normal displacement back into the domain.
    # A zero-overlap trial is rejected. Recompute all physical metrics
    # after the move, including loss and the angle box.
    if x.b and x.limits.any() and np.any((obs['overlap']>0.) & (obs['overlap']<=FLOOR)):
        for _ in range(3):
            bad=(obs['overlap']>0.) & (obs['overlap']<=FLOOR)
            if not bad.any():break
            gf=np.zeros_like(f)
            field=f[:,:,x.k:]
            gf[:,:,x.k:]=2.*(a@(a.conj().swapaxes(1,2)@field))*x.desired
            direction=y.derivative(cache,b,gf)[1]
            direction[:,x.limits==0.]=0.
            coeff=(FLOOR*1.000005-obs['overlap'])/np.maximum(1.e-55,(direction*direction).sum(1))
            move=coeff[:,None]*direction
            bad&=np.linalg.norm(move,axis=1)<=5.e-6
            if not bad.any():break
            r[bad]=np.clip(r[bad]+move[bad],-x.limits,x.limits)
            for i in np.flatnonzero(bad):
                bank[i]=(a[i],b[i],r[i].copy())
            cache=y.channels(r)
            f=y.field(cache,b)
            obs=y.metrics(a,f)
    allowed=(stable(y,cache)&(obs['overlap']>FLOOR)&(obs['inv']>0.))
    return np.where(allowed,obs['utility'],-np.inf)


def search(x,initial,cap=140,keep=False,tol=TOL):
    """x contains one physical realization. No quantization of accepted angles."""
    need(x.size==1,'scalar channel')
    state=tuple(v.copy()for v in initial)
    # No packing/unpacking of a near-boundary incumbent.
    start=x.diagnostics(*[v[None]for v in initial])
    best=base=float(start['utility'][0])
    oldnorm=max(float(start[k][0])for k in ('precoder','phases','rotation'))
    count=steps=blocked=held=cauchy=changes=along=0
    traces=[]
    radius=RADIUS
    reason='budget'
    for j in range(cap+1):
        if oldnorm<=tol:
            reason='residual'
            break
        if j==cap:break
        w,p,r=state
        z=local(x,0,*state)
        m=measures(x,z,r).max()
        need(abs(z['value']-best)<1.e-7*max(1.,abs(best)),'physical local model')
        if keep:traces.append([best,float(m),radius,float(z['grazing'])])
        if m<=tol:
            reason='residual'
            break
        improved=False
        boundary=None
        if z['grazing']<=CUT and z['free'].any():
            edge=orientation(x,z,r)
            if edge[-1]['binding']:
                boundary=edge
        for hold in ([False,True]if z['free'].any()else [False]):
            if hold:
                held+=1
                radius=max(.05,radius)
            proposal,eig=problem(x,z,r,hold)
            models=[proposal]
            if boundary is not None and not hold:
                models.append(branch(x,z,boundary,spectral)[0])
                if radius<.005:radius=.03
            # Include a steepest feasible step if clipping destroys
            # quadratic ascent. Reuse the eigensystem at smaller radii.
            for it in range(9):
                candidates=[];info=[]
                for idx,family in enumerate(models):
                    for shrink in (1.,.25,.0625):
                        d,inc,length=family(radius*shrink)
                        steep=inc<=1.e-14 or it>=5
                        if steep:d,inc,length=family(radius*shrink,True)
                        if length<1.e-13:continue
                        candidates.append(retract(x,*state,d,z['free']))
                        info.append((inc,length,steep,shrink,idx))
                if not candidates:break
                f=trials(x,candidates)
                count+=len(f)
                before=best
                gains=f-before
                good=(gains>np.maximum(1.e-14,1.e-5*np.array([a[0]for a in info])))
                if not good.any():
                    blocked+=1
                    radius*=.015625
                    continue
                loc=int(np.argmax(np.where(good,f,-np.inf)))
                pred,length,steep,ratio,idx=info[loc]
                along+=idx
                cauchy+=int(steep)
                best=float(f[loc])
                state=candidates[loc]
                # Radius follows the tested quadratic, even if the real
                # improvement came from crossing an illumination boundary.
                quality=(best-before)/max(1.e-16,pred)
                trial=radius*ratio
                if quality<.15:trial*=.5
                elif quality>.75 and length>.8*trial:trial*=2.
                radius=min(MAX_RADIUS,max(1.e-5,trial))
                improved=True
                steps+=1
                break
            if improved:break
        if not improved:
            reason='no_progress'
            break
    after=x.diagnostics(*[v[None]for v in state])
    res=float(max(after[k][0]for k in ('precoder','phases','rotation')))
    if res<=tol:reason='residual'
    if reason=='residual' and res>tol:reason='roundoff'
    need(abs(after['utility'][0]-best)<1.e-7 and best>=base-1.e-10,'monotone continuation')
    need(after['overlap'][0]>FLOOR and after['inv'][0]>0,'target energy')
    need(max(after[k][0]for k in ('power_error','modulus','box'))<1.e-9,'joint constraints')
    cache=x.channels(state[2][None])
    before=x.channels(initial[2][None])
    for c,d in zip(cache[3][2:],before[3][2:],strict=True):
        if c is not None:changes+=int(np.count_nonzero((c[2]>0.)!=(d[2]>0.)))
    margin=min(float(np.min(abs(c[2])))for c in cache[3][2:]if c is not None)
    note=dict(binding=0,horizon=float(after['rotation'][0]),reaction=0.,slack=0.)
    if margin<=CUT and x.limits.any():
        note=orientation(x,local(x,0,*state),state[2])[-1]
    return state,dict(steps=steps,reason=reason,trials=count,shrinks=blocked,held=held,
        along=along,**note,
        cauchy=cauchy,mask_changes=changes,minimum_cosine=margin,initial=oldnorm,final=res,
        before=base,after=best,gain=best-base,trace=traces)
