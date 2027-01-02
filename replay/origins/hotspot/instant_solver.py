"""Batched uplink/downlink duality for instantaneous single-antenna users.

Eliminate the protected powers, leave hotspot shares and surface angles.
The recovered constants are linear and the noise power is one.
"""
from contextvars import ContextVar
from contextlib import contextmanager
import numpy as np
from channel import need,combine

P=25.
TARGET=2.
LN2=np.log(2.)
FEEDS=16
TOL=5.e-12
_budget=ContextVar('instantaneous_budget',default=(P,TARGET))


@contextmanager
def limits(watts,target):
    """Scope alternative physical units to one explicit experiment."""
    need(min(watts,target)>0 and np.isfinite(watts+target),'budget and protection')
    token=_budget.set((float(watts),float(target)))
    try:
        yield
    finally:
        _budget.reset(token)


def operating_point():
    return _budget.get()


def adj(a):return a.conj().swapaxes(-2,-1)


def scale(z):return z.real*z.real+z.imag*z.imag


def mv(A,x):return (A@x[...,None])[...,0]


def diag(A):return A.diagonal(axis1=-2,axis2=-1)


def norm2(a):return np.sum(a*a,axis=-1)


def dot(a,b):return np.sum(a*b,axis=-1)


def directions(H,p):
    # Columns of V are unnormalized max-SINR receive directions.
    A=adj(H)
    S=np.eye(FEEDS)+(A*p[:,None,:])@H
    V=np.linalg.solve(S,A)
    R=H@V
    return V,R


def base_power(H,k,screen_only=False):
    P,TARGET=operating_point()
    D=H[:,:k]
    # A zero-forcing uplink supplies a finite starting price even when it
    # needs too much power. Refine before comparing with the budget.
    p=TARGET*diag(np.linalg.inv(D@adj(D))).real
    for it in range(1,31):
        V,R=directions(D,p)
        d=diag(R).real
        if np.max(np.abs(p*d-TARGET/(1+TARGET)))<TOL:break
        J=np.eye(k)*(d*d)[:,:,None]*(1.+TARGET)-TARGET*scale(R).swapaxes(-1,-2)
        trial=np.linalg.solve(J,(TARGET*scale(V).sum(axis=1))[...,None])[...,0]
        need(trial.min()>0 and np.max(trial-p)<1.e-6,'protected refinement')
        p=trial
    else:raise ValueError('admission iterations')
    if not screen_only:need(p.sum(axis=1).max()<P-1.e-7,'protected-only budget')
    return np.pad(p,((0,0),(0,FEEDS-k)))


def prices(H,share,p0):
    P,TARGET=operating_point()
    n,u=share.shape;k=FEEDS-u
    V,R=directions(H,p0)
    goal=TARGET/(1.+TARGET)
    for it in range(1,32):
        # For fixed receivers the SINR equalities are linear in the
        # protected prices and in the total hotspot price.
        coeff=scale(R[:,:,:k]).transpose(0,2,1)
        mat=np.eye(k)*(1.+TARGET)*diag(coeff[:,:,:k])[:,:,None]-TARGET*coeff[:,:,:k]
        f=TARGET*np.stack((scale(V[:,:,:k]).sum(axis=1),mv(coeff[:,:,k:],share)),axis=2)
        ans=np.linalg.solve(mat,f)
        a=ans[:,:,0];b=ans[:,:,1]
        total=(P-a.sum(axis=1))/(1.+b.sum(axis=1))
        p=np.column_stack((a+total[:,None]*b,total[:,None]*share))
        if p.min()<-1.e-9:
            # Warm receivers may become unsuitable after a large phase change.
            # A cold receiver sets every hotspot uplink power to zero.
            raise ValueError('warm direction')
        V,R=directions(H,p)
        d=diag(R).real
        f=p*d
        if np.max(np.abs(f[:,:k]-goal))<TOL:break
    else:raise ValueError('direction refinement')
    need(f.max()<1. and np.min(p)>=-1.e-9 and np.min(total)>0,'finite ratio')
    return V,R,p,d,f,total,it


def evaluate(H,G,B,angles,share,protected,active_ris=True,warm=None):
    k=16-share.shape[1]
    full=combine(H,G,B,angles) if active_ris else H
    try:
        V,R,p,d,f,total,it=prices(full,share,protected if warm is None else warm)
    except ValueError:
        if warm is None:raise
        V,R,p,d,f,total,it=prices(full,share,protected)
    rate=-np.log1p(-f[:,k:]).sum(axis=1)/LN2
    # Implicit differentiation of the protected equalities and power sum.
    I=np.eye(16)
    J=I*d[:,:,None]-p[:,:,None]*scale(R)
    F=J[:,:k]
    A=np.empty((len(H),k+1,k+1))
    A[:,:k,:k]=F[:,:,:k]
    A[:,:k,k]=mv(F[:,:,k:],share)
    A[:,k,:]=1.
    weights=1./(1.-f[:,k:])/LN2
    grad=mv(J[:,k:].transpose(0,2,1),weights)
    c=np.column_stack((grad[:,:k],dot(grad[:,k:],share)))
    dual=np.linalg.solve(A.transpose(0,2,1),c[...,None])[...,0]
    a=total[:,None]*(grad[:,k:]-mv(F[:,:,k:].transpose(0,2,1),dual[:,:k])-dual[:,k,None])
    phase=np.zeros_like(angles)
    if active_ris:
        # With L_i the i-th receive direction, the differential of
        # h_i L_i is twice Re sum_j (delta_ij - p_j R_ij) dh_j L_i.
        weight=np.column_stack((-dual[:,:k],weights))*p
        work=(V*weight[:,None,:])@((I-R*p[:,None,:])[:,:,k:])
        phase=-2*np.imag(np.exp(1j*angles)*np.sum((G@work)*B.transpose(0,2,1),axis=2))
    return dict(p=p,V=V,R=R,f=f,rate=rate,gs=a,gp=phase,steps=it)


def downlink(H,y,k):
    P,TARGET=operating_point()
    V=y['V'];R=y['R'];p=y['p']
    norms=np.sqrt(scale(V).sum(axis=1))
    U=V/norms[:,None,:]
    F=scale(R/norms[:,None,:])
    F*=1.-np.eye(16)
    left=np.eye(16)*(1.+mv(F.transpose(0,2,1),p))[:,:,None]-p[:,:,None]*F
    powers=np.linalg.solve(left,p[...,None])[...,0]
    need(powers.min()>=-1.e-8,'nonnegative downlink')
    W=U*np.sqrt(np.maximum(powers,0.))[:,None,:]
    value=scale(H@W)
    denom=1.+(value*(1.-np.eye(16))).sum(axis=2)
    ratio=diag(value)/denom
    rates=np.log1p(ratio[:,k:])/LN2
    power=scale(W).sum(axis=(1,2))
    margin=ratio[:,:k].min(axis=1)-TARGET
    need(max(abs(power-P))<1.e-7 and min(margin)>-1.e-8 and
         max(abs(rates.sum(axis=1)-y['rate']))<1.e-7,'verified physical return')
    return W,rates,margin,power


def simplex(z):
    v=-np.sort(-z,axis=1)
    threshold=(np.cumsum(v,axis=1)-1.)/np.arange(1,v.shape[1]+1)
    last=np.sum(v>threshold,axis=1)-1
    result=np.maximum(z-threshold[np.arange(len(v)),last,None],0.)
    return result/result.sum(axis=1)[:,None]


def residuals(x,s,move):
    power=np.max(x['gs'],axis=1)-dot(x['gs'],s)
    phase=np.linalg.norm(x['gp'],axis=1) if move else np.zeros(len(s))
    return power,phase


def run(H,G,B,angles,base,mode,iterations=120,tolerance=1.e-5):
    need(mode in ('Joint','Random','Direct'),'method')
    amp=mode!='Direct';move=mode=='Joint'
    n,u,m=B.shape
    # The simplex step is scaled for O(1/u) shares. The two blocks
    # use separate spectral estimates and share a monotone backtrack.
    s=np.ones((n,u))/u
    a=angles.copy()
    if not amp:a.fill(0.)
    obs=evaluate(H,G,B,a,s,base,amp)
    total=obs['rate']
    path=np.zeros((n,iterations+1));path[:,0]=total
    scale_s=np.full(n,min(.1,1./u**2))
    scale_a=np.full(n,.5)
    work=np.ones(n,dtype=int)
    outer=np.zeros(n,dtype=int)
    blocked=np.zeros(n,dtype=bool)
    for it in range(1,iterations+1):
        power,phase=residuals(obs,s,move)
        ids=np.flatnonzero(((power>tolerance)|(phase>tolerance))&~blocked)
        path[:,it]=total
        if len(ids)==0:
            path[:,it:]=total[:,None]
            break
        outer[ids]+=1
        # Evaluate only pending trials during the line search.
        for line in range(25):
            x=s[ids];t=a[ids];dx=obs['gs'][ids];dt=obs['gp'][ids]
            y=simplex(x+scale_s[ids,None]*dx) if u>1 else x.copy()
            v=t+scale_a[ids,None]*dt if move else t.copy()
            next_obs=evaluate(H[ids],G[ids],B[ids],v,y,base[ids],amp,obs['p'][ids])
            step=y-x;turn=v-t
            delta=dot(dx,step)+dot(dt,turn)
            work[ids]+=1
            accept=next_obs['rate']>=total[ids]+1.e-4*np.maximum(delta,0.)
            if accept.any():
                done=ids[accept]
                for steps,h,diff,lo,hi in (
                       (scale_s,step,dx-next_obs['gs'],1.e-9,2.),
                       (scale_a,turn,dt-next_obs['gp'],1.e-7,20.)):
                    den=dot(h,diff)
                    num=norm2(h)
                    warm=np.where(num>1.e-25,np.where(den>0,num/np.maximum(den,1.e-30),
                                  1.5*steps[ids]),steps[ids])
                    steps[done]=np.clip(warm[accept],lo,hi)
                s[done]=y[accept];a[done]=v[accept]
                for key,z in obs.items():
                    if key!='steps':z[done]=next_obs[key][accept]
                path[done,it]=total[done]
            ids=ids[~accept]
            if len(ids)==0:break
            scale_s[ids]*=.5;scale_a[ids]*=.5
        blocked[ids]=True
    actual=combine(H,G,B,a) if amp else H
    W,rates,margin,power=downlink(actual,obs,16-u)
    gap,ang=residuals(obs,s,move)
    stopped=(ang<=tolerance)&(gap<=tolerance)&~blocked
    need(np.all(np.diff(path,axis=1)>=0) and
         max(abs(path[:,-1]-rates.sum(axis=1)))<1.e-7,'monotone return')
    return dict(rates=rates,power=power,margin=margin,angle=ang,gap=gap,W=W,theta=a,weights=s,prices=obs['p'],
                stopped=stopped,path=path,evaluations=work,blocked=blocked,steps=outer)
