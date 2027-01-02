"""Two-stage phase criterion and monotone alternating rate updates."""
import numpy as np
from channel import combine,need
from instant_solver import (
    evaluate,adj,scale,norm2,mv,dot,diag,downlink,residuals,simplex,LN2
)
from joint import update


def penalty(H,k):
    h=H[:,:k]
    v=h/np.sqrt(scale(h).sum(axis=2,keepdims=True))
    a=np.eye(16)-adj(v)@v
    return a@adj(a)


def two_eval(H,G,R,t,metric):
    phi=np.exp(1j*t)
    c=H[:,-R.shape[1]:]+(R*phi[:,None,:])@G
    A=c@metric
    off=(c@adj(c))*(1.-np.eye(c.shape[1]))
    energy=(A*c.conj()).real.sum(axis=(1,2))
    reject=.5*scale(off).sum(axis=(1,2))
    diff=A-off@c
    v=((G@adj(diff))*R.transpose(0,2,1)).sum(axis=2)
    gradient=-2.*np.imag(phi*v)
    return energy-reject,gradient,energy+reject


def phase_only(H,G,R,theta,cap=500,tol=1.e-7):
    n,m=theta.shape;u=R.shape[1]
    metric=penalty(H,16-u)
    a=theta.copy()
    value,g,terms=two_eval(H,G,R,a,metric)
    start=value.copy()
    unit=np.eye(m)
    # Positive rescaling leaves maximizers unchanged. Fix one divisor per
    # channel; a moving normalization would change the derivative.
    divisor=np.maximum(1.,terms)
    g=g/divisor[:,None]
    L=np.tile(unit*10.,(n,1,1))
    steps=np.zeros(n,int);calls=np.ones(n,int);stuck=np.zeros(n,bool)
    for it in range(1,cap+1):
        ids=np.flatnonzero((norm2(g)>tol**2)&~stuck)
        if len(ids)==0:break
        steps[ids]+=1
        d=mv(L[ids],g[ids])
        d/=np.maximum(1.,np.max(abs(d),axis=1)/np.pi)[:,None]
        change=1.e-4*dot(d,g[ids])*divisor[ids]
        for line in range(28):
            t=a[ids]+d
            v,b,_=two_eval(H[ids],G[ids],R[ids],t,metric[ids])
            calls[ids]+=1
            ok=(v>=value[ids]+np.maximum(0.,change))
            if np.any(ok):
                idx=ids[ok]
                grad=b[ok]/divisor[idx,None]
                L[idx]=update(L[idx],d[ok],g[idx]-grad)
                g[idx]=grad
                value[idx]=v[ok]
                a[idx]=t[ok]
            ids=ids[~ok]
            if not len(ids):break
            d=.5*d[~ok]
            change=.5*change[~ok]
        stuck[ids]=True
    norm=np.sqrt(norm2(g))
    need(np.all(value>=start),'two-stage monotonicity')
    return a,dict(stopped=(norm<=tol)&~stuck,blocked=stuck,steps=steps,evaluations=calls,
                  error=norm,raw=norm*divisor,before=start,after=value,divisor=divisor)


def passive(H,G,B,theta,W):
    """True sum rate and angle derivative at a fixed feasible downlink."""
    u=B.shape[1];k=16-u
    phi=np.exp(1j*theta)
    z=(H[:,k:]+(B*phi[:,None,:])@G)@W
    ix=np.eye(16)[k:]
    other=1.-ix
    F=scale(z)
    d=1.+(F*other).sum(axis=2)
    s=diag(F[:,:,k:])
    value=np.log1p(s/d).sum(axis=1)/LN2
    c=(ix-other*(s/d)[:,:,None])/(LN2*(s+d)[:,:,None])
    grad=-2.*np.imag(phi*np.sum(((G@W)@adj(z*c))*B.transpose(0,2,1),axis=2))
    return value,grad
