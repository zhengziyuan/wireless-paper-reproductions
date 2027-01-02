"""Choose resource and user prices with a small smooth proxy.

This is only a search for better prices. The final upper bound is
recomputed on the *entire* phase domain for those fixed prices.
"""
import numpy as np
from scipy.optimize import minimize
from envelope import (absolute_forms,paid_forms,controls,costs,noise_floor,
                      simplex,hermitian)


def coherent(ch):
    r=ch.d.conj()
    angles=np.angle(np.einsum('jin,jinm->jim',r,ch.J))
    z=np.exp(-1j*angles)
    h=ch.d+np.einsum('jinm,jim->jin',ch.J,z)
    eta=1.+ch.gv+np.abs(ch.gd+np.sum(ch.g*z,axis=-1))**2
    return h,eta


def suggest(ch,cfg,rho,stamp,kind):
    # A separate coherent phase for each satellite and target.
    # This device chooses candidate prices, not downlink beams.
    ref=costs(ch,cfg,rho)
    h,e=coherent(ch)
    if kind=='paid':
        _,_,B,H,*_=paid_forms(ch,ref,1.)
    else:
        e=noise_floor(ch)[None,:]
        _,_,H=absolute_forms(ch,ref,1.)
        B=ch.cov/noise_floor(ch)[None,:,None,None]
        H=H/noise_floor(ch)[None,:,None,None]
    A=h/np.sqrt(e[...,None])
    j,u,n=h.shape
    # Extra variable is a common upper bound on the normalized ratios.
    vals=np.r_[stamp,rho]
    scale=np.maximum(vals,.002)
    pg=ch.psi/cfg.limit
    ps=ch.identity/cfg.power
    def calc(point):
        t=point[:u]
        r=point[u:]
        z=pg*r[0]+ps*r[1:,None,None]
        M=z+(t[None,:,None,None]*(B+H)).sum(axis=1)
        D=hermitian(M[:,None]-t[None,:,None,None]*H)
        W=np.linalg.solve(D,A[...,None])[...,0]
        g=np.einsum('jkn,jkn->jk',A.conj(),W).real
        def quad(q):
            p=np.einsum('jinm,jkm->jikn',q,W,optimize=False)
            return np.einsum('jkn,jikn->jki',W.conj(),p).real
        a=quad(B+H)
        a-=np.einsum('jkn,jknm,jkm->jk',W.conj(),H,W).real[...,None]*np.eye(u)
        J=np.empty((j,u,u+1+j))
        J[:,:,:u]=g[...,None]*np.eye(u)-t[None,:,None]*a
        J[:,:,u]=-t[None,:]*np.einsum('jkn,jnm,jkm->jk',W.conj(),pg,W).real
        J[:,:,u+1:]=-t[None,:,None]*np.sum(np.abs(W)**2,axis=2)[...,None]*np.eye(j)[:,None,:]/cfg.power
        return (g*t).ravel(),J.reshape(j*u,-1)
    level=max(calc(vals)[0])
    coef=np.r_[scale,level]
    X=np.r_[vals,level]/coef
    E=np.zeros((2,len(X)))
    E[0,:u]=scale[:u]
    E[1,u:-1]=scale[u:]
    old,store=[],[]
    def info(x):
        if not old or not np.array_equal(x,old[0]):
            val,grad=calc(x[:-1]*scale)
            old[:]=[x.copy()]
            store[:]=[x[-1]-val/level,np.column_stack((-grad*scale[None,:]/level,np.ones(j*u)))]
        return store
    rules=[dict(type='eq',fun=lambda x:E@x-1.,jac=lambda x:E),
           dict(type='ineq',fun=lambda x:info(x)[0],jac=lambda x:info(x)[1])]
    d=np.eye(len(X))[-1]
    ans=minimize(lambda x:x[-1],X,jac=lambda x:d,method='SLSQP',
        bounds=[(1.e-6,None)]*u+[(0.,None)]*(2+j),constraints=rules,
        options={'maxiter':60,'ftol':1.e-9})
    q=ans.x*coef
    return simplex(q[u:-1]),simplex(q[:u]),(ans.nit,ans.status)

