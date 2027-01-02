"""Sum all the repeated-node integrals at once by inverse Laplace transform.

The original positive finite sums in projector.py and rate_gradient.py
remain the reference. Here Gaussian moments at the same complex abscissa
give every entry of both spherical moments. See A10 in DERIVATION.zh.md.
"""
from functools import lru_cache
from math import factorial
import numpy as np
from scipy.special import roots_genlaguerre
from rician import require
from rate_gradient import Rate


@lru_cache(maxsize=16)
def rule(n,m,step,extent):
    require(1<=m<=n<=10 and 0.<step<=.14 and 4.<=extent<=6.,'quadrature domain')
    d=n-m+1
    # The Laguerre weight includes the extra t^d.
    t,weights=roots_genlaguerre((m+1)//2,d)
    x=step*np.arange(0,1+int(np.ceil(extent/step)))
    shift=3.
    z=shift*(1.+1j*x)**2
    # Positive half of a conjugate-symmetric inverse transform.
    w=2.*step*shift/np.pi*(1.+1j*x)*np.exp(z)
    w[0]*=.5
    return t,weights/factorial(d),z,w*factorial(d)


def spectrum(n,G,step,extent,full):
    m=G.shape[-1]
    t,weights,z,w=rule(n,m,step,extent)
    delta,U=np.linalg.eigh(G)
    require(delta.min()>=-1.e-10*max(1.,delta.max()) and delta.max()<=1.e6,'Gram spectrum')
    delta=np.maximum(0.,delta)
    # F and its cross derivatives J are polynomials in the other roots.
    p=t[None,:,None]+delta[:,None,:]
    mass=weights[None,:]*p.prod(axis=-1)
    inv=1./p
    c=(mass[:,:,None]*inv).sum(axis=1)
    J=None
    if full:
        J=inv.transpose(0,2,1)@(mass[:,:,None]*inv)
        axis=np.arange(m)
        J[:,axis,axis]=0.
    # Shift the origin of the contour by the smallest eigenvalue.
    lower=delta[:,0]
    D=1./(z[None,:,None]+(delta-lower[:,None])[:,None,:])
    base=w[None,:]*np.exp(-lower)[:,None]*D.prod(axis=-1)
    return U,c,J,D,base


def moments(n,G,user,step=.068,extent=4.4,full=True):
    """Integral value and Hermitian gradient for a batch of Gram matrices."""
    m=G.shape[-1]
    d=n-m+1
    U,c,J,D,base=spectrum(n,G,step,extent,full)
    b=U[:,user,:].conj()
    wt=abs(b)**2
    FD=c[:,None,:]*D
    T=FD.sum(axis=-1)
    H=FD*D
    a=(D*wt[:,None,:]).sum(axis=-1)
    r=(H*wt[:,None,:]).sum(axis=-1)
    k=base*a**d
    h=base*d*a**(d-1)
    s=k*T+h*r
    value=s.real.sum(axis=-1)
    require(np.min(value)>=-1.e-9 and np.max(value)<=1.+1.e-9,'attenuation')
    if not full:
        return value
    extra=h*T
    if d>1:
        extra+=base*(d*(d-1))*a**(d-2)*r
    outer=b[:,:,None]*b[:,None,:].conj()
    # In the eigenbasis the resolvents are diagonal. Pair each contour
    # node with its conjugate BEFORE restoring the complex user factors.
    DT=D.transpose(0,2,1)
    angle=(DT@(h[:,:,None]*D)).real
    terms=(DT@(h[:,:,None]*H)).real
    mixed=(DT@(extra[:,:,None]*D)).real+terms+terms.transpose(0,2,1)
    idx=np.arange(m)
    M=outer*angle
    M[:,idx,idx]+=(k[:,:,None]*D).real.sum(axis=1)
    V=outer*mixed
    V[:,idx,idx]+=(s[:,:,None]*D+k[:,:,None]*H).real.sum(axis=1)
    slope=-J*M
    slope[:,idx,idx]=np.einsum('aij,ai->aj',J,M[:,idx,idx].real)
    eig=slope-V
    grad=U@eig@U.conj().transpose(0,2,1)
    return value,grad


class FastRate(Rate):
    """Evaluate A9 by the A10 contour. Optimization uses fixed rules."""
    def __init__(self,n,directions,gains,kappa,power,order=32,step=.068):
        super().__init__(n,directions,gains,kappa,power,order)
        self.step=step

    def at(self,t,full=True):
        t=np.asarray(t).reshape(self.n,2)
        A=np.exp(2j*np.pi*(t@self.u.T))
        C=self.k*(A.conj().T@A)
        score=0.
        grad=np.zeros_like(C)
        for j in range(self.m):
            q=self.root[j]
            G=np.broadcast_to(C,(len(q),self.m,self.m)).copy()
            G[:,j,:]*=q[:,None]
            G[:,:,j]*=q[:,None]
            answer=moments(self.n,G,j,self.step,full=full)
            if full:
                a,b=answer
                b[:,j,:]*=q[:,None]
                b[:,:,j]*=q[:,None]
                grad-=np.einsum('s,sij->ij',self.c[j]*self.scat[j],b)
            else:
                a=answer
            score+=self.c[j]@(1.-a*self.scat[j])
        require(np.isfinite(score),'expected rate')
        if not full:
            return float(score)
        g=4.*np.pi*self.k*((A@grad)*A.conj()).imag@self.u
        require(np.isfinite(g).all(),'physical gradient')
        return float(score),g.ravel()

    def __call__(self,flat):
        return self.at(flat,True)
