"""Differentiate the expected ZF rates without differentiating eigenvectors.

The projection expectation is an integral over a fixed unit sphere. Its
Gram derivative is the sum of a volume derivative and an exponential
derivative. Neither needs division by a singular-value gap.
"""
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial
import numpy as np
from scipy.special import roots_legendre
from rician import exponential_integrals,require
from projector import powers


@lru_cache(maxsize=32)
def stencil(n,m):
    d=n-m+1
    powers(n,m)
    # p^d yy^H is the mixed derivative of p^(d+1)/(d+1)^2 with
    # respect to the complex incident direction and its conjugate.
    ll=[np.bincount(p,minlength=m) for p in combinations_with_replacement(range(m),d+1)]
    factors=np.array([factorial(d)**2/np.prod([factorial(v)for v in k]) for k in ll])
    L=np.array(ll)
    base=np.array([np.repeat(np.arange(m),1+t)for t in L])
    keys={}
    extra=np.array([[keys.setdefault(tuple(t+j),len(keys))for j in np.eye(m,dtype=int)] for t in L])
    more=np.array([np.repeat(np.arange(m),1+np.array(t)) for t in keys])
    i,j=np.triu_indices(m)
    active=np.nonzero((L[:,i]*L[:,j])>0)
    r,b=active
    eye=np.eye(m,dtype=int)
    h,k=i[b],j[b]
    exponent=L[r]-eye[h]-eye[k]*(h!=k)[:,None]
    require(np.all(exponent>=0),'phase polynomial')
    coef=factors[r]*L[r,h]*L[r,k]
    sets,volume,*_=powers(n,m)
    sub=(~sets).astype(float)
    c=np.array([factorial(n-1-s)/factorial(d) if s<=m-2 else 0. for s in sets.sum(axis=1)])
    cross=c[:,None,None]*sub[:,:,None]*sub[:,None,:]
    cross[:,np.arange(m),np.arange(m)]=0.
    return L,base,extra,more,r,h,k,exponent,coef,sets,volume,cross


def projection_gradient(n,G,user):
    """Return A and dA/dG for a batch of scaled Hermitian Gram matrices."""
    m=G.shape[-1]
    L,base,extra,more,r,h,k,exponent,coef,sets,vol,cross=stencil(n,m)
    delta,U=np.linalg.eigh(G)
    require(delta.min()>=-1.e-10*max(1.,delta.max()) and delta.max()<=1.e6,'spectrum')
    delta=np.maximum(0.,delta)
    g=U[:,user,:].conj()
    poly=np.prod(np.where(sets[None],delta[:,None,:],1.),axis=2)
    A=poly@vol
    J=np.einsum('az,zij->aij',poly,cross)
    # Each extra simplex factor x_j adds one node j and a factor L_j+1.
    def moments(p):
        z=delta[:,p]
        return exponential_integrals(z.reshape(-1,z.shape[2])).reshape(len(z),-1)
    I=moments(base)
    B=np.einsum('aj,pj,apj->ap',A,L+1,moments(more)[:,extra])
    f=coef[None,:]*np.prod((abs(g[:,None,:])**2)**exponent[None],axis=2)
    f=f*np.where(h==k,1.,g[:,h]*g[:,k].conj())
    def matrix(weight):
        v=np.zeros((m,m,len(G)),complex)
        np.add.at(v,(h,k),(weight[:,r]*f).T)
        v[k,h]=v[h,k].conj()
        return v.transpose(2,0,1)
    M=matrix(I)
    T=matrix(B)
    axis=np.arange(m)
    diag=M[:,axis,axis].real
    value=(A*diag).sum(axis=1)
    slope=-J*M
    slope[:,axis,axis]=np.einsum('aij,ai->aj',J,diag)
    grad=U@(slope-T)@U.conj().transpose(0,2,1)
    return value,grad


class Rate:
    """A fixed, smooth quadrature rule for the equal-power sum rate."""
    def __init__(self,n,directions,gains,kappa,power,order=32):
        self.n=n
        self.m=m=len(gains)
        self.u=np.asarray(directions,float)
        self.d=n-m+1
        self.k=kappa
        self.beta=np.asarray(gains)*power/(m*(1.+kappa))
        require(0<=kappa and min(self.beta)>0 and self.u.shape==(m,2),'input')
        z,w=roots_legendre(order)
        k=n*(1.+kappa)
        h=.5*np.log1p(k*40.*self.beta)
        u=h[:,None]*(z[None]+1.)
        self.s=s=np.expm1(u)/k
        self.c=h[:,None]*w*np.exp(-s/self.beta[:,None])/(-np.expm1(-u)*np.log(2.))
        self.root=np.sqrt(s/(1.+s))
        self.scat=(1.+s)**(-self.d)

    def __call__(self,flat):
        t=np.asarray(flat).reshape(self.n,2)
        A=np.exp(2j*np.pi*(t@self.u.T))
        C=self.k*(A.conj().T@A)
        score=0.
        grad=np.zeros_like(C)
        for j in range(self.m):
            q=self.root[j]
            G=np.broadcast_to(C,(len(q),self.m,self.m)).copy()
            G[:,j,:]*=q[:,None]
            G[:,:,j]*=q[:,None]
            a,b=projection_gradient(self.n,G,j)
            b[:,j,:]*=q[:,None]
            b[:,:,j]*=q[:,None]
            score+=self.c[j]@(1.-a*self.scat[j])
            grad-=np.einsum('s,sij->ij',self.c[j]*self.scat[j],b)
        g=4.*np.pi*self.k*((A@grad)*A.conj()).imag@self.u
        require(np.isfinite(score) and np.isfinite(g).all(),'physical rate and gradient')
        return float(score),g.ravel()

