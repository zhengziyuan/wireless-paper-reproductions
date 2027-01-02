"""Unconditional ZF rate by a scalar Laplace integral for each user.

The noncentral mean may have arbitrary rank. The scatter coordinates are
independent standard circular complex normal. No fading samples are needed.
"""
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial
import numpy as np
from scipy.special import roots_legendre
from rician import require, exponential_integrals


@lru_cache(maxsize=32)
def powers(n,m):
    """Triples of exponent arrays, their coefficients and repeated nodes."""
    d=n-m+1
    require(1<=m<=n<=10 and m<=8,'scale intended for small antenna layouts')
    subsets=(np.arange(1<<m)[:,None] & (1<<np.arange(m)))>0
    sizes=subsets.sum(axis=1)
    ratios=np.array([factorial(n-s)/factorial(d) for s in sizes])
    volume=ratios[:,None]*(~subsets)
    exponents=[]
    coeff=[]
    repeated={}
    key=[]
    for p in combinations_with_replacement(range(m),d):
        L=np.bincount(p,minlength=m)
        multi=factorial(d)**2 / np.prod([factorial(z)for z in L])
        exponents.append(L)
        coeff.append(multi*(1+L))
        key.append([repeated.setdefault(tuple(sorted(p+(j,))),len(repeated)) for j in range(m)])
    nodes=np.column_stack((np.tile(np.arange(m),(len(repeated),1)),list(repeated)))
    return subsets,volume,np.array(exponents),np.array(coeff),np.array(key),nodes


def attenuation(n,gram,user,tau):
    """E exp(-tau ||Q mu_i||^2), Q projects away the other random columns."""
    S=np.array(gram,complex)
    x=np.atleast_1d(tau)
    m=len(S)
    require(np.min(x)>=0. and np.max(x)<=1. and S.shape==(m,m) and 0<=user<m,'Laplace domain')
    require(x.ndim==1 and np.isfinite(S).all() and
            np.max(abs(S-S.conj().T))<=1.e-10*max(1.,np.max(abs(S))),'Hermitian Gram')
    e=np.linalg.eigvalsh(S)
    require(e.min()>=-1.e-10*max(1.,e.max()) and e.max()<=1.e6,'positive Gram')
    sets,volume,L,b,keys,nodes=powers(n,m)
    C=np.broadcast_to(S,(len(x),m,m)).copy()
    C[:,:,user]*=np.sqrt(x)[:,None]
    C[:,user,:]*=np.sqrt(x)[:,None]
    delta,U=np.linalg.eigh(C)
    require(delta.min()>=-1.e-10*max(1.,delta.max()) and delta.max()<=1.e6,'Gram spectrum')
    delta=np.maximum(0.,delta)
    w=abs(U[:,user,:])**2
    # Compressed determinant. For a subset J, its multiplier is the
    # sum of x_j over the complementary eigen-coordinates.
    A=np.prod(np.where(sets[None],delta[:,None,:],1.),axis=2)@volume
    weights=np.prod(w[:,None,:]**L[None],axis=2)
    data=delta[:,nodes]
    D=exponential_integrals(data.reshape(-1,n+2)).reshape(len(x),-1)
    ans=np.einsum('ak,kj,aj,akj->a',weights,b,A,D[:,keys])
    require(min(ans)>=0. and max(ans)<=1.+5.e-10 and
            np.all(ans>=np.exp(-x*S[user,user].real)-5.e-10),'projector Laplace range')
    return ans


def evaluate(n,gram,beta,order=48,limit=40.):
    """Return one spectral efficiency per user, in bit/s/Hz.

    The scalar integral is truncated after s = limit * beta. Its remaining
    absolute tail is below exp(-limit)/(limit log(2)) per user. The fixed
    quadrature order itself carries no such error guarantee.
    """
    S=np.array(gram,complex)
    m=len(S)
    require(len(beta)==m and min(beta)>0. and limit>0. and np.isfinite(beta).all(),
            'positive downlink scales')
    d=n-m+1
    z,w=roots_legendre(order)
    values=[]
    for i,scale in enumerate(beta):
        k=n+S[i,i].real
        upper=np.log1p(k*limit*scale)
        u=.5*upper*(1.+z)
        s=np.expm1(u)/k
        tau=s/(1.+s)
        a=attenuation(n,S,i,tau)
        log_scatter=-d*np.log1p(s)
        loss=-np.expm1(log_scatter)+np.exp(log_scatter)*(1.-a)
        integrand=np.exp(-s/scale)*loss/(-np.expm1(-u))
        values.append(.5*upper*(w@integrand)/np.log(2.))
    return np.array(values)


def sum_rate(t,u,b,kappa,power,order=48):
    h=np.exp(2j*np.pi*(np.asarray(t)@np.asarray(u).T))
    beta=power*np.asarray(b)/((1.+kappa)*len(b))
    return float(np.sum(evaluate(len(t),kappa*(h.conj().T@h),beta,order)))
