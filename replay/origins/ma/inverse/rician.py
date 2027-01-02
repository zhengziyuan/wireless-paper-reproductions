"""Inverse Gram mean for X = CN(C, I) with independent standard complex entries.

The mean is deterministic. No Monte Carlo data enter this calculation.
See README.md for the determinant and simplex identities.
"""
from functools import lru_cache
from math import factorial
import numpy as np


def require(test, what):
    if not test:
        raise ValueError(what)


def exponential_integrals(nodes):
    """Integrate exp(-t @ nodes) on sum(t)=1 with uniform simplex volume.

    Each row contains the nodes of one simplex. Multiple equal nodes are
    allowed. Scaling and squaring is batched over small upper bidiagonal
    matrices. Positive off-diagonal rescaling avoids tiny intermediate
    products. The diagonal of the exponential is known exactly.
    """
    x = np.atleast_2d(np.asarray(nodes,dtype=float))
    require(x.ndim==2 and np.isfinite(x).all() and np.min(x)>=0.,'finite nodes')
    k,n = x.shape
    if n==1:
        return np.exp(-x[:,0])
    eye = np.eye(n)
    s = np.max(x)
    levels = max(0,int(np.ceil(np.log2(4.*(1.+s)))))
    step = 2.**(-levels)
    # The diagonal shift makes the truncated exponential a sum of
    # nonnegative matrices. Its row norm after scaling is at most 1/4.
    T = np.zeros((k,n,n))
    r = np.arange(n)
    weight = x[:,:-1]+1.
    T[:,r,r] = (s-x)*step
    T[:,r[:-1],r[1:]] = weight*step
    V = eye
    for i in range(n+14,0,-1):
        V = eye + (T@V)/i
    V *= np.exp(-s*step)
    V[:,r,r] = np.exp(-x*step)
    for _ in range(levels):
        V = V@V
        step *= 2.
        V[:,r,r] = np.exp(-x*step)
    return V[:,0,-1] / np.prod(weight,axis=1)


@lru_cache(maxsize=32)
def indices(n,m):
    require(1<=m<n<=16 and m<=12,'positive inverse moment, small user array')
    a = n-m
    mask = np.arange(1<<m)
    bits = 1<<np.arange(m)
    member = (mask[:,None]&bits)>0
    sizes = np.sum(member,axis=1)
    # The all-column set is never used. Per-column exclusion selects
    # the elementary symmetric polynomials on the OTHER m-1 columns.
    c = np.array([factorial(n-1-k)/factorial(a) if k<m else 0.
                  for k in sizes])
    without = mask[:,None] & ~bits
    r = np.arange(m)
    i,j = np.triu_indices(m)
    base = np.r_[np.arange(m),np.full(a,m)]
    # Keep the repeated zero nodes last. Pad lower orders with
    # independent rows instead of dividing by small node differences.
    return member,c,without,r,i,j,base


def kernels(n,deltas):
    """Return I, I_j and I_ij. The slack exponent is n-m-1."""
    m = len(deltas)
    _,_,_,r,i,j,base = indices(n,m)
    x = np.r_[deltas,0.]
    factor = factorial(n-m-1)
    u = factor*exponential_integrals(x[base])[0]
    v = factor*exponential_integrals(np.column_stack((x[r],np.tile(x[base],(m,1)))))
    w = np.zeros((m,m))
    a = np.column_stack((x[i],x[j],np.tile(x[base],(len(i),1))))
    w[i,j] = factor*(1.+(i==j))*exponential_integrals(a)
    w[j,i] = w[i,j]
    return u,v,w


def spectrum(n,deltas):
    """Inverse means on principal axes, their Jacobian and off-diagonal slopes."""
    delta = np.array(deltas,float)
    require(delta.ndim==1 and np.all((delta>=0.)&(delta<=1.e6)),'noncentral eigenvalues')
    m = len(delta)
    member,c,without,r,_,_,_ = indices(n,m)
    I,H,B = kernels(n,delta)
    products = np.prod(np.where(member,delta,1.),axis=1)
    coef = c*products
    adj = I-member@H
    exclude = (~member).astype(float).T
    means = exclude@(coef*adj)
    # Differentiate the polynomial by omitting one factor, also at zero.
    der = c[:,None]*member*products[without]
    jac = exclude@(der*adj[:,None]+coef[:,None]*(member@B-H))
    # For i != j use H_j-H_i=(delta_i-delta_j)*B_ij.
    # This gives the continuous slope even at repeated singular values.
    slopes = np.zeros((m,m))
    for i,j in zip(*np.triu_indices(m,1)):
        use = ~member[:,i]&~member[:,j]
        w = c[np.flatnonzero(use)|(1<<i)]*products[use]
        a = -adj[use]+.5*(H[i]+H[j]-(delta[i]+delta[j])*B[i,j])
        slopes[i,j] = slopes[j,i] = w@a
    require(np.all(means>0.) and np.isfinite(means).all() and np.isfinite(jac).all()
            and np.isfinite(slopes).all(),'inverse moments')
    return means,jac,slopes


def operator(n,gram):
    """Return E inverse and a pullback for the real Hermitian inner product."""
    S = np.asarray(gram,complex)
    e,V = np.linalg.eigh(S)
    require(np.max(abs(S-S.conj().T))<=1.e-9 and min(e)>=-1.e-9*max(1.,max(e)),
            'noncentral Gram matrix')
    mu,J,K = spectrum(n,np.maximum(0.,e))
    average = (V*mu)@V.conj().T

    def pullback(weight):
        q = V.conj().T@weight@V
        a = K*q
        np.fill_diagonal(a,J.T@np.diag(q).real)
        return V@a@V.conj().T
    return average,pullback


class MeanBound:
    """Jensen ZF rate lower bound, equal stream powers, unit receiver noise."""
    def __init__(self,n,directions,gains,kappa,power):
        self.n=n
        self.m=len(gains)
        self.u=np.array(directions)
        self.k=kappa
        self.beta=np.asarray(gains)*power/(self.m*(1.+kappa))
        require(0<=kappa and min(self.beta)>0 and self.u.shape==(self.m,2),'downlink scales')

    def __call__(self,flat):
        t=np.asarray(flat).reshape(self.n,2)
        h=np.exp(2j*np.pi*(t@self.u.T))
        M,diff=operator(self.n,self.k*(h.conj().T@h))
        p=np.diag(M).real
        score=np.log1p(self.beta/p).sum()/np.log(2.)
        diag=-self.beta/(p*(p+self.beta)*np.log(2.))
        A=self.k*diff(np.diag(diag))
        grad=4.*np.pi*((h@A)*h.conj()).imag@self.u
        return float(score),grad.ravel()
