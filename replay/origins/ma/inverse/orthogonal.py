"""ZF upper references for equal fixed stream powers, see ORTHOGONAL.zh.md.

The term 'orthogonal' refers to deterministic mean columns. Scattered
channels remain random. No orthogonal realized channel is assumed.
"""
from functools import lru_cache
from math import comb, factorial
import numpy as np
from scipy.special import roots_legendre
from projector import require,attenuation


def polynomials(n,p,x):
    """P_0,D_0 for p equal eigenvalues x in the projected mean Gram."""
    require(n>p>=1 and x>=0.,'density parameters')
    norm=factorial(n-p-1)
    terms=[factorial(n-1-j)*x**j/norm for j in range(p+1)]
    return sum(comb(p,j)*z for j,z in enumerate(terms)),sum(comb(p-1,j)*terms[j]for j in range(p))


@lru_cache(maxsize=128)
def flat_law(n,p,x,order):
    """Quadrature rule for V, the retained proportion of mean energy."""
    require(order>=24,'quadrature order')
    if not p:return np.ones(1),np.ones(1)
    a,b=polynomials(n,p,x)
    u,w=roots_legendre(order)
    # t=1-V. The logarithmic scale resolves the thin layer near t=0
    # at large noncentrality without taking a difference of exponentials.
    scale=1.+x
    end=np.log1p(scale)
    y=(1.+u)*(.5*end)
    t=np.expm1(y)/scale
    # At high K the far tail may be smaller than any floating-point
    # number. Check the retained probability mass before normalization.
    with np.errstate(under='ignore'):
        weights=(w*.5*end*np.exp(y)/scale*t**(p-1)*(1.-t)**(n-p-1)*
                 np.exp(-x*t)*((1.-t)*a+t*b)/factorial(p-1))
    require(np.isfinite(weights).all()and min(weights)>=0. and
            abs(weights.sum()-1.)<1.e-9,'density normalization')
    return 1.-t,weights/weights.sum()


def projected(n,p,c,x,tau,order=96):
    """Laplace factor due to the desired mean column with energy c."""
    v,w=flat_law(n,p,float(x),order)
    return np.exp(-c*np.asarray(tau)[:,None]*v[None])@w


def efficiencies(n,m,c,beta,x=None,r=None,order=96):
    """Individual rates or upper bounds, with d=n-m+1 held fixed.

    Pass x for the projected flat spectrum in B4. With no x or r use
    orthogonal equal-length mean columns. Pass r for the separate nearest-
    pair relaxation. The two relaxations must be evaluated separately.
    """
    require(n>=m>=1 and c>=0. and order>=24 and not (x is not None and r is not None),
            'ZF reference dimensions')
    beta=np.asarray(beta,float).reshape(-1)
    require(beta.size and np.isfinite(beta).all()and beta.min()>0.,'positive user strength')
    d=n-m+1
    u,v=roots_legendre(order)
    k=n+c
    end=np.log1p(40.*k*beta)
    y=.5*end[:,None]*(1.+u[None,:])
    s=np.expm1(y)/k
    tau=s/(1.+s)
    if r is None:
        x=np.broadcast_to(c if x is None else x,beta.shape)
        require(np.all((x>=0.)&(x<=c)),'projected energy')
        # Work in loss, avoiding cancellation of two nearly unit values.
        loss=np.empty_like(s)
        for a in np.unique(x):
            ix=(x==a)
            h,w=flat_law(n,m-1,float(a),order)
            mu=(-np.expm1(-c*tau[ix].reshape(-1,1)*h[None,:]))@w
            loss[ix]=mu.reshape(-1,order)
    else:
        r=np.broadcast_to(r,beta.shape)
        require(m>=2 and np.all((r>=0.)&(r<=1.)),'pair correlations')
        loss=np.empty_like(s)
        for j,a in enumerate(r):
            # In this branch only the projection of the desired MEAN
            # is relaxed to a pair. Its scatter rank must stay d.
            gram=c*np.array([[1.,a],[a,1.]])
            loss[j]=1.-attenuation(n,gram,0,tau[j])
    ln=-d*np.log1p(s)
    main=-np.expm1(ln)+np.exp(ln)*loss
    integrand=np.exp(-s/beta[:,None])*main/(-np.expm1(-y))
    value=.5*end*(integrand@v)/np.log(2.)
    require(np.isfinite(value).all()and value.min()>0.,'reference rate')
    return value


def min_correlation(n,u,box,spacing=0.):
    """Guaranteed normalized pair correlations over a rectangular box.

    box contains the two half widths. Count possible positions in strict
    corner triangles before bounding the real projection of the phasors.
    """
    a=np.asarray(u,float)
    b=np.asarray(box,float)
    require(n>=2 and a.ndim==2 and a.shape[1]==2 and b.shape==(2,) and
            b.min()>0. and 0.<=spacing<=2*b.min(),'array geometry')
    delta=abs(a[:,None,:]-a[None,:,:])
    w=2.*(delta@b)
    dx,dy=delta[:,:,0],delta[:,:,1]
    norm=np.hypot(dx,dy)
    one=spacing*np.divide(dx*dy,norm,out=np.zeros_like(dx),where=norm>0.)
    two=spacing*np.minimum(dx,dy)
    def lower(z):
        return np.cos(np.pi*np.minimum(1.,np.maximum(0.,w-2.*z)))
    v=min(n,2)*lower(0.)+min(max(n-2,0),2)*lower(one)+max(n-4,0)*lower(two)
    ans=np.clip(v/n,0.,1.)
    np.fill_diagonal(ans,0.)
    return ans


def windows(n,u,gains,box,spacing,k,power,order=96):
    """Return per-user bounds for a fixed user geometry and all placements."""
    m=len(gains);p=m-1
    require(n>=m>1 and len(u)==m and k>=0. and power>0.,'model dimensions')
    beta=np.asarray(gains)*power/((1+k)*m)
    c=k*n
    d=n-p
    orth=efficiencies(n,m,c,beta,order=order)
    upper=np.log2(1.+beta*(d+c))
    result={'simple':upper,'orthogonal':orth}
    for name,gap in [('box',0.),('spaced',spacing)]:
        corr=min_correlation(n,u,box,gap)
        r=corr.max(axis=1)
        idx=r>0.
        flat=orth.copy()
        pair=np.full_like(orth,np.inf)
        if idx.any():
            projected_energy=c*np.maximum(0.,1.-np.sum(corr[idx]**2,axis=1)/p)
            flat[idx]=efficiencies(n,m,c,beta[idx],x=projected_energy,order=order)
            pair[idx]=efficiencies(n,m,c,beta[idx],r=r[idx],order=order)
        result[name]=np.minimum(np.minimum(flat,pair),orth)
    chain=list(result.values())
    require(max(np.max(b-a)for a,b in zip(chain,chain[1:]))<1.e-7,'nested upper bounds')
    return result
