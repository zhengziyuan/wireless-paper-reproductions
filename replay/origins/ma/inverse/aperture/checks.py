"""Numerical regression tests for C2–C7. These do not fit any plotted curve."""
import json
from math import factorial
import numpy as np
from scipy.stats import ncx2,poisson
from scipy.special import eval_laguerre,betaincc
from scipy.integrate import quad
from prediction import (N,M,D,Region,STEP,SIZE,Y,J,reference,matrix,cell_bounds,require)
from coordinate import trial_values,value,construct,valid


def tail():
    # C4. Compare the count mixture with the moment expression, then with
    # the survival function of the proposed upper law. Include r < b.
    points=0
    diff=-np.inf
    worst=0.
    k=np.arange(350)
    for n in (1,2,3,5,9,14):
        for r in (.01,.3,1.,2.,7.,11.):
            for b in (0.,.1,1.,2.,5.,11.,r):
                for p in (.0001,.01,.1,.25,.49,.84,.9999):
                    left=poisson.pmf(k,b*b)@betaincc(n,k+1,p)
                    moment=(1.-p)*np.exp(-p*b*b)*sum(
                        p**j*eval_laguerre(j,-(1.-p)*b*b) for j in range(n))
                    right=ncx2.sf(2.*p*r*r,2*n,2.*(r-b)**2)
                    worst=max(worst,abs(moment-left))
                    diff=max(diff,left-right)
                    points+=1
    require(worst<2.e-13 and diff<2.e-13,'Beta tails')
    return dict(cases=points,identity=float(worst),excess=float(diff))


def evaluate(d,beta,z,tau):
    # Direct s/beta quadrature, with independent splits for small scales.
    v=1.+tau
    def integrand(t,slope):
        s=beta*t
        base=1.+v*s
        logq=-d*np.log1p(v*s)-z*s/base
        term=beta*np.exp(logq)/base if slope else -np.expm1(logq)/t
        return np.exp(-t)*term/np.log(2.)
    pivot=1./(beta*(d*v+z))
    breaks=[0.,*sorted({p for p in [pivot*10.**j for j in range(-2,8)] if 0.<p<1.}),1.,10.,70.]
    return np.array([sum(quad(integrand,l,u,args=(slope,),epsabs=5.e-13,epsrel=5.e-13)[0]
                            for l,u in zip(breaks,breaks[1:])) for slope in (False,True)])


def integrals():
    count=0
    worst=excess=0.
    for d in (1,2,4):
        for beta in (.001,.1,1.,100.,1.e4):
            for tau in (0.,.8,5.):
                for z in (0.,.01,1.,100.,6000.):
                    y,b=reference(d,beta,z,tau,extra=0,order=160)
                    direct=evaluate(d,beta,z,tau)
                    worst=max(worst,float(max(abs(np.array([y[0],b[0]])-direct))))
                    other=np.array([0.,.1,1.,100.,1.e4])
                    tangent=y+(other-z)*b
                    result,_=reference(d,beta,other,tau,extra=0,order=160)
                    loose,_=reference(d,beta,z,tau,extra=1,order=160)
                    excess=max(excess,float((result-tangent).max()),float(y[0]-loose[0]))
                    count+=1
    require(worst<2.e-10 and excess<2.e-10,'direct rate, tangent and mixture')
    return dict(cases=count,reference=worst,excess=excess)


def aperture_tests():
    rng=np.random.default_rng(116)
    worst=grid=0.
    lookups=0
    excess=-np.inf
    for u in [rng.uniform(-.9,.9,(M,2)),np.zeros((M,2)),rng.normal(0.,.01,(M,2))]:
        ap=Region(u)
        a,b=SIZE
        r=ap.depth
        mixes=rng.normal(size=(len(Y),11))
        vals=(ap.fine@mixes).reshape(a*r+1,b*r+1,-1)
        maxima=np.array([vals[i*r:(i+1)*r+1,j*r:(j+1)*r+1].max(axis=(0,1))
                         for i in range(a)for j in range(b)])
        cut=np.sort(maxima,axis=0)[-N:].mean(axis=0)
        grid=max(grid,float(np.max(abs(cut-cell_bounds(ap.fine,r,mixes)))))
        # Test points inside each cell, including all boundary corners.
        origins=np.stack(np.meshgrid(np.arange(a),np.arange(b),indexing='ij'),axis=-1).reshape(a*b,2)
        delta=np.vstack((rng.random((200,2)),[[0.,0.],[0.,1.],[1.,0.],[1.,1.]]))
        xy=(origins[:,None,:]+delta)*STEP-[3.,2.]
        h=np.cos((2.*np.pi*xy)@(u[Y]-u[J]).T)
        excess=max(excess,float(np.max((h@mixes).max(axis=1)-maxima-ap.error@abs(mixes))))
        for k in (.01,3.,1000.):
            beta=np.arange(1,M+1,dtype=float)/(1.+k)
            _,record=construct(ap,k,beta,D)
            for j in (0,1,3,5):
                ids=record['selected'][:j]
                ok=valid(ap.aperture,ids)
                scores=trial_values(ap.responses,ids,k,beta,D)
                targets=np.flatnonzero(ok)[::9]
                exact=np.array([value(ap.responses,ids+[int(t)],k,beta,D)for t in targets])
                worst=max(worst,float(np.max(abs(scores[targets]-exact))))
                lookups+=len(targets)
            G=k*ap.responses[record['selected']].conj().T@ap.responses[record['selected']]+D*np.eye(M)
            inv=np.linalg.inv(G)
            for i in range(M):
                col=inv[:,i]/inv[i,i]
                require(abs(col.conj()@G@col-1./inv[i,i])<5.e-9,'ridge solution')
    require(worst<5.e-9 and grid<2.e-12 and excess<2.e-12,'inverse updates and cells')
    return dict(lookups=lookups,inverse=worst,cell=grid,excess=excess)


def run():
    return dict(tail=tail(),integral=integrals(),grid=aperture_tests())


if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))

