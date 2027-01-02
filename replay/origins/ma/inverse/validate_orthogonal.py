"""Controls for the loss density, order comparisons and geometric bounds."""
from itertools import combinations
from math import factorial
import numpy as np
from scipy.special import roots_jacobi, roots_legendre
from projector import evaluate,attenuation
from orthogonal import (polynomials,require,efficiencies,flat_law,projected,
                        min_correlation,windows)


def sphere(p,order=18):
    """Simplex rule for the squared components of a uniform unit vector."""
    w=np.ones(1)
    rows=np.ones((1,1))
    for j in range(p-1,0,-1):
        # Add a Beta(1,p-j) variable in front of a shorter Dirichlet.
        x,z=roots_jacobi(order,p-j-1,0)
        x=.5*(1.+x)
        z=z/z.sum()
        rows=np.vstack([np.column_stack((np.full(len(rows),r),rows*(1.-r)))for r in x])
        w=np.kron(z,w)
    require(abs(w.sum()-1.)<1.e-12 and np.max(abs(w@rows-1./p))<1.e-12,'sphere')
    return rows,w


def general(n,e,t):
    """Integrate over the simplexes in B3, retaining the polynomial terms."""
    p=len(e)
    d=n-p
    z,w=sphere(p)
    scale=0.
    proj=np.zeros(len(w))
    for j in range(p+1):
        for J in combinations(range(p),j):
            coefficient=factorial(n-1-j)/factorial(d-1)*np.prod(e[list(J)])
            scale+=coefficient
            proj+=coefficient*z[:,list(J)].sum(axis=1)
    y=np.exp(-t[:,None]*(z@e)[None,:])
    h=scale*(y@w)-t*(y@(proj*w))
    return h*t**(p-1)*(1.-t)**(d-1)/factorial(p-1)


def check():
    errors=[];lhs=[];right=[];improvement=[]
    angles=np.array([0.,.013,.3,.71,1.])
    for n,lambdas in [(3,[2.,0.]),(4,[1.,4.]),(6,[.02,.6,2.8,4.]),
                      (5,[3.,0.,3.]),(4,[1.]),(5,[0.,0.,0.,0.])]:
        e=np.array(lambdas)
        p=len(e);x=e.mean();d=n-p
        v,w=roots_legendre(80)
        t=(1.+v)*.5
        weights=w*.5
        shape=general(n,e,t)
        c=3.7
        via_density=np.exp(-c*angles[:,None]*(1.-t[None,:]))@(shape*weights)
        via_matrix=attenuation(n,np.diag([c,*e]),0,angles)
        errors.append(float(np.max(abs(via_density-via_matrix))))
        a,b=polynomials(n,p,x)
        equal=np.exp(-x*t)*((1.-t)*a+t*b)*t**(p-1)*(1.-t)**(d-1)/factorial(p-1)
        lhs.append(float(np.min(np.diff(shape/equal))))
        # More projected mean energy has the opposite density order.
        lo=projected(n,p,c,x,angles)
        hi=projected(n,p,c,x+2.,angles)
        right.extend([float(np.min(lo-hi)),float(np.min(via_density-lo))])
    rates=[]
    rng=np.random.default_rng(77531042)
    for n,m in [(4,1),(3,3),(5,3),(6,5),(8,7)]:
        b=np.geomspace(.08,40.,m)
        for k in [0.,.02,1.,12.,1000.]:
            beta=b/(1.+k);c=k*n
            a=efficiencies(n,m,c,beta)
            b0=evaluate(n,c*np.eye(m),beta,96)
            rates.append(float(np.max(abs(a-b0))))
            if m==1:continue
            h=rng.standard_normal((n,m))+1j*rng.standard_normal((n,m))
            h=h*np.sqrt(n)/np.linalg.norm(h,axis=0)
            for A in (h,np.ones_like(h)):
                Q=A.conj().T@A
                R=evaluate(n,k*Q,beta,96)
                x=c*np.clip(1.-((abs(Q)/n)**2).sum(axis=1)/(m-1)+1./(m-1),0.,1.)
                bound=efficiencies(n,m,c,beta,x=x)
                improvement.extend([float(np.min(a-bound)),float(np.min(bound-R))])
            if m==3:
                # Two almost coincident users near one corner direction.
                u=np.array([[0.,0.],[.015,.02],[-.49,.51]])
                t=rng.uniform(-1,1,(n,2))*[2.,1.]
                sc=windows(n,u,b,[2.,1.],0.,k,m)
                H=np.exp(2j*np.pi*(t@u.T))
                R=evaluate(n,k*H.conj().T@H,beta,96)
                improvement.append(float(np.min(sc['box']-R)))
    slack=1.
    for _ in range(128):
        a=np.array([[x,y]for x in (-3,-2.5,0,2.5,3)for y in (-2,-1.5,0,1.5,2)])
        p=a[rng.choice(len(a),6,replace=False)]
        u=rng.uniform(-.05,.05,(5,2))
        A=np.exp(2j*np.pi*(p@u.T))
        r=min_correlation(6,u,[3.,2.],.5)
        slack=min(slack,float((abs(A.conj().T@A)/6.-r).min()))
    result=dict(spectra=len(errors),density=max(errors),density_order=min(lhs),laplace=min(right),
                models=len(rates),orthogonal=max(rates),order=min(improvement),corner_margin=slack)
    require(max(errors)<1.e-9 and min(lhs)>-1.e-9 and min(right)>-1.e-9 and
            max(rates)<1.e-7 and min(improvement)>-1.e-7 and slack>=-1.e-10,str(result))
    return result


if __name__=='__main__':
    print(check())
