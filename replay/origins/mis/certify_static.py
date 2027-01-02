"""Stationary-aperture upper bounds by a primal and dual semidefinite test.

Keep the user weights on the simplex and the diagonal power prices
positive. The barrier search is a proposal generator. The bound itself
uses a fresh singular-value computation, independent of the Newton
residual. Correlation matrices bound the relaxation, not a rank-one beam.
"""
import argparse
import math
import json
from pathlib import Path
import numpy as np
from scipy.linalg import cho_solve,solve_triangular
from aperture import HERE,need,read
from comm_grid import parse,SNR,Downlink
from both_links import bound


def steering(code):
    a,b,k=parse(code)
    need(math.prod(b)==0,'stationary')
    return np.sqrt(SNR)*Downlink(a,b,k).A


def scores(C,d,w):
    # Set sigma to the norm on the priced unit sphere, squared.
    op=C*np.sqrt(w[:,None]/d)
    sigma=float(np.linalg.svd(op,compute_uv=False)[0])**2
    return float(sigma*d.sum())


def slack(C,d,w):
    B=np.diag(d)-(C.conj().T*w)@C
    return (B+B.conj().T)*.5


def lower(C,L):
    # The correlation matrix B^(-1) with its diagonal normalized to one.
    # Form a factor, which proves the positive semidefinite constraint
    # without comparing its smallest eigenvalue with floating-point zero.
    V=solve_triangular(L.conj().T,np.eye(len(L)),lower=False,check_finite=False)
    V/=np.linalg.norm(V,axis=1,keepdims=True)
    need(max(abs(np.linalg.norm(V,axis=1)-1.))<1.e-9,'unit diagonal')
    val=float(np.min(np.sum(abs(C@V)**2,axis=1)))
    return val,V


def derivatives(C,L,w,mu):
    m=C.shape[1]
    B=cho_solve((L,True),np.eye(m),check_finite=False)
    CB=C@B
    D=CB@C.conj().T
    g=np.r_[1.-mu*B.diagonal().real,mu*(D.diagonal().real-1./w)]
    h=np.block([[abs(B)**2,-(abs(CB.T)**2)],
                [-(abs(CB)**2),abs(D)**2+np.diag(w**-2)]])
    return g,mu*.5*(h+h.T)


def estimate(C,d,w,mu):
    if min(w)<=0 or min(d)<=0:return None,np.inf
    try:
        L=np.linalg.cholesky(slack(C,d,w))
    except np.linalg.LinAlgError:
        return None,np.inf
    value=d.sum()-mu*(2*np.log(L.diagonal().real).sum()+np.log(w).sum())
    return L,float(value)


def optimize(code):
    C=steering(code)
    k,m=C.shape
    w=np.ones(k)/k
    start=scores(C,np.ones(m),w)
    d=np.full(m,2.*start/m)
    mu=start/(m+k)
    normal=np.r_[np.zeros(m),np.ones(k)]
    steps=0
    best=None
    for phase in range(15):
        L,f=estimate(C,d,w,mu)
        need(L is not None,'interior point')
        for _ in range(40):
            g,H=derivatives(C,L,w,mu)
            scale=np.maximum(1.e-15,np.sqrt(np.diag(H)))
            inv=1./scale
            H=inv[:,None]*H*inv
            P=inv[:,None]*np.linalg.solve(H+1.e-13*np.eye(m+k),
                   inv[:,None]*np.column_stack((g,normal)))
            q=P[:,1]*(normal@P[:,0])/(normal@P[:,1])-P[:,0]
            descent=float(g@q)
            if descent>=-2.e-13*start:break
            t=1.
            for _ in range(46):
                alt=d+t*q[:m];u=w+t*q[m:]
                u/=u.sum()
                chol,value=estimate(C,alt,u,mu)
                if chol is not None and value<=f+.01*t*descent:break
                t*=.5
            else:break
            steps+=1
            d,w,L,f=alt,u,chol,value
        ub=scores(C,d,w)
        lb,V=lower(C,L)
        need(lb<=ub+1.e-7,'weak duality')
        # Independently retain the tighter dual point and the better
        # feasible correlation matrix. They need not use the same weights.
        record=dict(price=d.tolist(),user_weights=w.tolist(),mu=mu)
        if best is None or ub<best['upper']:
            if best is None:best={}
            best.update(upper=ub,dual=record)
        if 'lower'not in best or lb>best['lower']:
            best.update(lower=lb,primal=record)
        if best['upper']-best['lower']<3.e-7*max(1.,best['upper']):break
        mu*=.22
    best.update(code=code,steps=steps,barriers=phase+1)
    return best


def verify(code,rec,previous):
    need(code==rec['code'],'configuration')
    C=steering(code)
    k,m=C.shape
    def extract(name):
        z=rec[name]
        d=np.asarray(z['price']);w=np.asarray(z['user_weights'])
        need(d.shape==(m,)and w.shape==(k,)and np.isfinite(np.r_[d,w]).all(),'dimensions')
        need(min(d)>0 and min(w)>0 and abs(w.sum()-1.)<1.e-10,'admissible')
        return d,w
    d,w=extract('dual')
    upper=scores(C,d,w/w.sum())
    need(abs(upper-rec['upper'])<1.e-8,'dual certificate')
    d,w=extract('primal')
    L=np.linalg.cholesky(slack(C,d,w))
    value,V=lower(C,L)
    need(abs(value-rec['lower'])<2.e-5*max(1.,upper),'correlation matrix')
    old=bound(code,previous)
    ub=min(rec['upper'],old)
    need(value<=ub+1.e-7,'relaxation bracket')
    return ub


def verified(root=HERE):
    old=read(root/'independent'/'fixed-bounds.json')
    data=read(root/'diagonal-prices.json')
    need(set(old)==set(data)and len(old)==127,'aperture coverage')
    return {code:verify(code,rec,old[code])for code,rec in data.items()}


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--case',help='Compute fresh weights for e.g. 8x8-0x0-16')
    opt=cli.parse_args()
    if opt.case:
        result=optimize(opt.case)
        verify(opt.case,result,read(HERE/'independent'/'fixed-bounds.json')[opt.case])
        print(json.dumps(result,allow_nan=False))
    else:
        print('Verified stationary semidefinite bounds for',len(verified()),'apertures.')
