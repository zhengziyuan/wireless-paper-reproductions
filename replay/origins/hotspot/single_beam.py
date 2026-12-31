"""Solve the one-served-user problem with the historical diagonal power constraint.

The other hotspot users have zero target. This is a benchmark in a restricted
class for U greater than one. It does not certify the multiuser optimum.
"""
import numpy as np
import math
from read_moments import need,los,moments

def adj(x):
    return np.swapaxes(x.conj(),-2,-1)


def physical(layout,db,ground=100.,reflected=0.):
    h,g,r=los(layout)
    b=10.**(db/10)
    m=np.asarray(layout['mu_S_u']).ravel()
    m0=float(np.asarray(layout['mu_S_0']).item())
    return h,g,r,b,m,m0,float(ground),float(reflected)


def covariance(x,u,phase):
    h,g,r,b,m,m0,c,mg=x
    return moments(h[:,u],g,r[:,u],m[u],m0,mg,b,c,phase)


def secular(h,U,diag,alpha,kappa,target):
    # The generalized matrix has exactly one positive eigenvalue per
    # protected receiver. In the interference eigenbasis this is a scalar
    # monotone equation, with no subtraction of two large power sums.
    a=h@U.conj()
    mag=alpha*abs(a)**2
    z=np.maximum((mag.sum(axis=1)-kappa)/diag.max(),np.max((mag-kappa)/diag,axis=1))
    need(min(z)>0,'positive eigenvalue lower bound')
    for _ in range(60):
        den=kappa+z[:,None]*diag
        r=mag/den
        residual=r.sum(axis=1)-1.
        if max(abs(residual))<=2.e-15:break
        z+=residual/(r*diag/den).sum(axis=1)
    else:raise ValueError('secular equation')
    B=a/den
    scale=np.sqrt(target/(z*(abs(B)**2*diag).sum(axis=1)))
    spectral=B*scale[:,None]
    return z,U@spectral.T,spectral


def recover(H,b,m,k,gamma,power,R,scaled=False):
    n=H.shape[0]
    h=H[:,:k].T
    Q=(1.+b/gamma)*h[:,:,None]*h[:,None,:].conj()-(1.+1./gamma)*np.eye(n)
    target=2.*b*power+(1.+b)/m[:k]
    ev,U=np.linalg.eigh(R)
    top=ev[-1]
    need(ev[0]>0 and top>0,'positive moment')
    t=0.
    for iteration in range(1,81):
        # For these prices, each protected beam has an independent generalized
        # Rayleigh-quotient problem. Reconstruct its vector, not just the ratio.
        if scaled:
            z,W,spectral=secular(h,U,top+t*ev,1.+b/gamma,1.+1./gamma,target)
            remain=power-np.vdot(spectral,spectral).real
            interference=float(np.sum(abs(spectral)**2*ev))
        else:
            white=(U/np.sqrt(top+t*ev))@U.conj().T
            D=white@Q@white
            val,vec=np.linalg.eigh((D+adj(D))*.5)
            z=val[:,-1]
            need(z.min()>0,'positive generalized eigenvalue')
            W=(white@vec[:,:,-1].T)*np.sqrt(target/z)
            remain=power-np.vdot(W,W).real
            interference=np.real(np.vdot(W,R@W))
        need(remain>0,'total power')
        signal=top*remain
        residual=top*power-t-np.sum(target/z)
        need(abs(signal-t*(1.+interference)-residual)<1.e-8,'ratio certificate')
        t=signal/(1.+interference)
        # The reflected field can make both terms in the subtraction very
        # large. For that additional study also require a small residual
        # relative to the common scale of the two sides of the equation.
        tol=max(1.e-10,128*np.finfo(float).eps*top*power) if scaled else 1.e-10
        if abs(residual)<tol:break
    else:raise ValueError('fractional iteration did not finish')
    V=np.column_stack([W,np.sqrt(remain)*U[:,-1]])
    v=W.T
    gap=(np.einsum('ki,kij,kj->k',v.conj(),Q,v).real-target)
    need(np.max(abs(gap))<1.e-8 and abs(np.vdot(V,V).real-power)<1.e-9,'power and diagonal constraint')
    return dict(sinr=float(t),rate=math.log2(1.+t),zero=math.log2(1+signal/interference),
                inner=iteration,root=abs(float(residual)),constraint=float(np.max(abs(gap)))),V


def result(x,num,index,phase,gamma=.5,power=25.,scaled=False):
    h,g,r,b,m,m0,c,mg=x
    k=16-num
    need(k<=index<16,'hotspot index')
    R=covariance(x,index,phase)
    q,V=recover(h,b,m,k,gamma,power,R,scaled)
    if scaled:q.update(relative_root=q['root']/(power*float(np.linalg.eigvalsh(R)[-1])))
    if scaled:
        direct=np.real(np.diag(V.conj().T@R@V))
        d=direct[:-1].sum()
        need(max(abs(q['rate']-np.log2(1+direct[-1]/(1+d))),
                 abs(q['zero']-np.log2(1+direct[-1]/d)))<1.e-8,'physical ray powers')
    q.update(served=index-k+1)
    z=np.abs(h[:,:k].conj().T@V)**2
    t=(b*z+np.sum(abs(V)**2,axis=0))*m[:k,None]/(1.+b)
    sig=np.diag(t).copy()
    t[np.arange(k),np.arange(k)]=0.
    q.update(min_protected=float(np.min(sig/(1.+t.sum(axis=1)))))
    return q,V


def direct(layout,db,num):
    x=physical(layout,db)
    all_results=[result(x,num,i,np.ones(25))[0]for i in range(16-num,16)]
    winner=max(all_results,key=lambda q:q['rate'])
    return dict(U=num,db=db,all=all_results,winner=winner['served'])
