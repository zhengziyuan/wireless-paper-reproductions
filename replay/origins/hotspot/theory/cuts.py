"""Tighten the envelope by excluding phases that cannot reach a trial rate."""
import numpy as np
from scipy.optimize import minimize_scalar,brentq
from envelope import (adj,herm,I,setup,prices,diag_majorant,array,solve,review,
                      need,CASES,P,fields,HERE)

CUSHION=1.e-8


def data(p,C,D,tau):
    S=I+(p[:,None,None]*C).sum(0)
    L=P+2.e-7-p.sum()
    need(min(p)>0. and L>0.,'positive budget')
    T=S+L*D-(1.+1./(tau-2.e-8))*p[:,None,None]*C
    return herm(S),L,herm(T)


def test_map(A,S,L,D,k):
    R=herm(k*S-L*D)
    need(np.linalg.eigvalsh(R).min()>1.e-10,'positive remaining matrix')
    return herm(L*A@np.linalg.solve(R,adj(A)))


def multiplier(H):
    # A single scalar shift on the reflected subspace. The largest possible
    # entry on the direct coordinate is given by its Schur complement.
    eig,V=np.linalg.eigh(herm(H[1:,1:]))
    d=np.maximum(0.,eig-eig[0])
    b=abs(adj(V)@H[1:,0])**2
    m=len(b)
    def derivative(t):
        return float(np.sum(b/(d+t)**2)-m)
    floor=1.e-11*(1+max(abs(eig)))
    if derivative(floor)<=0:t=floor
    else:t=brentq(derivative,floor,1.+np.sqrt(sum(b)/m),xtol=1.e-13)
    shift=t-eig[0]
    y=H[0,0].real-np.sum(b/(d+t))
    return y-m*shift,shift


def certify_step(T,A,L,U):
    tests=[]
    for B in T:
        eig=np.linalg.eigvalsh(B)
        if eig[0]>2.e-10:
            tests.append([0.,0.])
            continue
        if eig[0]>-2.e-9 or eig[1]<1.e-6:return None
        F=herm(-L*A@np.linalg.solve(B,adj(A)))
        def obj(mu):return -mu-multiplier(F-mu*U)[0]
        a=max(1.,np.linalg.norm(F,'fro')/np.linalg.norm(U,'fro'))
        fit=minimize_scalar(obj,bounds=(0.,max(5.,4*a)),method='bounded',options={'xatol':1.e-7})
        mu=fit.x
        val,shift=multiplier(F-mu*U)
        if mu+val<1.+2.e-7:return None
        shift+=CUSHION/25
        E=F-mu*U+shift*np.eye(len(F))
        E[0,0]-=1.-mu+len(F)*shift
        need(np.linalg.eigvalsh(herm(E))[0]>1.e-12,'conditional inclusion')
        tests.append([mu,shift])
    return tests


def path(case,ris,levels):
    z,tau,C,D,A=setup(case,ris)
    cold=solve(case,ris)
    x=array(cold['phase'])
    # A concrete design proposes prices. A proof succeeds only for the
    # largest prefix whose matrices are subsequently verified.
    p=np.array(cold['prices'])
    target=fields(z,x)[-1]
    final,_=prices(C,target,tau)
    initial=review(cold)
    k=(2**initial['lower']-1.)*(1.+2.e-6)
    checks=[]
    prev=None
    for theta in (levels if ris else [1.]):
        y=(1.-theta)*p+theta*final
        S,L,T=data(y,C,D,tau)
        if not ris:
            test=[]
            need(np.linalg.eigvalsh(T+L*adj(A)@A).min()>1.e-10,'direct price')
        elif not checks:
            test=[]
            need(np.linalg.eigvalsh(T).min()>1.e-10,'first price')
        else:
            test=certify_step(T,A,L,prev)
            if test is None:break
        prev=test_map(A,S,L,D,k)
        value,d,_=diag_majorant(A,S,L,D)
        q=max(k,value)
        if q>value:
            v=test_map(A,S,L,D,q)
            need(np.linalg.eigvalsh(np.diag(d)-v)[0]>1.e-12,'stopping bound')
        checks.append(dict(alpha=theta,prices=y.tolist(),tests=test,cap=float(q),
                      multipliers=d.tolist(),upper=float(np.log2(1.+q))))
    return dict(trial=k,lower=initial['lower'],case=case,ris=ris,cuts=checks)
