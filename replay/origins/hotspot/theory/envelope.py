"""Bounds for the one-hotspot statistical problem with arbitrary RIS phases."""
import numpy as np
from pathlib import Path
from scipy.linalg import eigh
import sys,json
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent),str(HERE.parent/'pitch')]
from spacing import geometry
from shared_model import need,P,HIGH,model,fields,adj,config,protect
from uplink import Active

EPS=2.e-9
N=16
I=np.eye(16)
COMMON=.3872622829610595
CASES=(0,10,20,500,950)


def herm(x):
    return (x+adj(x))*.5


def setup(case,ris):
    need(case in CASES and type(ris)is bool,'scenario')
    cfg=geometry(case)if case>=500 else config(case,1)
    tau=HIGH if case>=500 else COMMON
    z=model(cfg,ris)
    H=z['matrix_mean']
    b=z['ground_mean'][0]
    scale=z['ground_variance'][0]
    diag=z['direct_variance'][0]+(abs(b)**2+scale)@z['matrix_variance']
    D=herm(np.diag(diag)+adj(H)@(scale[:,None]*H))
    A=np.vstack((z['direct_mean'],b[:,None]*H))
    C=fields(z,np.ones(len(b)))[:-1]
    if not ris:A=A[:1]
    need(A.shape==((26,16)if ris else(1,16))and C.shape==(15,16,16),'single hotspot')
    return z,tau,C,D,A


def prices(C,D,tau):
    # Universal prices may take account of the invariant diffuse power.
    power=P+2.e-7
    t=tau-2.e-8
    admit=protect(C,t,power)
    need(admit['feasible'],'protected-only solution')
    p=np.asarray(admit['powers'])
    L=0.
    for iteration in range(41):
        S=herm(I+(p[:,None,None]*C).sum(0)+L*D)
        Y=np.linalg.inv(np.linalg.cholesky(S))
        A=Y@C@adj(Y)
        val,U=np.linalg.eigh(herm(A))
        r=np.max(abs(p*val[:,-1]-t/(1+t)))
        if L>0 and r<1.e-13:break
        V=adj(Y)@U[:,:,-1].T
        V/=np.linalg.norm(V,axis=0)
        G=np.einsum('ij,aij->ja',V.conj(),C@V).real
        b=np.sum(V.conj()*(D@V),axis=0).real
        J=(1.+t)*np.diag(np.diag(G))-t*G
        a,g=np.linalg.solve(J,t*np.column_stack((np.ones(len(p)),b))).T
        L=(power-sum(a))/(1.+sum(g))
        p=a+g*L
        need(L>0 and min(p)>0,'prices')
    else:raise ValueError('no price proposal')
    p*=(1.-EPS)
    return p,iteration


def dual(C,D,tau,p):
    L=P+2.e-7-p.sum()
    t=tau-2.e-8
    S=herm(I+(p[:,None,None]*C).sum(0))
    M=S+L*D-(1.+1./t)*p[:,None,None]*C
    low=np.linalg.eigvalsh(herm(M)).min()
    need(min(p)>0 and L>0 and low>1.e-10,'strict protected price slack')
    return S,L,float(low)


def diag_majorant(A,S,L,D):
    # Rank-one feasible updates give a diagonal proposal. Only the separate
    # Schur inequalities are used to return an upper endpoint.
    n=len(A)
    def step(t,x):
        R=herm(t*S-L*D)
        B=herm(L*A@np.linalg.solve(R,adj(A)))
        for _ in range(80):
            y=B@x
            z=np.exp(1j*np.angle(y))
            err=max(abs(z-x))
            x=z
            if err<1.e-12:break
        d=(x.conj()*(B@x)).real
        mineig=np.linalg.eigvalsh(np.diag(d)-B).min()
        d+=max(0.,-mineig)+1.e-10
        return d,x/x[0]
    lo=float(L*eigh(D,S,eigvals_only=True)[-1])
    W=herm(A@np.linalg.solve(S,adj(A)))
    x=np.exp(1j*np.angle(np.linalg.eigh(W)[1][:,-1]))
    hi=lo+2.*L*n*max(np.linalg.eigvalsh(W))+1.
    d,x=step(hi,x)
    need(sum(d)<1.,'outer bound')
    keep=(hi,d,x)
    for _ in range(48):
        t=(lo+hi)/2.
        d,x=step(t,x)
        if sum(d)<1.-5.e-10:
            hi=t;keep=(t,d,x)
        else:lo=t
    return keep


def pack(z):
    return dict(real=z.real.tolist(),imag=z.imag.tolist())


def array(z):
    return np.array(z['real'])+1j*np.array(z['imag'])


def solve(case,ris):
    z,tau,C,D,A=setup(case,ris)
    p,steps=prices(C,D,tau)
    S,L,g=dual(C,D,tau,p)
    cap,d,x=diag_majorant(A,S,L,D)
    phase=x[1:].conj()if ris else np.ones(25,complex)
    f=fields(z,phase)
    need(np.max(abs(f[-1]-D-adj(A)@np.outer(x,x.conj())@A))<1.e-9,'phase convention')
    t=tau+2.e-9
    power=P-1.e-7
    base=protect(C,t,power)
    a=Active(f,15,t,power,base).solve(np.ones(1))
    return dict(case=case,ris=ris,prices=p.tolist(),steps=steps,multipliers=d.tolist(),
                cap=cap,phase=pack(phase),lower_W=pack(a['W']))


def review(item):
    case,ris=item['case'],item['ris']
    z,tau,C,D,A=setup(case,ris)
    y=np.array(item['prices']);delta=np.array(item['multipliers'])
    S,L,g=dual(C,D,tau,y)
    cap=item['cap']
    R=herm(cap*S-L*D)
    M=np.diag(delta)-L*A@np.linalg.solve(R,adj(A))
    a,b=np.linalg.eigvalsh(R).min(),np.linalg.eigvalsh(herm(M)).min()
    need(a>1.e-10 and b>1.e-11 and min(delta)>0 and sum(delta)<1.-1.e-10,'phase bound')
    W=array(item['lower_W'])
    phi=array(item['phase'])
    need(W.shape==(16,16)and phi.shape==(25,)and max(abs(abs(phi)-1.))<1.e-12,'controls')
    f=fields(z,phi)
    T=np.array([np.real(np.diag(adj(W)@t@W))for t in f])
    desired=T.diagonal().copy()
    np.fill_diagonal(T,0.)
    ratios=desired/(1.+T.sum(axis=1))
    power=(abs(W)**2).sum()
    floor=min(ratios[:-1])-tau
    need(power<P and floor>0. and 0.<ratios[-1]<cap,'feasible downlink')
    low,high=np.log2(1.+ratios[-1]),np.log2(1.+cap)
    return dict(case=case,ris=int(ris),target=tau,lower=low,upper=high,gap=high-low,
         power_margin=P-power,protection_margin=floor,price_margin=g,
         schur_margin=a,phase_margin=b,trace_margin=1.-sum(delta),hotspot_budget=L)
