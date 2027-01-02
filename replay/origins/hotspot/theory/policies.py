"""Adaptive protected prices for one statistical stream with a phase cap."""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar
from envelope import adj,I,P,herm,need,setup,solve,review,array,fields,prices,diag_majorant
from cuts import data,test_map,multiplier,certify_step

POWER=P+2.e-7


def worst(F,U):
    def profile(mu):
        v,h=multiplier(F-mu*U)
        return mu+v,h
    a=max(1.,np.linalg.norm(F,'fro')/np.linalg.norm(U,'fro'))
    fit=minimize_scalar(lambda mu:-profile(mu)[0],bounds=(0.,max(5.,4.*a)),
                        method='bounded',options=dict(xatol=1.e-8))
    mu=fit.x
    val,h=profile(mu)
    if val>1.+3.e-7:return val,None
    B=F-mu*U
    r=B[1:,1:]+h*I25
    v=-np.linalg.solve(r,B[1:,0])
    # A direction to price a possible violation. Final acceptance uses
    # the matrix inequalities instead of this minimizer.
    ell=np.linalg.norm(v)
    if ell>5.:v=v*(5./ell)
    return val,np.r_[1.,v]


I25=np.eye(25)


def adaptive(C,D,A,tau,U,ystar,x0,steps=19):
    """Each receiver can use a different direction for price updates."""
    m=len(C)
    a=1.+1./(tau-2.e-8)
    b0=D+I/POWER
    weights=C+I/POWER
    response=np.tile(adj(A)@x0,(m,1))
    y=ystar.copy()
    floor=2.e-9
    count=0
    for it in range(steps):
        S,L,T=data(y,C,D,tau)
        B=T/L
        eig=np.linalg.eigvalsh(T)
        changed=[]
        gains=[]
        for j in range(m):
            if eig[j,0]>2.e-10:continue
            if eig[j,0]>=-2.e-9 or eig[j,1]<1.e-6:
                v=np.zeros(len(A),complex)
                val=0.
            else:
                F=herm(-A@np.linalg.solve(B[j],adj(A)))
                val,v=worst(F,U)
                if v is None:continue
            response[j]=adj(A)@v
            changed.append(j)
            gains.append(val)
        if not changed:
            tests=certify_step(T,A,L,U)
            if tests is not None:return dict(prices=y.tolist(),tests=tests,updates=it,changes=count)
            floor*=5.
        count+=len(changed)
        W=(S/L+D)[None,:,:]+response[:,:,None]*response[:,None,:].conj()
        v=np.stack([eigh(herm(h),c,check_finite=False)[1][:,0]for h,c in zip(W,C,strict=True)])
        v/=np.linalg.norm(v,axis=1,keepdims=True)
        G=np.einsum('ij,kji->ik',v.conj(),weights@v.T).real
        n=np.einsum('ij,ij->i',v.conj(),v@b0.T).real
        n+=abs((v.conj()*response).sum(axis=1))**2
        p=np.diag(G)-1./POWER
        r=np.linalg.solve(a*np.diag(p)-G,n)
        if min(r)<=0.:return None
        new=POWER*r/(1.+sum(r))
        if np.max(abs(y-new))<1.e-8 or it>9:floor*=3.
        y=new*(1.-min(floor,1.e-4))
    return None


def search(case,gap,steps=16):
    z,tau,C,D,A=setup(case,True)
    sol=solve(case,True)
    main=review(sol)
    k=2.**(main['lower']+gap)-1.
    x=array(sol['phase'])
    p,_=prices(C,fields(z,x)[-1],tau)
    x0=np.r_[1.,x.conj()]
    y=np.array(sol['prices'])
    path=[dict(prices=y.tolist(),tests=[])]
    old=-1.
    for _ in range(steps):
        S,L,T=data(y,C,D,tau)
        U=test_map(A,S,L,D,k)
        if max(np.linalg.eigvalsh(U))*26.<1.:break
        add=adaptive(C,D,A,tau,U,p,x0)
        if not add:break
        S1,L1,T1=data(np.array(add['prices']),C,D,tau)
        if L1>=L-1.e-9:break
        y=np.array(add['prices'])
        path.append(add)
        if L1<=POWER-sum(p)+1.e-8:break
    S,L,T=data(y,C,D,tau)
    cap,d,_=diag_majorant(A,S,L,D)
    return dict(case=case,ris=True,path='adaptive',lower=main['lower'],trials=path,goal=gap,
                threshold=k,cap=cap,upper=float(np.log2(1.+max(cap,k))),diag=d.tolist())
