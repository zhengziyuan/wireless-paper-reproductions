"""Propose prices for scaled coherent fields, retaining only certified steps."""
from envelope import (solve,review,prices,array,adj,fields,diag_majorant,setup,CASES,
                      need,P,herm)
from cuts import data,test_map,certify_step
import numpy as np


def candidate(case,goal,iterations=32,kind='field',tolerance=1.e-6):
    z,tau,C,D,A=setup(case,True)
    cold=solve(case,True)
    row=review(cold)
    p=np.array(cold['prices'])
    x=array(cold['phase'])
    hot=fields(z,x)[-1]
    w,_=prices(C,hot,tau)
    rate=row['lower']+goal
    k=2.**rate-1.
    a=0.
    prev=None
    steps=[]
    best=1.e8
    def choose(a):
        if a==0.:return p
        if a==1.:return w
        if kind=='field':
            proposal,_=prices(C,D+a*(hot-D),tau)
            return proposal
        if kind=='affine':return (1.-a)*p+a*w
        raise ValueError(kind)
    def trial(a):
        y=choose(a)
        S,L,U=data(y,C,D,tau)
        if a==0.:
            need(np.linalg.eigvalsh(U).min()>1.e-10,'initial step')
            flag=[]
        else:
            flag=certify_step(U,A,L,prev)
            if flag is None:return None
        return dict(alpha=a,prices=y.tolist(),tests=flag)
    r=trial(a)
    for _ in range(iterations):
        steps.append(r)
        S,L,U=data(np.array(r['prices']),C,D,tau)
        prev=test_map(A,S,L,D,k)
        if a>=1.-tolerance:break
        check=trial(1.)
        if check is not None:
            a=1.;r=check;continue
        low=a;hi=1.;chosen=None
        for _ in range(16):
            mid=(low+hi)/2.
            check=trial(mid)
            if check is not None:
                low=mid;chosen=check
            else:
                hi=mid
        if chosen is None or low<a+tolerance:break
        a=low;r=chosen
    cap,d,_=diag_majorant(A,S,L,D)
    return dict(case=case,ris=True,path=kind,lower=row['lower'],trials=steps,goal=goal,
                threshold=k,cap=cap,upper=float(np.log2(1.+max(cap,k))),diag=d.tolist())
