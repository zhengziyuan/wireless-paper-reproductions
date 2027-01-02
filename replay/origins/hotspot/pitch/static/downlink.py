"""Worst-case protection with no reconfiguration after a pitch error.

For a finite list of (receiver, pitch) constraints, the beam-covariance
relaxation has 15 dual Hermitian slacks and one price per constraint.
Search this dual with a log barrier. Extract a physical beam per stream
and certify these beams on the continuous interval separately.
"""
import numpy as np
from mixture import F,adj,need,responses,NOISE,HIGH

USERS=15
FEEDS=16


def hermitian(x):
    return .5*(x+adj(x))


class Design:
    def __init__(self,field,settings):
        self.questions=np.asarray(settings)
        self.user=self.questions[:,0].astype(int)
        self.pitch=self.questions[:,1]
        n=len(self.user)
        need(len(set(settings))==n and set(self.user)==set(range(USERS)) and
             np.array_equal(self.user,self.questions[:,0]),'receiver identifiers')
        bank={x:field(x) for x in set(self.pitch)}
        self.C=hermitian(np.stack([bank[x][i]for i,x in settings]))
        self.D=1.-np.eye(USERS)[:,self.user]/F
        self.terms=((self.D[...,None]*self.C.reshape(n,-1)[None])).reshape(USERS,n,-1)

    def slack(self,b):
        result=np.einsum('kij,i->kj',self.terms,b).reshape(USERS,FEEDS,FEEDS)
        return np.eye(FEEDS)+hermitian(result)

    def state(self,b):
        L=np.linalg.cholesky(self.slack(b))
        return (L,np.log(b).sum()+2.*np.log(L.diagonal(axis1=1,axis2=2).real).sum())

    def derivatives(self,L,b,mu):
        """Gradient and negative Hessian in relative price increments."""
        n=len(b)
        inv=np.linalg.inv(L)
        H=np.eye(n)
        g=np.ones(n)
        for k,T in enumerate(inv):
            S=(self.D[k]*b)[:,None,None]*(T@self.C@adj(T))
            g+=S.trace(axis1=1,axis2=2).real
            A=S.view(float).reshape(n,-1)
            H+=A@A.T
        return b+mu*g,mu*H

    def solve(self,mus=(.5,.09,.015,.002,.0003,.00004,5.e-6,5.e-7,5.e-8,5.e-9)):
        n=len(self.user)
        b=np.full(n,1./n)
        for _ in range(48):
            try:
                L,barrier=self.state(b)
                break
            except np.linalg.LinAlgError:
                b*=.5
        else:
            raise ArithmeticError('no strict starting point')
        history=[]
        for mu in mus:
            reason='limit'
            for iteration in range(44):
                if b.sum()>1.e4:
                    reason='large dual bound'
                    slope=0.
                    break
                g,H=self.derivatives(L,b,mu)
                s=np.sqrt(H.diagonal())
                p=np.linalg.solve(H/s[:,None]/s[None,:],g/s)/s
                slope=float(g@p)
                if slope<max(5.e-16,mu*1.e-10):
                    reason='small'
                    break
                step=min(1.,.99/max(1.e-10,float(-p.min())))
                delta=p*b
                for _ in range(36):
                    c=b+step*delta
                    try:
                        T,value=self.state(c)
                    except np.linalg.LinAlgError:
                        pass
                    else:
                        gain=(c-b).sum()+mu*(value-barrier)
                        if gain>step*.01*slope:
                            b,L,barrier=c,T,value
                            break
                    step*=.5
                else:
                    reason='roundoff'
                    break
            history.append([mu,iteration+1,float(b.sum()),slope,reason])
            if reason=='large dual bound':
                break
        z=self.slack(b)
        e,U=np.linalg.eigh(z)
        need(min(b)>0. and np.isfinite(e).all(),'finite candidate')
        # A minimum Cholesky pivot close to roundoff can have an
        # ambiguous independently computed eigenvalue. Shrinking all
        # prices preserves eigenvectors and adds an identity margin.
        margin=1.e-9*max(1.,e.max()/500.)
        shift=max(0.,float(margin-e.min()))*2.
        need(shift<1.e-4,'dual rounding allowance')
        history.append([float(e.min()),0,float(b.sum()),shift,'shrink'])
        b=b/(1.+shift)
        e,U=np.linalg.eigh(self.slack(b))
        V=U[:,:,0].T
        need(e.min()>0. and min(b)>0.,'positive dual slacks')
        return b,V,e,history

    def gaps(self,V):
        G=responses(self.C,V)
        return -G*self.D.T

    def fixed(self,V):
        """Small power LP by the same standard-interference iteration.

        For fixed directions each user needs the maximum of finitely
        many affine functions of all other powers. Updating the active
        equations together is much faster than power iteration near
        an interference threshold. Check every constraint afterwards.
        """
        gains=self.gaps(V)
        c=gains[np.arange(len(gains)),self.user]
        need(min(c)>0.,'useful gain')
        eq=gains/c[:,None]
        rhs=1./c
        q=np.zeros(USERS)
        for _ in range(64):
            needed=rhs-eq@q+q[self.user]
            active=[int(np.argmax(np.where(self.user==j,needed,-np.inf))) for j in range(USERS)]
            try:
                y=np.linalg.solve(eq[active],rhs[active])
            except np.linalg.LinAlgError:
                return None
            if min(y)<=0. or not np.isfinite(y).all():
                return None
            margin=float((gains@y).min())
            if margin>1.-1.e-9:
                return y/margin
            q=y
        return None
