"""Revised moment-based downlink using virtual uplink powers.

Channel order is protected users, then hotspot users, as in the recovered arrays.
No solver input depends on a published rate or an archived solution.
"""
import math
import numpy as np
from read_moments import need,los


def adj(x):
    return np.swapaxes(x.conj(),-1,-2)


def outer(h):
    return h.T[:,:,None]*h.T[:,None,:].conj()


def squared(z):
    return z.real*z.real+z.imag*z.imag


def model(scene,db,ground=100.,cascade=.04):
    # In the recorded statistical experiments the link coefficients are powers.
    H,G,R=los(scene)
    u=scene['U'];k=16-u
    b=10.**(db/10);c=ground
    m=np.asarray(scene['mu_S_u']).ravel()
    m0=float(np.asarray(scene['mu_S_0']).item())
    need(H.shape==(16,16)and 1<=u<=6 and G.shape==(16,25),'scenario')
    direct=H*np.sqrt(m*b/(1.+b))
    A=G*np.sqrt(m0*b/(1.+b))
    B=R[:,k:]*np.sqrt(cascade*c/(1.+c))
    white=m/(1.+b)
    white[k:]+=m0*cascade*25/(1.+b)
    ground_cov=A@adj(A)*cascade/(1+c)
    base=outer(direct[:,:k])+white[:k,None,None]*np.eye(16)
    return dict(direct=direct,A=A,B=B,white=white,extra=ground_cov,protected=base,H=H,
                users=u,k=k,sat=b,mg=cascade,m0=m0,ground=c,m=m)


def covariances(x,phase):
    k=x['k'];u=x['users']
    need(phase.shape==(25,) and max(abs(abs(phase)-1.))<1.e-10,'unit phase')
    D=x['direct'][:,k:]+x['A']@(x['B']*phase.conj()[:,None])
    top=outer(D)+x['white'][k:,None,None]*np.eye(16)+x['extra']
    return np.concatenate([x['protected'],top]),D


def slopes(C,p):
    # The optimal directions use the total covariance. Moving the desired
    # contribution to the numerator is a monotone change of the quotient.
    S=np.eye(16)+np.einsum('i,ijk->jk',p,C)
    Y=np.linalg.inv(np.linalg.cholesky(S))
    W=Y@C@adj(Y)
    ev,U=np.linalg.eigh((W+adj(W))*.5)
    V=adj(Y)@U[:,:,-1].T
    V=V/np.linalg.norm(V,axis=0)
    G=np.einsum('ij,aij->ja',V.conj(),C@V).real
    need(np.all(G>0)and np.isfinite(G).all(),'received covariance')
    return V,G,ev[:,-1],ev[:,-1]-ev[:,-2]


def targets(G,p):
    interference=G.copy()
    np.fill_diagonal(interference,0.)
    return np.diag(G)*p/(1.+interference@p)


def inverse_power(G,p):
    # The rescaled transposed power system also handles a zero hotspot power.
    interference=G.copy()
    np.fill_diagonal(interference,0.)
    y=np.linalg.solve(np.diag(1.+interference@p)-p[:,None]*interference.T,p)
    need(y.min()>=-1.e-9 and abs(y.sum()-p.sum())<1.e-7,'downlink power identity')
    return np.maximum(y,0.)


def certificate(C,p,tau,power):
    y=(1.-1.e-7)*p
    S=np.eye(16)+np.einsum('k,kij->ij',y,C)
    slack=S-((1.+1./tau)*y)[:,None,None]*C
    minimum=float(np.linalg.eigvalsh((slack+adj(slack))*.5).min())
    need(minimum>1.e-10 and min(y)>=0 and y.sum()>power+1.e-6,'protected exclusion margin')
    return dict(feasible=False,lower=float(y.sum()),psd=minimum,prices=y.tolist())


def protect(C,tau,power):
    # Obtain lower prices by monotone iteration until the receive directions
    # support a finite solution. A full power violation needs a dual certificate.
    n=len(C);p=np.zeros(n)
    for iteration in range(1,401):
        V,G,l,gap=slopes(C,p)
        if p.sum()>power+1.e-4:return certificate(C,p,tau,power)
        J=(1.+tau)*np.diag(np.diag(G))-tau*G
        trial=np.linalg.solve(J,np.full(n,tau))
        if min(trial)>0 and trial.sum()<1.e6*power:
            q=trial
            for j in range(40):
                V,D,l,gap=slopes(C,q)
                new=np.linalg.solve((1.+tau)*np.diag(np.diag(D))-tau*D,np.full(n,tau))
                need(new.min()>0 and new.sum()<=q.sum()+1.e-8,'monotone receive refinement')
                if np.max(abs(targets(D,q)-tau))<1.e-11:
                    if q.sum()>power:
                        return certificate(C,q,tau,power)
                    need(q.sum()<power-1.e-6,'unresolved power tie')
                    a=inverse_power(D,q)
                    sinr=targets(D.T,a)
                    need(max(abs(sinr-tau))<1.e-9,'power duality')
                    return dict(feasible=True,required=float(q.sum()),powers=q.tolist(),
                                downlink=a.tolist(),steps=[iteration,j+1])
                q=new
            raise ValueError('protected refinement did not finish')
        next_p=(tau/(1.+tau))/l
        need(np.min(next_p-p)>=-1.e-9,'price order')
        p=next_p
    raise ValueError('unresolved admission')


class Active:
    def __init__(self,C,k,tau,budget,base):
        self.C=C;self.k=k;self.tau=tau;self.budget=budget
        self.p0=np.r_[base['powers'],np.zeros(len(C)-k)]
        self.initial=slopes(C,self.p0)[:2]

    def solve(self,share,grad=True):
        tau=self.tau;k=self.k
        V,G=self.initial
        need(share.shape==(len(self.C)-k,) and share.min()>=0 and abs(share.sum()-1.)<1.e-9,'hotspot simplex')
        last=0.
        for iteration in range(1,41):
            J=(1.+tau)*np.diag(np.diag(G)[:k])-tau*G[:k,:k]
            f=np.column_stack((np.full(k,tau),tau*G[:k,k:]@share))
            a,b=np.linalg.solve(J,f).T
            L=(self.budget-a.sum())/(1.+b.sum())
            p=np.r_[a+b*L,L*share]
            need(min(p)>=0 and L>0 and L>=last-1.e-8,'receive refinement')
            last=L
            V,G,l,gap=slopes(self.C,p)
            ratios=targets(G,p)
            residual=float(np.max(abs(ratios[:k]-tau)))
            if residual<1.e-11:break
        else:raise ValueError('active direction iteration')
        powers=inverse_power(G,p)
        W=V*np.sqrt(powers)
        down=targets(G.T,powers)
        need(np.max(abs(down-ratios)/(1.+ratios))<1.e-9,'uplink-downlink equality')
        info=dict(W=W,prices=p,powers=powers,share=share,ratios=ratios,steps=iteration,
                  residual=residual,gap=float(np.min(gap)),rate=float(np.log2(1.+ratios[k:]).sum()))
        if grad:
            T=1.+G@p
            I=np.eye(len(self.C))
            C=I/T[:,None]-(1.-I)*(ratios/T)[:,None]
            cost=(C[k:]*G[k:]).sum(axis=0)
            D=((1.+tau)*I[:k]-tau)*G[:k]
            # Derivatives of the binding protected targets and total power.
            J=np.column_stack((D[:,:k],D[:,k:]@share))
            J=np.vstack((J,np.ones(k+1)))
            dual=np.linalg.solve(J.T,np.r_[cost[:k],cost[k:]@share])
            grad_share=L*(cost[k:]-D[:,k:].T@dual[:k]-dual[-1])/math.log(2.)
            info['gradient']=grad_share
            info['stationarity']=float(np.max(grad_share)-grad_share@share)
        return info
