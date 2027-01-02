"""A convex-dual solver for the archival quadratic-transform beam step.

This file deliberately implements the diagonal constraint used for the
historical score. The corrected receiver design is in uplink.py. Outputs
of this module cannot certify protection against all interfering beams.
"""
import numpy as np
from single_beam import secular,adj
from read_moments import need

P=25.
GAMMA=.5


def norm2(x):
    return float(np.vdot(x,x).real)


def gain(H,W):
    return np.sum(W.conj()*(H@W),axis=1).real


def initialization(x,u,share=.5):
    """An explicit feasible member of the zero-objective starting problem."""
    h,_,_,b,mu,*_=x
    k=16-u
    gamma=np.r_[np.full(k,GAMMA),np.full(u,.001)]
    scale=(1.+b/gamma)*16.-1.-1./gamma
    slope=2.*b/scale
    base=(1.+b)/mu/scale
    minimum=base.sum()/(1.-slope.sum())
    need(0.<minimum<P and 0.<=share<=1.,'initial power')
    total=minimum+share*(P-minimum)
    power=base+total*slope
    power+=(total-power.sum())/16.
    W=h*np.sqrt(power/16.)
    check(x,u,W,gamma)
    return W


def check(x,u,W,gamma=GAMMA):
    h,_,_,b,mu,*_=x
    use=16 if np.ndim(gamma)else 16-u
    d=(h[:,:use].conj()*W[:,:use]).sum(axis=0)
    left=(1.+b/gamma)*d.real**2
    score=np.sum(abs(W[:,:use])**2,axis=0)
    right=2.*b*norm2(W)+(1.+1./gamma)*score+(1.+b)/mu[:use]
    error=max(0.,norm2(W)-P,np.max(right-left),np.max(abs(d.imag)),np.max(-d.real))
    need(error<1.e-6,'diagonal primal')
    return float(error)


class Surrogate:
    """Total beam power is priced once. Each receiver adds a log weight."""
    def __init__(self,x,R,W):
        self.x=x
        h,_,_,b,m,*_=x
        self.u=u=len(R);self.k=k=16-u
        self.b=b;self.h=h[:,:k].T
        self.c=(1.+b)/m[:k]
        self.rows=np.arange(u)
        self.R=R
        powr=gain(R,W)
        s=powr[self.rows,self.rows+k].copy()
        powr[self.rows,self.rows+k]=0.
        d=1.+powr.sum(axis=1)
        self.a=np.einsum('uij,ju->ui',R,W[:,k:])/d[:,None]
        self.z=s/(d*d)
        self.old=float(np.log1p(s/d).sum())
        self.t0=d/(s+d)

    def evaluate(self,weight,price,total=P,hessian=True):
        """Return the convex bound, its scaled derivatives and beam recovery."""
        t=weight;nu=price;u=self.u;k=self.k
        alpha=self.z*t
        # B is the weighted interference cost including the power price.
        sym=alpha[:,None,None]*self.R
        B=nu*np.eye(16)+np.sum(sym,axis=0)
        B=.5*(B+adj(B))
        # Omit the desired term before summation. Taking a difference
        # of matrices can lose many digits for one dominant stream.
        D=nu*np.eye(16)[None,:,:]+np.einsum('ij,jab->iab',1.-np.eye(u),sym)
        D=.5*(D+adj(D))
        e,U=np.linalg.eigh(B)
        need(e.min()>0. and t.min()>0.,'positive prices')
        rhs=self.c+2.*self.b*total
        eigen,V,_=secular(self.h,U,e,1.+self.b/GAMMA,1.+1./GAMMA,rhs)
        mu=1./eigen
        coeff=t[:,None]*self.a
        if hessian:
            inv=np.linalg.inv(D)
            hot=(inv@coeff[:,:,None])[:,:,0]
        else:
            hot=np.linalg.solve(D,coeff[:,:,None])[:,:,0]
        W=np.column_stack((V,hot.T))
        desired=(self.a.conj()*hot).sum(axis=1).real
        field=self.R@W
        values=np.sum(W.conj()*field,axis=1).real
        values[self.rows,k+self.rows]=0.
        argument=1.+2.*desired-self.z*(1.+values.sum(axis=1))
        power=norm2(W)
        grad=np.r_[argument-1./t,total-power]
        val=t@(1.-self.z+desired)-np.log(t).sum()-u+nu*total-mu@rhs
        scale=max(nu,1.e-4)
        scales=np.r_[t,scale]
        result=dict(objective=float(val),gradient=grad*scales,W=W,nu=nu,t=t,
             multiplier=float(nu-2*self.b*mu.sum()),mu=mu,argument=argument,total=total,power=power)
        if not hessian:return result
        # Each column of Y is the change of a beam's forcing term
        # for a unit change of a *relative* dual coordinate.
        Y=np.empty((16,16,u+1),complex)
        Y[:,:,:u]=-(alpha[:,None,None]*field).transpose(2,1,0)
        Y[k+self.rows,:,self.rows]=coeff
        Y[:,:,u]=-scale*W.T
        # Remove the component normal to each tight diagonal constraint.
        # At the positive generalized eigenvector B v = mu Q v.
        d=(V.T.conj()[:,None,:]@Y[:k]).real
        Y[:k]-=((B@V).T/(mu*rhs)[:,None])[:,:,None]*d
        # Whiten the projected variation in the shared eigenspace of B.
        whitener=np.sqrt(e+((1.+1./GAMMA)*mu)[:,None])
        z=(U.conj().T@Y[:k])/whitener[:,:,None]
        Q=z.reshape(-1,u+1)
        Z=Y[k:].reshape(-1,u+1)
        T=(inv@Y[k:]).reshape(-1,u+1)
        J=2.*(Q.conj().T@Q+Z.conj().T@T).real
        J[:u,:u]+=np.eye(u)
        result['H']=.5*(J+J.T)
        return result


    def newton(self,total=P,hint=None):
        if hint is None:
            t=self.t0
            nu=np.sqrt(np.sum(abs(t[:,None]*self.a)**2)/total)
            price=np.r_[t,max(nu,1.e-4)]
        else:price=np.r_[hint['t'],hint['nu']]
        # The fixed-total relaxation can leave power unused. A price
        # exactly at zero is then admissible, provided all hot blocks
        # remain positive definite without it.
        boundary=self.u>1 and np.partition(self.z,-2)[-2]>1.e-14
        if not boundary and price[-1]==0.:price[-1]=1.e-4
        def violation(x):
            error=x['power']-total
            if x['nu']==0.:error=max(0.,error)
            return max(abs(x['gradient'][:-1]).max(),abs(error))
        calls=0
        for step in range(1,61):
            z=self.evaluate(price[:-1],price[-1],total)
            calls+=1
            d=z['gradient']
            error=violation(z)
            if error<=2.e-10:break
            move=np.linalg.solve(z['H'],-d)
            best_error=np.inf
            # Minimize the local Newton model with one lower bound.
            scale=price.copy()
            scale[-1]=max(price[-1],1.e-4)
            hits=scale[-1]*move[-1]<=-price[-1]
            if boundary and hits:
                move[-1]=-price[-1]/scale[-1]
                move[:-1]=np.linalg.solve(z['H'][:-1,:-1],-d[:-1]-z['H'][:-1,-1]*move[-1])
            rate=min(1.,.85/max(1.e-30,-move[:-1].min()))
            if not boundary and hits:rate=min(rate,.85*price[-1]/(-scale[-1]*move[-1]))
            slope=d@move
            need(slope<=0,'dual descent')
            for backtrack in range(32):
                trial=price+scale*rate*move
                if hits and boundary and rate==1.:trial[-1]=0.
                alt=self.evaluate(trial[:-1],trial[-1],total,False)
                calls+=1
                r=violation(alt)
                best_error=min(best_error,r)
                less=alt['objective']<=z['objective']+1.e-3*rate*slope
                near=alt['objective']-z['objective']<1.e-10 and r<.7*error
                if less or near or (r<.6*error and alt['objective']<z['objective']+1.e-9):
                    price=trial
                    break
                rate*=.5
            else:
                need(error<2.e-8,f'dual line search {step} {error} {best_error} {d} {move} {price}')
                break
        need(error<2.e-8,f'dual Newton steps {error} {d} {price}')
        z.update(steps=step,calls=calls,residual=error)
        return z

    def step(self,hint=None):
        """Account for the power dependence of every cone's right hand side."""
        z=self.newton(hint=hint)
        calls=z['calls'];steps=z['steps'];trials=1
        if z['multiplier']< -1.e-11:
            # The fixed-total value is concave. Its slope equals the
            # multiplier on the original sum-power inequality. A negative
            # slope at P calls for a lower used power.
            lo=0.;hi=P
            for _ in range(47):
                mid=.5*(lo+hi)
                rhs=self.c+2.*self.b*mid
                minimum=np.sum(rhs)/((1.+self.b/GAMMA)*16.-1.-1./GAMMA)
                if mid<=minimum+1.e-6:
                    lo=mid
                    continue
                z=self.newton(mid,z)
                calls+=z['calls'];steps+=z['steps'];trials+=1
                if abs(z['multiplier'])*(P-mid)<1.e-10:break
                if z['multiplier']<0.:hi=mid
                else:lo=mid
        W=z['W']
        residual=check(self.x,self.u,W)
        need(z['argument'].min()>0,'log domain')
        actual=float(np.log(z['argument']).sum())
        delta=max(0.,-z['multiplier'])
        upper=z['objective']+z['multiplier']*(P-z['total'])+delta*P
        gap=upper-actual
        need(actual>=self.old-1.e-6 and abs(gap)<1.e-6,'QT primal and dual scores')
        return W,dict(calls=calls,steps=steps,totals=trials,residual=float(z['residual']),
                 primal=residual,multiplier=z['multiplier'],gap=gap,
                 before=self.old/np.log(2),after=actual/np.log(2)),z


def finite_step(problem,t,h=1.e-5):
    base=problem.evaluate(t[:-1],t[-1])
    H=base['H']
    errors=[]
    for i in range(len(t)):
        d=np.eye(len(t))[i]
        a,b=(problem.evaluate(r[:-1],r[-1])for r in (t*(1.+h*d),t*(1.-h*d)))
        derivative=(a['objective']-b['objective'])/(2.*h)
        hessian=(a['gradient']/(1.+h*d)-b['gradient']/(1.-h*d))/(2.*h)
        errors.append([abs(derivative-base['gradient'][i])/max(1.,abs(derivative)),
                       np.linalg.norm(hessian-H[:,i])/max(1.,np.linalg.norm(hessian))])
    return np.max(errors,axis=0)

