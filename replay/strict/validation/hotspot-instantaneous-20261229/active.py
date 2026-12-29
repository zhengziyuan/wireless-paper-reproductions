"""Solve the original log-QT/SOC step and check an independent upper bound.

Log multipliers parameterize a candidate. A zero of the equations alone
is insufficient. Check physical feasibility, the original minorant and
a dual bound over the complete transmit-matrix subproblem.
"""
import numpy as np

LN2=np.log(2.)
GAP=1e-7


def need(flag, message):
    if not flag:
        raise ArithmeticError(message)


def realdiag(x):
    return np.diagonal(x,axis1=-2,axis2=-1).real


class Active:
    """Noise-normalized channel. The protected desired beam phases are fixed."""
    def __init__(self,hu,nhu,a,target,power=100.):
        self.u,self.n=hu.shape
        self.k=len(nhu)
        self.j=self.u+self.k
        self.a=np.asarray(a)
        self.aa=abs(self.a)**2
        self.h=np.vstack([hu,nhu])
        self.power=power
        self.target=np.asarray(target)
        self.ratio=self.target/(1+self.target)
        need(len(a)==self.u and np.all(self.target>0),'dimensions')

    def matrices(self,x):
        u=self.u
        lam=x[:u]
        d=np.r_[lam*self.aa,x[u:self.j]]
        R=x[self.j]*np.eye(self.n)+self.h.conj().T@(d[:,None]*self.h)
        R=.5*(R+R.conj().T)
        L=np.linalg.solve(R,self.h.conj().T)
        F=self.h@L
        z=realdiag(F)
        need(z.min()>0 and np.all(np.isfinite(z)),'positive Gram matrix')
        return d,L,F,z

    def equations(self,y,detail=False):
        u,j=self.u,self.j
        x=np.exp(y)
        lam,nu,mu=x[:u],x[u:j],x[j]
        d,L,F,z=self.matrices(x)
        B=L/z
        C=F/z
        cross=abs(C)**2
        np.fill_diagonal(cross,0.)
        norm=(abs(B)**2).sum(axis=0)
        denom=1-d[:u]*z[:u]
        need(np.min(denom)>0,'HU rank-one update')
        desired=lam*self.a*z[:u]/denom
        p=np.r_[abs(desired)**2,x[j+1:]]
        interference=1+cross@p
        power=norm@p
        linear=2*(self.a.conj()*desired).real
        domain=1+linear-self.aa*interference[:u]
        response=np.r_[desired,np.sqrt(p[u:])]
        if detail:
            return B*response,domain,power
        res=np.concatenate((lam*domain-1,np.log(nu*z[u:]/self.ratio),
                           [np.log(power/self.power)],np.log(p[u:]/(self.target*interference[u:]))))
        # Differentiate with respect to log-scale multipliers. L and F are
        # homogeneous of degree -1 in all the multipliers together.
        dim=len(y)
        eye=np.eye(dim)
        dL=np.zeros((dim,self.n,j),complex)
        dL[:j]=-d[:,None,None]*L.T[:,:,None]*F[:,None,:]
        dL[j]=-L-dL[:j].sum(axis=0)
        dF=self.h@dL
        dz=realdiag(dF)
        dB=(dL-B*dz[:,None,:])/z
        dC=(dF-C*dz[:,None,:])/z
        dcross=2*(C.conj()*dC).real
        ids=np.arange(j)
        dcross[:,ids,ids]=0.
        dnorm=2*(B.conj()*dB).real.sum(axis=1)
        change=(eye[:,:u]+dz[:,:u]/z[:u])/denom
        dp=np.column_stack((2*p[:u]*change,eye[:,j+1:]*p[u:]))
        di=dcross@p+dp@cross.T
        dpow=dnorm@p+dp@norm
        ds=linear*change-self.aa*di[:,:u]
        jac=np.column_stack((lam*(ds+domain*eye[:,:u]),eye[:,u:j]+dz[:,u:]/z[u:],
                            dpow/power,eye[:,j+1:]-di[:,u:]/interference[u:]))
        need(np.isfinite(res).all() and np.isfinite(jac).all(),'finite system')
        return res,jac.T

    def start(self,w0):
        u,j=self.u,self.j
        signal=self.h@w0
        desired=np.diag(signal).copy()
        np.fill_diagonal(signal,0.)
        interference=1+(abs(signal)**2).sum(axis=1)
        lam=1/(1+abs(desired[:u])**2/interference[:u])
        hu_price=np.sum(lam*self.aa)
        mu=max(hu_price/self.power,.001)
        nu=self.target*mu/np.sum(abs(self.h[u:])**2,axis=1)
        p=abs(desired[u:])**2
        for _ in range(12):
            d,L,F,z=self.matrices(np.r_[lam,nu,mu,p])
            nu=self.target*(1/z[u:]-nu)
            mu=max((hu_price+nu.sum())/self.power,.001)
        x=np.r_[lam,nu,mu,p]
        need(x.min()>0,'positive start')
        return np.log(x)

    def candidate(self,w0,warm=None):
        y=self.start(w0) if warm is None else np.array(warm)
        for step in range(60):
            f,J=self.equations(y)
            if max(abs(f))<=2e-12:
                w,d,p=self.equations(y,True)
                return w,y,step
            direction=np.linalg.solve(J,-f)
            size=min(1.,4/max(np.max(abs(direction)),1e-15))
            for _ in range(35):
                trial=y+size*direction
                if np.max(abs(trial))<90:
                    try:
                        g,_=self.equations(trial)
                    except (np.linalg.LinAlgError,ArithmeticError):
                        g=None
                    if g is not None and np.linalg.norm(g)<np.linalg.norm(f)*(1-.0001*size):
                        y=trial
                        break
                size*=.5
            else:
                raise ArithmeticError('no Newton descent')
        raise ArithmeticError('no certified solution')



def certificate(hu,nhu,w,a,target,prices,power=100.):
    """Bound the improvement over W, using natural logs until the final step.

    All feasible SOC points satisfy |z_kk|² / target >= 1 + interference.
    Add nonnegative multiples of those margins and the power margin to
    the log tangent. This gives a quadratic upper envelope. Check that
    each column Hessian is negative semidefinite after a reported shift
    of the power multiplier. A residual-gradient bound then works on the
    entire power ball, including singular protected-user blocks.
    """
    u,n=hu.shape
    j=u+len(nhu)
    prices=np.asarray(prices)
    need(prices.shape==(j+1,) and prices.min()>0,'positive dual multipliers')
    lam,nu,mu=prices[:u],prices[u:j],prices[j]
    channel=np.vstack([hu,nhu])
    z=channel@w
    desired=np.diag(z).copy()
    np.fill_diagonal(z,0.)
    inter=1+(abs(z)**2).sum(axis=1)
    sinr=abs(desired)**2/inter
    t=1+2*(a.conj()*desired[:u]).real-abs(a)**2*inter[:u]
    pw=float(np.vdot(w,w).real)
    violation=max(0.,pw/power-1,float(np.max(target-sinr[u:])))
    need(np.min(t)>0 and np.isfinite(t).all() and violation<1e-8,'QT domain or physical bounds')
    need(np.max(abs(desired[u:].imag))<1e-8 and desired[u:].real.min()>0,'protected phases')
    weights=np.r_[lam*abs(a)**2,nu]
    Q=mu*np.eye(n)+channel.conj().T@(weights[:,None]*channel)
    self_term=np.r_[weights[:u],nu*(1+1/target)]
    blocks=Q[None]-self_term[:,None,None]*channel.conj()[:,:,None]*channel[:,None,:]
    blocks=.5*(blocks+blocks.conj().transpose(0,2,1))
    low=float(np.linalg.eigvalsh(blocks).min())
    scale=1+np.max(np.sum(abs(blocks),axis=2))
    shift=max(0.,-low)+32*n*np.finfo(float).eps*scale
    blocks=blocks+shift*np.eye(n)
    L=np.linalg.cholesky(blocks)
    residual=np.linalg.norm(blocks-L@L.conj().transpose(0,2,1),axis=(1,2)).max()
    need(residual<shift,'PSD factor residual')
    b=np.zeros_like(w)
    b[:,:u]=hu.conj().T*(lam*a)
    r=b-np.einsum('jik,kj->ij',blocks,w)
    stationarity=float(np.linalg.norm(r))
    tangent=float(np.sum(lam*t-1-np.log(lam*t)))
    physical=(mu+shift)*(power-pw)+np.dot(nu,abs(desired[u:])**2/target-inter[u:])
    # The last term also bounds any negative curvature left by the
    # finite-precision Cholesky factorization.
    radius=np.sqrt(power)+np.sqrt(pw)
    gap=max(0.,float((tangent+physical+2*stationarity*radius+residual*radius**2)/LN2))
    need(np.isfinite(gap) and gap<=GAP,'active upper bound '+str(gap))
    value=float(np.log2(t).sum())
    upper_error=max(0.,float(np.max((t-1)-sinr[:u])))
    need(upper_error<1e-8,'QT inequality')
    return dict(objective=value,upper=value+gap,gap=gap,dual=prices.tolist(),power_shift=float(shift),
            factor_error=float(residual),stationarity=stationarity,physical_violation=violation,
            minimum_protected_margin=float(np.min(sinr[u:]-target)),power=pw,
            rate=float(np.log2(1+sinr[:u]).sum()),qt_violation=upper_error)


def solve(hu,nhu,w0,a,target,warm=None,power=100.):
    engine=Active(hu,nhu,a,target,power)
    attempts=[]
    for initial in ([warm,None] if warm is not None else [None]):
        try:
            w,theta,steps=engine.candidate(w0,initial)
            prices=np.exp(theta[:engine.j+1])
            report=certificate(hu,nhu,w,a,target,prices,power)
            old=hu@w0
            sig=np.diag(old).copy()
            np.fill_diagonal(old,0.)
            den=1+(abs(old)**2).sum(axis=1)
            before=float(np.log2(1+abs(sig)**2/den).sum())
            need(np.max(abs(a-sig/den))<1e-8,'QT auxiliary')
            need(report['objective']>=before-1e-6 and report['rate']>=report['objective']-1e-8,
                 'monotonicity')
            report.update(before=before,iterations=steps,failed_trials=attempts)
            return w,theta,report
        except (ArithmeticError,np.linalg.LinAlgError) as e:
            attempts.append(str(e))
    raise ArithmeticError('active proposal failed '+str(attempts))

