"""Full complex log-QT update with an a posteriori convex dual bound."""
from dataclasses import dataclass
import math
import numpy as np
from scipy.optimize import root,least_squares

LN=math.log(2.)


def need(x,why):
    if not x:raise ValueError(why)


def maximum(x):
    return float(np.max(abs(x),initial=0.))


def observe(y):
    s=np.diag(y).copy()
    z=y.copy()
    np.fill_diagonal(z,0.)
    q=1.+(abs(z)**2).sum(axis=1)
    return s,z,q,abs(s)**2/q


class Equations:
    """Positive variables are represented by their natural logarithms."""
    def __init__(self,C,a,targets):
        self.C=C
        self.G=C.conj().T.copy()
        self.I=np.eye(C.shape[1])
        self.rows=n=len(C)
        self.users=u=len(a)
        self.full=m=n+len(targets)+1
        self.Z=np.eye(m)
        need(n==len(targets)+u and np.min(targets)>0.,'dimensions')
        self.a=a
        self.d=abs(a)**2
        self.goals=targets
        self.qos=1+1/targets

    def calculate(self,z,keep=False):
        n,u,m=self.rows,self.users,self.full
        nu=np.exp(np.clip(z,-100,100))
        x=nu[:n].copy()
        x[:u]*=self.d
        B=self.I+(self.G*x)@self.C
        R=np.linalg.solve(B,self.G)
        T=self.C@R
        t=np.diagonal(T).real
        h=x*t
        delta=1.-h[:u]
        if min(delta.min(),t.min())<=0:raise ValueError('loss of definiteness')
        y=np.empty(n,complex)
        y[:u]=nu[:u]*self.a/delta
        y[u:]=nu[n:-1]
        W=R*y
        Y=T*y
        signal,off,inter,_=observe(Y)
        col=(abs(W)**2).sum(axis=0)
        p=col.sum()
        rhs=1./(nu[-1]*nu[:u])
        left=1.+2.*h[:u]/delta
        right=rhs+self.d*inter[:u]
        g=np.empty(m)
        g[:u]=np.log(left/right)
        g[u:n]=np.log(h[u:]*self.qos)
        g[n:-1]=np.log(abs(signal[u:])**2/(inter[u:]*self.goals))
        g[-1]=np.log(p)
        if keep:return W,x,nu[-1],g
        # dT/d(log x_k) = -x_k T[:,k] T[k,:].
        dt=self.Z[:n].copy()
        dt[:,:n]-=np.eye(n)+(abs(T)**2)*(x[None,:]/t[:,None])
        dh=dt+self.Z[:n]
        dy=self.Z[:n].copy()
        dy[:u]+=(h[:u]/delta)[:,None]*dh[:u]
        dy[u:]=self.Z[n:-1]
        ds=dt+dy
        dj=2.*(abs(off)**2@dy)
        dj[:,:n]-=2.*(T.conj()*(off@Y.conj().T)).real*x
        jac=np.empty((m,m))
        jac[:u]=(2.*h[:u]/delta**2/left)[:,None]*dh[:u]
        jac[:u]+=(rhs[:,None]*(self.Z[:u]+self.Z[-1])-self.d[:,None]*dj[:u])/right[:,None]
        jac[u:n]=dh[u:]
        jac[n:-1]=2.*ds[u:]-dj[u:]/inter[u:,None]
        dp=2.*(col@dy)
        dp[:n]-=2.*x*np.sum((R.conj().T@W)*Y.conj(),axis=1).real
        jac[-1]=dp/p
        return g,jac

    def start(self,V):
        u,n=self.users,self.rows
        signal,off,inter,sinr=observe(self.C@V)
        q=1+2*(self.a.conj()*signal[:u]).real-self.d*inter[:u]
        need(q.min()>0,'initial log domain')
        mu=max(.1,float(np.sum(self.d/q))*(1.+np.linalg.norm(self.C[:u])**2/u))
        alpha=1./(mu*q)
        x=np.r_[alpha*self.d,self.goals/(abs(self.C[u:])**2).sum(axis=1)]
        for _ in range(8):
            R=np.linalg.solve(self.I+(self.G*x)@self.C,self.G)
            t=np.diagonal(self.C@R).real[u:]
            x[u:]=1./(self.qos*t)
        s=np.maximum(abs(signal[u:]),np.sqrt(self.goals))/t
        return np.log(np.r_[alpha,x[u:],s,mu])


def certify(C,a,targets,V,mu,nu):
    """Upper-bound the entire concave objective by one strongly concave majorant."""
    u=len(a)
    signal,off,inter,sinr=observe(C@V)
    t=1.+2.*(a.conj()*signal[:u]).real-abs(a)**2*inter[:u]
    need(t.min()>0 and mu>0 and np.all(nu>=0),'signs')
    mult=1./t
    grad=-(abs(a)**2*mult)[:,None]*off[:u]
    np.fill_diagonal(grad,a*mult)
    protected=-nu[:,None]*off[u:]
    radius=np.sqrt(inter[u:])
    idx=np.arange(len(nu))
    protected[idx,u+idx]=nu*radius/np.sqrt(targets)
    R=C.conj().T@np.vstack([grad,protected])-mu*V
    p=float(np.vdot(V,V).real)
    slack=signal[u:].real/np.sqrt(targets)-radius
    dual=float((np.linalg.norm(R)**2/mu+mu*(1.-p)+2.*(nu*radius)@slack)/LN)
    # Accumulate the projection and complementarity contributions without cancellations.
    envelope=float((np.linalg.norm(R)**2/mu+mu*abs(1.-p)+2.*(nu*radius)@abs(slack))/LN)
    primal=max(0.,p-1.,float(np.max(targets-sinr[u:])),maximum(signal[u:].imag),float(-np.min(slack)))
    true=float(np.log2(1.+sinr[:u]).sum())
    objective=float(np.log2(t).sum())
    error=max(0.,float((t-1.-sinr[:u]).max()))
    return dict(power=p,primal=primal,gap=dual,absolute=envelope,tangent=float(np.linalg.norm(R)),
                tightness=error,true_rate=true,objective=objective)


def solve(hu,nhu,W0,noise,power,targets,a=None,warm=None):
    C=np.vstack([hu,nhu])*np.sqrt(power/noise)
    V=W0/np.sqrt(power)
    u=len(hu)
    signal,off,inter,sinr=observe(C@V)
    before=float(np.log2(1.+sinr[:u]).sum())
    if a is None:a=signal[:u]/inter[:u]
    else:a=a*np.sqrt(noise)
    initial=2*(a.conj()*signal[:u]).real-abs(a)**2*inter[:u]
    need(maximum(initial-sinr[:u])<1e-8,'input QT equality')
    eq=Equations(C,a,targets)
    attempts=[]
    for method in ('warm','root','least_squares'):
        if method=='warm'and warm is None:continue
        z0=warm if method=='warm' else eq.start(V)
        try:
            if method=='least_squares':
                r=least_squares(lambda s:eq.calculate(s)[0],z0,jac=lambda s:eq.calculate(s)[1],
                    xtol=1e-14,ftol=1e-14,gtol=1e-14,max_nfev=2000)
            else:
                r=root(eq.calculate,z0,jac=True,method='hybr',options=dict(xtol=1e-11,maxfev=300,factor=1.))
            z=r.x
            for _ in range(4):
                resid,J=eq.calculate(z)
                if maximum(resid)<1.e-14:break
                shift=np.linalg.solve(J,resid)
                if maximum(shift)>.2:break
                z-=shift
            X,x,mu,g=eq.calculate(z,keep=True)
            cert=certify(C,a,targets,X,mu,mu*x[u:])
            ok=(max(cert['primal'],cert['tightness'],cert['absolute'],maximum(g))<1.e-8 and
                cert['objective']>=before-1.e-8 and cert['true_rate']>=cert['objective']-1.e-8)
            attempts.append([method,int(r.nfev),bool(r.success),bool(ok)])
            if ok:
                cert.update(equations=maximum(g),attempts=attempts,before=before,mu=float(mu),nu=(mu*x[u:]).tolist())
                return X*np.sqrt(power),cert,z
        except (ValueError,FloatingPointError,np.linalg.LinAlgError)as err:
            attempts.append([method,str(err),False,False])
    raise ValueError('no certified QT result '+str(attempts)+' '+str(locals().get('cert','')))



def initialize(rows,targets,noise,power):
    """Minimum-power SOCP. No per-realization reduction of SINR targets."""
    C=rows*np.sqrt(power/noise)
    n,m=C.shape
    need(len(targets)==n and np.min(targets)>0.,'initial dimensions')
    G=C.conj().T.copy()
    Q=1.+1./targets
    z=np.log(targets/(abs(C)**2).sum(axis=1))
    for rep in range(55):
        x=np.exp(z)
        R=np.linalg.solve(np.eye(m)+(G*x)@C,G)
        T=C@R
        t=np.diagonal(T).real
        residual=np.log(x*t*Q)
        if maximum(residual)<2.e-13:break
        J=np.eye(n)-abs(T)**2*x/t[:,None]
        step=np.linalg.solve(J,residual)
        z-=step/max(1.,maximum(step)/2.)
    need(maximum(residual)<1.e-10,'initial dual equations')
    b=np.linalg.solve(np.diag(t*t*Q)-abs(T)**2,np.ones(n))
    need(np.min(b)>0.,'initial powers')
    V=R*np.sqrt(b)
    # Use all rows as protected users. At mu=1 the tangent to the
    # Lagrangian lower bounds minimum power after removing the constant.
    signal,off,inter,sinr=observe(C@V)
    slack=signal.real/np.sqrt(targets)-np.sqrt(inter)
    grad=-x[:,None]*off
    np.fill_diagonal(grad,x*np.sqrt(inter/targets))
    H=G@grad-V
    p=float(np.vdot(V,V).real)
    radius=float(np.linalg.norm(H)**2+2.*(x*np.sqrt(inter))@abs(slack))
    primal=max(0.,p-1.,float(np.max(targets-sinr)),maximum(signal.imag),float(-np.min(slack)))
    dual=float(x.sum())
    need(max(radius,primal,abs(p-dual))<1e-8,'initial dual/primal gate')
    return V*np.sqrt(power),dict(steps=rep+1,power=p,qos_dual=dual,absolute=radius,primal=primal,
                                 equations=maximum(residual),tangent=float(np.linalg.norm(H)))

