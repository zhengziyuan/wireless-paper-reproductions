"""Low- and high-K sanity checks and a weighted frame potential for placement."""
from math import pi
import numpy as np
from scipy.integrate import quad
from rician import operator,require
from projector import evaluate


def coefficients(n,eta):
    """Two scalar positive moments, with the exponential decay left intact."""
    m=len(eta)
    d=n-m+1
    require(n>1 and 1<=m<=n and min(eta)>0.,'dimensions and SNR')
    def w(c,r):
        if c<.01:
            # Resolve the O(c) boundary layer before adaptive quadrature.
            value=quad(lambda t:np.exp(-t)*t**(r-1)*(1.+c*t)**(-d-r),0.,np.inf,
                       epsabs=5.e-14,epsrel=5.e-14)[0]
            return c**r*value/np.log(2.)
        # u=s/(1+s) removes the apparent pole at s=0.
        y=quad(lambda u:(1-u)**(d-1)*u**(r-1)*np.exp(-u/(1-u)/c),0.,1.,
               epsabs=5.e-14,epsrel=5.e-14)[0]
        return y/np.log(2.)
    return np.array([[w(c,r)for c in eta]for r in (1,2)])


def second(n,G,eta):
    """Second-order rate and normalized inverse coefficients.

    The latter is undefined for a square channel, hence None.
    """
    m=len(eta)
    d=n-m+1
    p=m-1
    require(G.shape==(m,m) and max(abs(G.diagonal()-n))<1.e-9,'LOS column norms')
    D=(abs(G)**2).sum(axis=1)-n*n
    v,h=coefficients(n,eta)
    rate=d*(p*n-D)/(n*n-1)*v+d*(d+1.)/(2*(n+1))*h
    gram=(D-p*n-(n-1))/(n*n-1) if n>m else None
    return rate,gram


def strong(n,G):
    """Lead and first-order terms for K*B_star when the LOS matrix has full rank."""
    m=len(G)
    require(n>m and np.min(np.linalg.eigvalsh(G))>1.e-9,'full column rank')
    A=np.linalg.inv(G)
    return A,A.trace().real*A-(n-m)*A@A


class Coherence:
    """Maximize the location-dependent part of the low-K coefficient."""
    def __init__(self,n,directions,gains,power):
        self.n=n
        self.m=m=len(gains)
        self.u=np.asarray(directions,float)
        self.eta=power*np.asarray(gains)/m
        d=n-m+1
        w,_=coefficients(n,self.eta)
        self.weight=-d*(w[:,None]+w[None,:])/(n*n-1)
        np.fill_diagonal(self.weight,0.)

    def __call__(self,flat):
        t=np.asarray(flat).reshape(self.n,2)
        A=np.exp(2j*pi*(t@self.u.T))
        G=A.conj().T@A
        H=G*self.weight
        f=.5*np.vdot(G,H).real
        g=4*pi*((A@H)*A.conj()).imag@self.u
        return float(f),g.ravel()


def check_limits():
    rng=np.random.default_rng(553892)
    low=[]
    high=[]
    slope=[]
    for n,m in ((4,1),(5,3),(6,5)):
        t=rng.normal(size=(n,2))
        u=rng.normal(size=(m,2))
        eta=np.geomspace(.25,50.,m)
        a=np.exp(2j*pi*(t@u.T))
        f=Coherence(n,u,eta,m)
        y,g=f(t)
        probe=rng.normal(size=t.shape)
        probe/=np.linalg.norm(probe)
        step=1.e-5
        def at(j):
            B=np.exp(2j*pi*((t+j*step*probe)@u.T))
            return second(n,B.conj().T@B,eta)[0].sum()
        slope.append(float(abs(g@probe.ravel()-(8.*(at(1)-at(-1))-at(2)+at(-2))/(12.*step))))
        centre=evaluate(n,np.zeros((m,m)),eta,80)
        for G in (a.conj().T@a,n*np.eye(m),n*np.ones((m,m))):
            r,h=second(n,G,eta)
            def scaled(z):
                A=evaluate(n,z*G,eta/(1+z),80)
                B=(n-m)*(1+z)*operator(n,z*G)[0].diagonal().real
                return np.vstack((A-centre,B-1.))/z**2
            # Three step sizes. Cancel the O(K) and O(K^2) remainder
            # of the scaled difference before checking its limit.
            values=[scaled(z)for z in (.004,.002,.001)]
            R=(values[0]-6*values[1]+8*values[2])/3.
            low.append(np.max(abs(R-np.vstack((r,h))),axis=1))
            if np.linalg.eigvalsh(G).min()<=.05:
                continue
            A,B=strong(n,G)
            def left(z):
                return z*(z*operator(n,z*G)[0]-A)
            high.append(np.max(abs(2*left(16000.)-left(8000.)-B))/max(1.,np.max(abs(B))))
    err=dict(weak_cases=len(low),weak=np.max(low,axis=0).tolist(),
             strong_cases=len(high),strong=float(max(high)),slope=max(slope))
    require(max(err['weak'])<3.e-6 and err['strong']<1.e-5 and err['slope']<1.e-8,str(err))
    return err


if __name__=='__main__':
    print(check_limits())
