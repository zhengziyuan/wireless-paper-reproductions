"""An extra service policy. Limit the probability of falling below +3 dB.

Each active protected receiver has its *own* chance constraint, conditional
on service. Fixed beams are inherited from the moment experiment. Only
powers and, when necessary, the duty schedule may change.
"""
from pathlib import Path
from functools import lru_cache
import math
import numpy as np
from scipy.special import roots_legendre
from coverage_probability import probability,unpack
from shared_model import HERE,P,HIGH,adj,need,squared,config,model,link,combine

TARGET=.0999
TOL=2.e-9


@lru_cache(None)
def grid(power,order):
    boundaries=np.r_[0.,np.exp2(np.arange(power+1))]
    a,b=boundaries[:-1,None],boundaries[1:,None]
    y,w=roots_legendre(order)
    return ((b+a)+(b-a)*y).ravel()/2.,((b-a)*w).ravel()/(2.*math.pi)


def response(mu,var,V,p,receiver,order=40):
    """Gil-Pelaez integral differentiated in the matrix, before eigendecomposition.

    V has one column per protected beam, followed by the hotspot block
    with Frobenius norm one. All columns of that block share one power.
    """
    n=len(p)-1
    s=np.sqrt(var)
    D=s[:,None]*V
    sign=np.full(V.shape[1],-HIGH)
    sign[receiver]=1.
    scales=np.r_[p[:n],np.full(V.shape[1]-n,p[-1])]
    A=(D*(sign*scales))@adj(D)
    e,U=np.linalg.eigh(A)
    R=adj(U)@D
    m=adj(U)@(mu.conj()/s)
    nc=squared(m)
    dispersion=np.sqrt(e**2@(1+2*nc))
    need(dispersion>0.,'dispersion')
    x=e/dispersion
    # Exponential decay is monotone in the integration frequency.
    # Keep three decades more headroom for the differentiated integral.
    for power in range(31):
        y=x*(2**power)
        a=np.sort(np.abs(y))[::-1]
        logphi=-nc@(y*y/(1+y*y))-.5*np.log1p(y*y).sum()
        if logphi < -42. and a[0]>1.:break
    else:raise ArithmeticError('insufficient decay')
    t,w=grid(power,order)
    t=t/dispersion
    y=t[:,None]*e
    B=1./(1.-1j*y)
    phi=np.exp(-1j*HIGH*t-np.log(1.-1j*y).sum(axis=1)+(B-1.)@nc)
    prob=.5-(w/t)@phi.imag/dispersion
    # If S=(I-itA)^(-1) and dA=sign*d*d', the derivative of
    # log phi / (it) is sign*(d'*S*d + (m'*S*d)*(d'*S*m)).
    tr=B@squared(R)
    left=B@(m.conj()[:,None]*R)
    right=B@(m[:,None]*R.conj())
    jac=-((w*phi)@(tr+left*right)).real*sign/dispersion
    return prob,np.r_[jac[:n],jac[n:].sum()]


class Sharing:
    def __init__(self,z,ids,k,W):
        self.n=len(ids)
        self.mu=z['nhu_mean'][ids]
        self.var=z['nhu_variance'][ids]
        self.ids=ids;self.k=k
        V=W[:,ids+list(range(k,16))].copy()
        V[:,:self.n]/=np.linalg.norm(V[:,:self.n],axis=0)
        V[:,self.n:]/=np.linalg.norm(V[:,self.n:])
        self.V=V
        g=squared(self.mu@V)+self.var@squared(V)
        self.g=np.column_stack((g[:,:self.n],g[:,self.n:].sum(axis=1)))
        need(np.isfinite(self.g).all(),'beam norms')

    def start(self):
        n=self.n
        J=-HIGH*self.g
        i=np.arange(n)
        J[i,i]=self.g[i,i]
        p=np.linalg.solve(np.vstack((J,np.ones(n+1))),np.r_[np.full(n,HIGH),P])
        need(p.min()>0.,'moment solution on subset')
        return p

    def evaluate(self,p,order=40):
        z=[response(m,v,self.V,p,i,order)for i,(m,v)in enumerate(zip(self.mu,self.var,strict=True))]
        a,J=zip(*z)
        return np.array(a),np.array(J)

    def expand(self,p):
        W=np.zeros((16,16),complex)
        W[:,self.ids]=self.V[:,:self.n]*np.sqrt(p[:-1])
        W[:,self.k:]=self.V[:,self.n:]*np.sqrt(p[-1])
        return W

    def cdf(self,p):
        W=self.expand(p)
        return np.array([probability(m,v,W,j,HIGH)for j,m,v in zip(self.ids,self.mu,self.var,strict=True)])

    def check(self,p):
        gain=self.g*p
        s=np.diag(gain).copy()
        np.fill_diagonal(gain,0.)
        return s/(1.+gain.sum(axis=1))


def validate_jacobian(f,seed):
    p=f.start()
    t,J=f.evaluate(p,64)
    physical=f.cdf(p)
    inc=abs(t-physical).max()
    need(inc<1.e-9,'independent CDF')
    rng=np.random.default_rng(seed)
    dif=[];errors=[];changes=[]
    for _ in range(4):
        z=rng.normal(size=len(p))*p
        z/=max(np.linalg.norm(z/p),1.)
        def estimate(h):
            return (f.cdf(p+h*z)-f.cdf(p-h*z))/(2*h)
        # Around the median of a sharply concentrated link, the second-order
        # truncation term is appreciable. Keep the unsuccessful coarse test
        # as a diagnostic. Use the same three fixed scales for every user.
        a,b,c=[estimate(h) for h in (1.e-4,5.e-5,2.5e-5)]
        D=J@z
        errors.append([float(abs(e-D).max())for e in (a,b,c)])
        base=(4.*b-a)/3.
        refined=(4.*c-b)/3.
        dif.append(float(abs(refined-D).max()))
        changes.append(float(abs(refined-base).max()))
    need(max(dif+changes)<1.e-7,('directional probabilities',errors,dif,changes))
    return dict(cdf=float(inc),differences=dif,central=errors,refinement=changes)


def search(f,target=TARGET):
    """Newton steps restricted to the power simplex, backtracking on the residual.

    Failure to find a positive solution calls for a smaller active set.
    A failed search is not a proof of infeasibility.
    """
    p=f.start()
    scores,J=f.evaluate(p)
    reasons=[];small=1.e-10;count=1
    for step in range(32):
        residual=scores-target
        norm=float(np.linalg.norm(residual))
        reasons.append([norm,float(p[-1]),float(p.min())])
        if norm<TOL:
            direct=f.cdf(p)
            moments=f.check(p)
            care=float(np.max(np.abs(direct-scores)))
            need(care<1.e-8 and max(abs(direct-target))<2.e-8,'conditional service')
            need(abs(sum(p)-P)<1.e-7 and min(p)>0.,'transmit power')
            need(min(moments)>HIGH-1.e-7,'retain physical moment service')
            return dict(solved=True,steps=step,calls=count,p=p.tolist(),
                        miss=direct.tolist(),moments=moments.tolist(),difference=care,
                        residual=norm,condition=float(np.linalg.cond(J[:,:-1]-J[:,[-1]])),
                        path=reasons)
        M=J[:,:-1]-J[:,[-1]]
        if np.linalg.cond(M)>1.e12:break
        delta=np.linalg.solve(M,-residual)
        move=np.r_[delta,-delta.sum()]
        a=min(1.,.99/max(float(np.max(-move/p)),1.e-12))
        if a<1.e-8 or p[-1]<small:break
        for _ in range(16):
            new=p+a*move
            vals,D=f.evaluate(new)
            count+=1
            if np.linalg.norm(vals-target)<(1.-.01*a)*norm:
                p,scores,J=new,vals,D
                break
            a*=.5
        else:break
    return dict(solved=False,steps=step,calls=count,path=reasons)
