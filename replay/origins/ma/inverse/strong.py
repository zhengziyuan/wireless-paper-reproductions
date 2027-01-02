"""High-K limits for full-rank and exactly rank-deficient line-of-sight means.

These numerical limits apply to a fixed steering matrix. They need not
predict a finite-K rate reliably if a positive singular value is tiny.
"""
import numpy as np
from scipy.special import roots_jacobi
from limits import strong, operator, evaluate, require


def expansion(n,G,eta):
    """Coefficients of the rate, its mean-inverse bound, and their gap."""
    W,C=strong(n,G)
    y=W.diagonal().real
    offset=y+C.diagonal().real
    J=np.asarray(eta)
    require(y.shape==J.shape and J.min()>0,'powers')
    value=np.log2(1+J/y)
    jensen=-J*offset/(np.log(2.)*y*(y+J))
    gap=J*(2*y+J)*(W@W).diagonal().real/(np.log(2.)*y*(y+J)**2)
    return value,jensen,gap


def singular(n,A,eta,tolerance=1.e-11):
    """Which users keep a nonzero rate as K tends to infinity?

    For a user in the span of the others, report the leading coefficient
    of K times the rate. For the remaining users report the rate limit.
    The threshold is for identifying exact dependence in these controls.
    """
    m=A.shape[1]
    U,s,Vh=np.linalg.svd(A,full_matrices=False)
    d=n-m+1
    r=int(np.count_nonzero(s>tolerance*s.max()))
    h=m-r
    require(h>0 and r>0 and d>=1 and len(A)==n and len(eta)==m and np.min(eta)>0,'singular setup')
    proj=np.sum(abs(Vh[r:])**2,axis=0)
    W=np.sum(abs(Vh[:r]/s[:r,None])**2,axis=0)
    # Rank and projection tests use amplitude units throughout. The
    # squared norm can be numerically small even at a resolved rank.
    cutoff=tolerance*s[0]
    amp=np.sqrt(proj)
    flags=amp>tolerance
    def apart(values,threshold):
        return not np.any((values>=threshold/5.)&(values<=threshold*5.))
    require(apart(s,cutoff)and apart(amp,tolerance),'unresolved rank or projection')
    for j in range(m):
        s_minus=np.linalg.svd(np.delete(A,j,axis=1),compute_uv=False)
        require(apart(s_minus,cutoff) and int(np.count_nonzero(s_minus>cutoff))==r-int(not flags[j]),
                'ambiguous column dependence')
    x,p=roots_jacobi(100,h-1,d-1)
    p=p/p.sum()
    t=(1+x)*.5
    rate=np.zeros(m)
    lower=np.zeros(m)
    for i,k in enumerate(eta):
        if flags[i]:
            rate[i]=d*k/(np.log(2.)*proj[i])
            lower[i]=(d-1)*k/(np.log(2.)*proj[i])
        else:
            rate[i]=p@np.log2(1+k*t/W[i])
            lower[i]=np.log2(1+k*(d-1)/((n-r)*W[i]))
    return flags,rate,lower


def examine():
    rng=np.random.default_rng(795336)
    a=[]
    b=[]
    ex=[]
    for n,m in [(4,1),(5,3),(6,5)]:
        eta=np.geomspace(.15,12.,m)
        z=np.exp(2j*np.pi*np.outer(np.arange(n),np.arange(m))/n)
        q=np.exp(1j*rng.uniform(-.42,.42,z.shape))
        for A in [z,z*q]:
            G=A.conj().T@A
            v,x,y=expansion(n,G,eta)
            require((y>0).all(),'positive gap coefficient')
            def full(k):
                mean=(1+k)*operator(n,k*G)[0].diagonal().real
                R=evaluate(n,k*G,eta/(1+k),96)
                L=np.log2(1.+eta/mean)
                return k*np.array([L-v,R-L,R-v])
            for k in [1024.,2048.,4096.]:
                e=full(k)
                if k>1024:
                    vstar=2*e-eprev
                eprev=e
            a.append(np.max(abs(vstar-np.stack((x,y,x+y))),axis=1))
    for n,m in [(3,3),(4,3),(6,5)]:
        eta=np.geomspace(.05,4.,m)
        z=np.exp(2j*np.pi*np.outer(np.arange(n),np.arange(m))/n)
        for r in sorted(set([1,2,m-1])):
            A=z.copy()
            A[:,r:]=A[:,[0]]*np.exp(1j*.7*np.arange(1,m-r+1))
            G=A.conj().T@A
            flags,x,y=singular(n,A,eta)
            require(flags.sum()==m-r+1 and (x>y).all(),'rank control')
            def scaled(k):
                R=evaluate(n,k*G,eta/(1+k),96)
                if n>m:
                    mean=(1+k)*operator(n,k*G)[0].diagonal().real
                    L=np.log2(1.+eta/mean)
                else:
                    L=np.zeros(m)
                return np.array([R,L])*np.where(flags,k,1.)
            v1=scaled(2048.)
            v2=scaled(4096.)
            v3=scaled(8192.)
            estimates=(v1-6*v2+8*v3)/3
            b.append(np.max(abs(estimates-np.stack((x,y)))/np.maximum(1.,np.stack((x,y))),axis=1))
            if n==4 and r==2:
                ex.append(dict(rows=n,columns=m,rank=r,scaled=flags.tolist(),
                               rate=x.tolist(),bound=y.tolist(),estimated=estimates.tolist()))
    out=dict(full=len(a),coefficient_error=np.max(a,axis=0).tolist(),
             deficient=len(b),scaled_error=np.max(b,axis=0).tolist(),example=ex)
    require(max(out['coefficient_error'])<1.e-5 and max(out['scaled_error'])<1.e-5,str(out))
    return out


if __name__=='__main__':
    print(examine())
