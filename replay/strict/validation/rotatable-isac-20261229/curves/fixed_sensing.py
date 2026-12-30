"""Conditional covariance limits for fixed BS orientation with the sensing bridge disabled."""
import math
import numpy as np
from paper_axes import need

WAVE=.1
SETTINGS=[(2,2,0),(2,2,2),*[(1,n,0)for n in range(4,9)],(2,4,2)]
REGIONS=[[18,36,18,36],[126,144,0,18]]


def array(rows,cols,b):
    need((rows,cols,b)in SETTINGS,'target shape')
    xy=.5*np.array([(i-(rows-1)/2,j-(cols-1)/2)for j in range(cols)for i in range(rows)])
    az=np.repeat(np.arange(-180,181,36),6)
    el=np.tile(np.arange(-45,46,18),11)
    t=np.zeros(66)
    for x,y,u,v in REGIONS:
        t[(az>=x)&(az<=y)&(el>=u)&(el<=v)]=1
    need(int(t.sum())==2,'desired locations')
    a,e=np.deg2rad(az),np.deg2rad(el)
    h=np.stack([np.cos(a),np.sin(a)])*np.cos(e)
    # Aperture coordinates above are in wavelengths.
    z=np.sqrt(2*(1+b))*np.maximum(0,np.sin(e))**(b/2)*(e>0)
    return z*np.exp(2j*math.pi*(xy@h)),t


def herm(x):
    return x.T.conj()


def sym(x):
    return (x+herm(x))*.5


def psd(x):
    v,T=np.linalg.eigh(sym(x))
    return (T*np.maximum(v,0))@herm(T)


def evaluate(H,Z):
    return np.sum(H.conj()*(Z@H),axis=0).real


def adjoint(H,x):
    return sym((H*x)@herm(H))


def verify(H,d,Q,y):
    p=evaluate(H,Q)
    l=2*y@d-y@y
    h=np.linalg.norm(p-d)**2
    e=d@d
    v=float(np.min(np.linalg.eigvalsh(-adjoint(H,y))))
    s=float(np.min(np.linalg.eigvalsh(Q)))
    need(np.max(abs(Q-herm(Q)))<1.e-10 and v>1e-13 and s>0,'primal and dual PSD')
    need(0<l<=h<e and p@d>0,'residual interval')
    return dict(lower=l/e,upper=h/e,gap=(h-l)/e,dual_eigenvalue=v,primal_eigenvalue=s)


def fit(r,c,b):
    """Accelerated projected iterations. Each endpoint has an independent weak-duality check."""
    H,d=array(r,c,b)
    m=len(H)
    norm=np.linalg.eigvalsh(np.abs(herm(H)@H)**2)[-1]
    q=z=np.zeros((m,m),dtype=complex)
    L=np.linalg.cholesky(H@herm(H))
    R=np.linalg.inv(L)
    best=math.inf
    for i in range(1,30001):
        t=psd(z+adjoint(H,d-evaluate(H,z))/norm)
        z=t+(t-q)*((i-1)/(i+2))
        q=t
        if i%40:continue
        Q=sym(t)+np.eye(m)*1.e-12
        y=d-evaluate(H,Q)
        value=np.linalg.eigvalsh(sym(R@adjoint(H,y)@herm(R)))[-1]
        y-=max(0.,float(value))+1.e-10
        p=evaluate(H,Q)
        gap=(np.linalg.norm(p-d)**2-2*y@d+y@y)/(d@d)
        if gap<best:
            best=gap
            chosen=Q,y,i
        if best<1.e-8:break
    Q,y,k=chosen
    checks=verify(H,d,Q,y)
    need(checks['gap']<1.e-6,'covariance accuracy')
    return dict(rows=r,cols=c,exponent=b,steps=k,primal_real=Q.real.tolist(),
                primal_imag=Q.imag.tolist(),dual=y.tolist(),**checks)


def rerun(t):
    H,d=array(t['rows'],t['cols'],t['exponent'])
    Q=np.asarray(t['primal_real'])+1j*np.asarray(t['primal_imag'])
    y=np.asarray(t['dual'])
    q=verify(H,d,Q,y)
    need(max(abs(t[k]-v)for k,v in q.items())<1e-10,'bounds')
    return q
