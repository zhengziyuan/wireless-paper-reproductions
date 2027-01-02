"""Fixed-schedule maximin log ratios for the two-layer sensing array."""
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from aperture import need,pack,unpack,read
from contrast import EPS,DECLARED,Lattice,SCENE,targets

SCALE=10./np.log(10.)
REG=EPS/DECLARED
N=400
M=256
SIZE=N+M
K=9
TOL=1.e-5
COMP=1.e-6
# The discarded softmax mass is at most 33000 exp(-52).
CUT=52.


def extract(record):
    phi,theta=unpack(record['phi']),unpack(record['theta'])
    need(phase_error(phi,theta)<1.e-10,'feasible input phases')
    x=np.angle(np.r_[phi,theta])
    slots=record['point']['slots']
    return x,slots


def phase_error(phi,theta):
    need(phi.shape==(N,)and theta.shape==(M,),'layer sizes')
    return float(np.max(abs(abs(np.r_[phi,theta])-1.)))


def values(z):
    power=z.real*z.real+z.imag*z.imag
    return power*power


def pull(Z,cells):
    """Apply each placement's phase-incidence transpose to every row."""
    return np.concatenate((Z,np.take_along_axis(Z,cells,axis=1)),axis=1)


def diagonal(coeff,A,owner,cells):
    """Pull back 400-cell diagonal terms, including the cross-layer entries."""
    weighted=np.vstack([coeff[owner==j]@A[owner==j]for j in range(K)])
    h=np.zeros((SIZE,SIZE))
    j=np.arange(M)+N
    w=np.take_along_axis(weighted,cells,axis=1)
    h[np.diag_indices(SIZE)]=np.r_[weighted.sum(axis=0),w.sum(axis=0)]
    # Identical offsets are legal. Sum their contributions explicitly.
    for idx,row in zip(cells,w,strict=True):
        h[j,idx]+=row
        h[idx,j]+=row
    return h


def weighted_gram(x,weights):
    return (weights[:,None]*x).T@x


class Grid:
    def __init__(self,slots,lines=60):
        self.model=Lattice(lines)
        self.slots=np.array(slots,dtype=int)
        need(self.slots.shape==(K,) and np.all((self.slots>=0)&(self.slots<25)),
             'fixed schedule')
        self.cells=self.model.idx[self.slots]
        self.points=targets(SCENE)
        self.targets=self.model.A
        self.mask=self.model.outside.T
        self.candidates=int(self.mask.sum())
        self.mode='grid'

    def fields(self,x):
        phi,theta=self.model.angles(x)
        w=np.tile(phi,(K,1))
        w[np.arange(K)[:,None],self.cells]*=theta
        return w

    def rivals(self,w,signal,mu,order):
        raw=self.model.pattern@w.T
        all_levels=np.log(signal)[None,:]-np.log(values(raw)+REG)
        all_levels[~self.mask]=np.inf
        m=float(all_levels.min())
        owner,index=np.nonzero(all_levels.T<=m+mu*CUT)
        levels=all_levels[index,owner]
        extra={'index':index,'angles':self.model.scan[index]}
        if order:
            extra['field']=self.model.pattern[index]*w[owner]
        return owner,levels,extra

    def motion(self,weights,info,H):
        # The finite-grid rivals are independent of the phases.
        pass

    def loss(self,x,mu,order=2,custom=None):
        need(mu>0 and x.shape==(SIZE,),'smooth objective')
        w=self.fields(x)
        signal_cell=self.targets*w
        signal=values(signal_cell.sum(axis=1))
        need(signal.min()>1.e-12,'nonzero desired field')
        own,level,info=self.rivals(w,signal,mu,order)
        m=float(level.min())
        a=np.exp((m-level)/mu)
        s=a.sum()
        a/=s
        soft=float(m-mu*np.log(s))
        result=dict(low=m,soft=soft,level=level,weight=a,owner=own,
                    angle=info['angles'],index=info['index'])
        if 'angular_error'in info:
            result.update(angular_error=info['angular_error'],angular_curvature=info['angular_curvature'])
        if not order:return result
        if custom is not None:
            a=custom(result)
            result['weight']=a
        # Use the normalized complex contribution at each cell. A zero
        # opponent field cannot be active in the released designs.
        z=info['field']
        E=values(z.sum(axis=1))
        need(E.min()>1.e-8,'nonzero active sidelobe')
        rho=E/(E+REG)
        direct=signal_cell/signal_cell.sum(axis=1,keepdims=True)
        side=z/z.sum(axis=1,keepdims=True)
        origin=np.r_[np.arange(K),own]
        local=np.vstack((direct,side))
        ratio=pull(local,self.cells[origin])
        gfield=-4.*np.ascontiguousarray(ratio.imag)
        grad=gfield[own]-rho[:,None]*gfield[K:]
        g=a@grad
        result.update(grad=g,J=grad)
        if order==1:return result
        coeff=np.r_[np.bincount(own,weights=a,minlength=K),-a*rho]
        # Negative Hessian of the soft minimum, for trust-region minimization.
        # Each single unregularized log echo contributes
        # 4 Re(rr^T - diag(r)) in its own 400-dimensional phase chart.
        h=diagonal(coeff,local.real,origin,self.cells)*4.
        h-=4.*weighted_gram(np.ascontiguousarray(ratio.real),coeff)
        h+=.25*weighted_gram(gfield,coeff)
        h+=weighted_gram(gfield[K:],a*rho*(1.-rho))
        if custom is None:
            h+=weighted_gram(grad-g,a/mu)
        self.motion(a,info,h)
        result['H']=.5*(h+h.T)
        return result

    def finite(self,x,mu,seed=44102):
        rng=np.random.default_rng(seed)
        err=np.zeros(3)
        info=self.loss(x,mu)
        for block in (slice(0,N),slice(N,SIZE),slice(None)):
            v=np.zeros(SIZE);v[block]=rng.normal(size=v[block].shape)
            v/=np.linalg.norm(v)
            step=min(1.e-5,mu*.002)
            a,b=[self.loss(x+s*step*v,mu,1)for s in (1.,-1.)]
            d=(a['soft']-b['soft'])/(2*step)
            act=(b['grad']-a['grad'])/(2*step)
            hv=info['H']@v
            err=np.maximum(err,[abs(d-info['grad']@v),
                    np.linalg.norm(act-hv)/max(1.,np.linalg.norm(hv)),
                    abs(info['grad'][:N].sum())])
        need(np.max(err)<1.e-5,'gradient, curvature and phase-origin checks')
        return err.tolist()


def physical(x,slots):
    result=[]
    for n in (60,121):
        m=Lattice(n)
        row=m.view(x,np.array(slots))
        result.append(row)
    return result


def witnesses(y):
    a=y['weight'];m=y['low']
    slack=float(a@(y['level']-m))
    norm=float(np.linalg.norm(y['grad']))
    entries=[]
    for i in range(len(a)):
        if a[i]>1.e-14:
            entries.append(dict(target=int(y['owner'][i]),index=int(y['index'][i]),
                angles=y['angle'][i].tolist(),weight=float(a[i]),log_ratio=float(y['level'][i])))
    need(abs(sum(r['weight']for r in entries)-1.)<1.e-10,'compressed mass')
    data=dict(active=entries,gradient=norm,slack=slack,
              passed=bool(norm<=TOL and slack<=COMP))
    if 'angular_error'in y:
        data.update(maximum_angular_error=float(max(y['angular_error'])),
                    least_angular_curvature=float(min(y['angular_curvature'])))
    return data
