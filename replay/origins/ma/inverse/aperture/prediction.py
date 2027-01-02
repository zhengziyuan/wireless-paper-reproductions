"""A common-aperture ZF ceiling with geometry-only channel predictors.

The candidate coefficients, grid parameters and multivariate first-order
bound are independent of every evaluated fast fading realization.
"""
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys
import numpy as np
from scipy.special import roots_legendre

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from orthogonal import windows,require

SIZE=(18,12)
STEP=1./3.
WINDOW=(6.,4.)
DIST=.5
N=6
M=5
D=N-M+1
Y,J=np.triu_indices(M,1)
EXTRA=0
ROUNDS=48


@lru_cache(None)
def rule(order):
    return roots_legendre(order)


def reference(d,beta,z,tau,extra=EXTRA,order=80):
    """Rate and tangent in z for fixed squared coefficient norm tau."""
    beta,z,tau=np.broadcast_arrays(np.atleast_1d(beta),np.atleast_1d(z),np.atleast_1d(tau))
    require(beta.ndim==1 and beta.min()>0. and z.min()>=0. and tau.min()>=0.,'predictor inputs')
    require(d>=1 and extra in (0,1) and order>=32,'Gamma dimensions')
    x,w=rule(order)
    scale=d+z+(d+extra)*tau
    top=np.log1p(48.*scale*beta)
    step=.5*top[:,None]*(x+1.)
    s=np.expm1(step)/scale[:,None]
    rate=1.+(1.+tau[:,None])*s
    logL=extra*np.log1p(s)-(d+extra)*np.log1p((1.+tau[:,None])*s)-z[:,None]*s/rate
    weight=.5*top[:,None]*np.exp(-s/beta[:,None])/(-np.expm1(-step)*np.log(2.))
    y=(weight*(-np.expm1(logL)))@w
    derivative=(weight*np.exp(logL)*s/rate)@w
    require(np.all(derivative>0.) and np.isfinite(y).all(),'integral')
    return y,derivative


def lattice(nx,ny):
    return np.array(list(product(np.linspace(-3.,3.,nx+1),np.linspace(-2.,2.,ny+1))))


def features(u,nx,ny):
    xy=lattice(nx,ny)
    return np.cos((2.*np.pi*xy)@(u[Y]-u[J]).T)


def matrix(t):
    a=np.eye(M)
    a[Y,J]=a[J,Y]=t
    return a


def optimal(t,c,beta,regular):
    """Predictor at a symmetric aperture distribution. Columns have diagonal 1."""
    gram=matrix(t)
    inv=np.linalg.inv(c*gram+regular*np.eye(M))
    diag=inv.diagonal()
    coef=inv/diag
    scores=1./diag-regular
    slope=1./(np.log(2.)*(1./beta+D+scores))
    h=c*((coef*slope)@coef.T)
    return 2.*h[Y,J],coef


def design(grid,c,beta,regular):
    """Frank-Wolfe iterations are only used to propose comparison coefficients.

    A distribution on aperture locations yields a Gram matrix even if
    it cannot be reproduced by exactly six separated antennas.
    """
    t=grid.mean(axis=0)
    for turn in range(ROUNDS):
        q,coef=optimal(t,c,beta,regular)
        values=grid@q
        index=np.argmax(values)
        v=grid[index]-t
        if v@q<1.e-10:
            break
        low=0.;high=1.
        for _ in range(12):
            a=.5*(low+high)
            diff=optimal(t+a*v,c,beta,regular)[0]@v
            if diff>0.:
                low=a
            else:
                high=a
        t=t+low*v
    q,coef=optimal(t,c,beta,regular)
    return t,coef,float(np.max(grid@q)-t@q)


def cell_bounds(grid,step,mix):
    """Sum of the six largest cell maxima, plus grid interpolation error."""
    a,b=SIZE
    values=(grid@mix).reshape(a*step+1,b*step+1,-1)
    # Closed cells share edge nodes. Each actual antenna occupies just
    # one cell. Its diameter sqrt(2)/3 is less than the 1/2 spacing.
    ab=values[:-1,:-1].reshape(a,step,b,step,-1).max(axis=(1,3))
    bottom=values[step::step,:-1].reshape(a,b,step,-1).max(axis=2)
    side=values[:-1,step::step].reshape(a,step,b,-1).max(axis=1)
    tip=values[step::step,step::step]
    top=np.maximum(np.maximum(ab,bottom),np.maximum(side,tip)).reshape(a*b,-1)
    return np.partition(top,-N,axis=0)[-N:].mean(axis=0)


class Region:
    def __init__(self,u,depth=6):
        self.u=np.asarray(u,float)
        require(self.u.shape==(M,2) and depth>0,'directions')
        require(np.allclose(np.array(SIZE)*STEP,WINDOW) and STEP*np.sqrt(2.)<DIST,
                'cell diameter')
        self.masks=np.array(list(product([0.,1.],repeat=M)))
        self.coarse=features(self.u,36,24)
        self.fine=features(self.u,SIZE[0]*depth,SIZE[1]*depth)
        self.depth=depth
        self.error=.5*(np.pi*STEP/depth)**2*np.sum((self.u[Y]-self.u[J])**2,axis=1)
        self.aperture=lattice(36,24)
        self.responses=np.exp(2j*np.pi*(self.aperture@self.u.T))

    def certify(self,c,beta,previous,center,coef,extra=EXTRA,order=80):
        """Simultaneous upper bound for any subset, preserving the other ceilings.

        The constant terms cancel between the grid envelope and its
        tangent point. The residual coefficient matrix has unit diagonal.
        """
        require(coef.shape==(M,M) and np.array_equal(np.diag(coef),np.ones(M))
                and np.all(np.isreal(coef)),'real predictors')
        tau=((coef-np.eye(M))**2).sum(axis=0)
        z=c*(coef*(matrix(center)@coef)).sum(axis=0)
        values,der=reference(D,beta,z,tau,extra,order)
        P=2.*coef[Y,:]*coef[J,:]*(der*c)
        mix=P@self.masks.T
        upper=cell_bounds(self.fine,self.depth,mix)
        interpolation=self.error@abs(mix)
        high=previous.sum()+self.masks@(values-previous)+upper+interpolation-center@mix
        pick=int(np.argmin(high))
        nominal=float(previous.sum())
        # Add a small roundoff allowance to a new bound. The integral
        # order is doubled separately. These calculations are in binary64.
        bound=min(nominal,float(high[pick])+1.e-8)
        return dict(previous=nominal,upper=bound,subset=pick,z=z.tolist(),tau=tau.tolist(),
                    interval=float(interpolation[pick]),envelope=float(upper[pick]-center@mix[:,pick]))

    def solve(self,k,power,gains,previous=None,extra=EXTRA):
        c=k*N
        beta=gains*power/((1.+k)*M)
        if previous is None:
            previous=windows(N,self.u,gains,np.array(WINDOW)/2.,DIST,k,power)['spaced']
        center,coef,fw=design(self.coarse,c,beta,D+extra)
        result=self.certify(c,beta,previous,center,coef,extra)
        y,_=reference(D,beta,np.array(result['z']),np.array(result['tau']),extra,160)
        low,_=reference(D,beta,np.array(result['z']),np.array(result['tau']),extra,80)
        result.update(center=center.tolist(),coefficients=coef.tolist(),discrete_gap=fw,
                      quad_check=float(max(abs(y-low))))
        require(result['quad_check']<1.e-9,'quadrature stability')
        return result

