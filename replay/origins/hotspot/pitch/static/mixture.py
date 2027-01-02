"""A fixed beam map for all actual pitches in a specified interval.

Mix covariances separately for each user, solve the resulting statistical
problem, and use each user's SINR slack to refine the mixture. Neither
tightness of this relaxation nor convergence of the mixture search is
assumed. Feasibility and separation are evaluated independently.
"""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from intervals import Field,need,P,HIGH,F,adj,bracket,audit

NOISE=1./P


def responses(cov,V):
    return np.einsum('ij,...ij->...j',V.conj(),cov@V).real


def minimum(terms,power):
    total=NOISE+terms@power
    wanted=terms.diagonal(axis1=-2,axis2=-1)*power
    return wanted/total


def transform(x):
    return x/(1.-x)


def unpack(z):
    direction=z['V']
    return (np.asarray(z['prices']),np.asarray(z['shares']),
            np.array(direction['real'])+1j*np.array(direction['imag']))


def mean_problem(grid,mix):
    """Rows correspond to receiver indices. Each row sums to one."""
    Q=np.einsum('up,puij->uij',mix,grid)
    witness=bracket(Q,P,tight=True)
    p,q,V=unpack(witness)
    G=responses(grid,V)
    fraction=minimum(G,q)
    total=NOISE+G@q
    prob=p[:,None]*mix
    D=np.sum(total.T*prob)
    y=np.sum((total*fraction).T*prob)/D
    error=p[:,None]*((fraction-y)*total).T/D
    return y,error,witness,fraction


def two_points(field,centre,radius):
    """Optimize right endpoint weights. Test the physical lower separately."""
    grid=np.stack([field(centre-radius),field(centre+radius)])
    def objective(t):
        a,g,z,r=mean_problem(grid,np.column_stack((1.-t,t)))
        return 300.*a,300.*(g[:,1]-g[:,0])
    result=minimize(objective,np.full(15,.5),jac=True,method='L-BFGS-B',
                    bounds=[(0.,1.)]*15,
                    options=dict(maxiter=160,ftol=1.e-15,gtol=1.e-10,maxls=18))
    t=result.x
    mix=np.column_stack((1.-t,t))
    y,g,z,r=mean_problem(grid,mix)
    return dict(mix=mix,ctrl=z,value=transform(y),lower=transform(r.min()),
                ok=result.success,evaluations=result.nfev,gradient=g[:,1]-g[:,0])
