"""Dual power certificates for the instantaneous 100 W channel.

This module takes channel arrays only. No rate, phase or solver history
from a compared method enters the certificate construction.
"""
import numpy as np

FEEDS = 16
CELLS = 25
POWER = 100.
TARGET = 10.**0.3
# Verify a slightly larger admissible set than the physical target.
BUDGET = POWER + 2.e-7
GATE = TARGET - 2.e-8
# The auxiliary price proposal has a looser SINR and a larger power.
DESIGN_GATE = TARGET - 1.e-7
DESIGN_POWER = POWER + 5.e-7
LOG2 = np.log(2.)
ROUND_UP = 2.e-7


def need(ok, label):
    if not ok:
        raise ValueError(label)


def H(x):
    return x.conj().swapaxes(-1, -2)


def herm(x):
    return .5*(x+H(x))


def diag(x):
    return x.diagonal(axis1=-2, axis2=-1)


def dot(x, y):
    return (x*y).sum(axis=-1)


def solve(A, x):
    return np.linalg.solve(A, x[..., None])[..., 0]


def norm_sq(x):
    return x.real*x.real+x.imag*x.imag


def precision(A, prices):
    return np.eye(FEEDS)+H(A)@(A*prices[..., None])


def price_series(g, h=None, protected=None):
    """Solve for normalized receive directions, then verify the prices anew.

    With a single hotspot h, eliminate its price by requiring the auxiliary
    total to equal DESIGN_POWER. Without h, price the protected users alone.
    """
    n, k, m = g.shape
    need(m==FEEDS and 1<=k<m, "protected channel shape")
    gamma = DESIGN_GATE
    alpha = gamma/(1.+gamma)
    # Zero forcing can cost more than the entire power budget. Refine
    # the protected-only prices before adding an active hotspot.
    if h is None:
        U = H(g) @ np.linalg.inv(g@H(g))
    else:
        need(protected is not None and np.max(protected.sum(axis=1))<BUDGET,
             "initial protected-only prices")
        U = np.linalg.solve(precision(g,protected),H(g))
    for step in range(32):
        V = U / diag(g@U)[:, None, :]
        M = norm_sq(g@V)
        M[:, np.arange(k), np.arange(k)] = 0.
        left = np.eye(k)-gamma*H(M)
        rhs = gamma*norm_sq(V).sum(axis=1)
        if h is not None:
            cross = gamma*norm_sq(h@V)[:, 0, :]
            left += cross[..., None]
            rhs += DESIGN_POWER*cross
        v = solve(left, rhs)
        need(v.min()>0., "positive protected prices")
        S = precision(g,v)
        if h is not None:
            rest = DESIGN_POWER-v.sum(axis=1)
            need(rest.min()>0., "positive remaining price")
            S = S+rest[:, None, None]*(H(h)@h)
        U = np.linalg.solve(S,H(g))
        power = v*diag(g@U).real
        if np.max(abs(power-alpha))<2.e-10:
            break
    else:
        raise ValueError("price proposal")
    # Check all protected cones by a rank-one Schur complement.
    R = np.linalg.cholesky(S)
    x = np.linalg.solve(R,H(g))
    clearance = 1.-(1.+1./GATE)*v*norm_sq(x).sum(axis=1)
    need(clearance.min()>1.e-8, "protected dual cones")
    return v,clearance.min(axis=1)


def whitening(g):
    v,test = price_series(g)
    b = BUDGET-v.sum(axis=1)
    need(b.min()>0., "admission")
    L = np.linalg.cholesky(precision(g,v))
    return v,b,np.linalg.inv(H(L)),test


def single_link(g,h,protected):
    """An upper and an achievable lower rate on the same fixed channel."""
    q,margin = price_series(g,h,protected)
    a = DESIGN_POWER-q.sum(axis=1)
    R = precision(g,q)
    beta = a*(h@np.linalg.solve(R,H(h)))[:,0,0].real
    need(beta.min()>0. and (q.sum(axis=1)+a).min()>BUDGET, "dual excess")
    upper = np.log1p(beta)/LOG2+ROUND_UP
    # A separate primal construction with stricter physical targets.
    C = np.concatenate([g,h],axis=1)
    W = np.linalg.solve(R+a[:,None,None]*(H(h)@h),H(C))
    W /= np.linalg.norm(W,axis=1,keepdims=True)
    M = norm_sq(C@W)
    sigma = TARGET+2.e-8
    system = np.eye(FEEDS)*(1.+sigma)*diag(M)[:,:,None]-sigma*M
    system[:,-1,:] = 1.
    required = np.full((len(C),FEEDS),sigma)
    required[:,-1] = POWER-3.e-7
    p = solve(system,required)
    need(p.min()>0., "primal powers")
    beam = W*np.sqrt(p)[:,None,:]
    received = norm_sq(C@beam)
    s = diag(received).copy()
    j = np.arange(FEEDS)
    received[:,j,j] = 0.
    ratios = s/(1.+received.sum(axis=2))
    lower = np.log1p(ratios[:,-1])/LOG2
    need(np.max(norm_sq(beam).sum(axis=(1,2)))<POWER and
         np.min(ratios[:,:-1])>TARGET, "primal protection and power")
    need(np.min(upper-lower)>0. and np.max(upper-lower)<1.e-4, "fixed-link bracket")
    return lower,upper,q,margin


def fixed_tangent(c,b,rounds=40):
    """A log-determinant tangent valid at any nonnegative power proposal."""
    k = c.shape[1]
    p = np.broadcast_to(b[:,None]/k,(len(c),k))
    K = c@H(c)
    for _ in range(rounds):
        M = np.eye(k)+K*p[:,None,:]
        gains = diag(np.linalg.solve(M,K)).real
        need(np.min(gains)>0., "tangent direction")
        proposal = p*gains
        p = proposal*(b/proposal.sum(axis=1))[:,None]
    weighted = c*np.sqrt(p)[:,:,None]
    val = 2.*np.log(diag(np.linalg.cholesky(np.eye(k)+weighted@H(weighted))).real).sum(axis=1)
    R = precision(c,p)
    gain = norm_sq(np.linalg.solve(np.linalg.cholesky(R),H(c))).sum(axis=1)
    pad = b*gain.max(axis=1)-dot(gain,p)
    need(np.min(pad)>-1.e-9, "nonnegative tangent correction")
    return (val+np.maximum(pad,0.))/LOG2+ROUND_UP,p,pad/LOG2


def stack_blocks(direct, ground, feed):
    """One direct row followed by one row per reflective cell."""
    return np.concatenate([direct[:,:,None,:],ground[:,:,:,None]*feed[:,None,:,:]],axis=2)

