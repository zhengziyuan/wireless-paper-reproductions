"""Weighted upper certificates and feasible downlinks on a fixed set of RIS phases."""
from dataclasses import dataclass
import warnings

import numpy as np
from scipy.optimize import minimize, linprog, OptimizeWarning

from geometry import need
from moments import outer, pairs, norm2, inner, square

TOL = 2.e-7


def resources(ch, leakage):
    # Rows identify a satellite-user stream. First column is aggregate GT leakage.
    a = np.zeros((ch.j, ch.u, 1 + ch.j))
    a[:, :, 0] = leakage / ch.cfg.limit
    for j in range(ch.j):
        a[j, :, 1+j] = 1 / ch.cfg.power
    return a.reshape((-1, 1 + ch.j))


@dataclass
class Fixed:
    signal: np.ndarray
    total: np.ndarray
    cost: np.ndarray
    direction: np.ndarray

    def fractions(self, t, rho):
        den = self.total @ t + self.cost @ rho
        num = self.signal @ t
        return num/den, den


class Problem:
    """For nonnegative simplex prices t and rho, evaluate each stream's best ratio."""
    def __init__(self, state, mr=None):
        self.x, self.mr = state, mr
        self.c = c = state.ch
        self.eye = np.eye(c.u)
        self.n = state.offset
        if mr is None:
            self.cov = (outer(state.h) + c.cov) / self.n[None, :, None, None]
        else:
            s = mr.desired / mr.power / self.n
            d = mr.intf / mr.power[:, None, :] / self.n[None, :, None]
            i = np.arange(c.u)
            d[:, i, i] += s
            a = (s[..., None]*self.eye).reshape(-1, c.u)
            self.fixed = Fixed(a, d.transpose(0, 2, 1).reshape(-1, c.u),
                               resources(c, mr.leak / mr.power), None)

    def matrix(self, t, rho):
        if self.mr is not None:
            return self.fixed
        c, h = self.c, self.x.h
        R = (np.einsum('u,juik->jik', t, self.cov) + rho[0]/c.cfg.limit*c.psi
             + rho[1:, None, None]/c.cfg.power*c.identity)
        # For every possible direction v the denominator is v^H R v.
        # Its maximizing direction for a rank-one numerator is R^{-1}h.
        v = np.linalg.solve(R, h.transpose(0, 2, 1)).transpose(0, 2, 1)
        v /= np.sqrt(norm2(v))[..., None]
        a = square(inner(h, v))/self.n
        b = (square(pairs(v, h)) + c.white[:, None] + c.rank*square(pairs(v, c.a))) / self.n
        leakage = square(inner(v, c.t[:, None])) + c.tv[:, None]
        return Fixed((a[..., None]*self.eye).reshape(-1, c.u),
                     b.reshape(-1, c.u), resources(c, leakage), v)


def lower(block, p):
    p = np.maximum(p, 0.)
    load = block.cost.T @ p
    need(load.max() > 0, "positive supply")
    p = p / load.max()
    v = block.signal.T @ p / (1 + block.total.T @ p)
    return v.min(), p


def equalize(prob, t, rho):
    """Semismooth Newton on the per-user maximum with fixed resource prices."""
    ch = prob.c
    for step in range(1, 21):
        block = prob.matrix(t, rho)
        z, den = block.fractions(t, rho)
        pick = z.reshape(ch.j, ch.u).argmax(axis=0)*ch.u + np.arange(ch.u)
        y = z[pick]
        if np.ptp(y) < 5.e-12:
            v = y.max()
            a = (block.signal[pick] - v*block.total[pick]).T
            p = np.zeros_like(z)
            p[pick] = np.linalg.solve(a, np.full(ch.u, v))
            if p.min() >= -1.e-8:
                lo, p = lower(block, p)
                if v-lo <= 1.e-9*(1-v):
                    return (block, p, t, rho, step, 0), t
            break
        jac = (block.signal[pick] - y[:, None]*block.total[pick])/den[pick, None]
        A = np.vstack([jac[:-1]-jac[-1], np.ones(ch.u)])
        try:
            delta = np.linalg.solve(A, np.r_[y[-1]-y[:-1], 0.])
        except np.linalg.LinAlgError:
            break
        if np.any(delta <= -t):
            t = t/y
        else:
            t = t+delta
        t /= t.sum()
    return None, t


def simplex(x):
    x = np.maximum(x, 0.)
    return x/x.sum()


def refine_prices(prob, t, rho):
    ch = prob.c
    def unpack(x):
        return x[:ch.u], x[ch.u:-1], x[-1]
    cache_x = None
    def evaluate(x):
        nonlocal cache_x, out
        if cache_x is None or not np.array_equal(cache_x, x):
            cache_x = x.copy()
            t, r, a = unpack(x)
            block = prob.matrix(t, r)
            z, den = block.fractions(t, r)
            d = np.column_stack([z[:, None]*block.total - block.signal, z[:, None]*block.cost])
            out = a-z, np.column_stack([d/den[:, None], np.ones(len(z))])
        return out
    out = None
    M = np.zeros((2, ch.u+ch.j+2))
    M[0, :ch.u] = 1.
    M[1, ch.u:-1] = 1.
    c = np.zeros(M.shape[1])
    c[-1] = 1.
    z = prob.matrix(t, rho).fractions(t, rho)[0]
    q = minimize(lambda x: x[-1], np.r_[t, rho, z.max()], jac=lambda x: c,
                 method="SLSQP", bounds=[(0., 1.)]*M.shape[1],
                 constraints=[dict(type='eq', fun=lambda x: M@x-1., jac=lambda x: M),
                              dict(type='ineq', fun=lambda x: evaluate(x)[0], jac=lambda x: evaluate(x)[1])],
                 options=dict(ftol=2.e-13, maxiter=120))
    t, rho, _ = unpack(q.x)
    need(np.isfinite(q.x).all(), "finite prices")
    return simplex(t), simplex(rho), int(q.nit), int(q.status)


def allocation(block, xi):
    """Recover finite-beam powers via parametric LP and a dual derivative."""
    n, u = block.signal.shape
    j = block.cost.shape[1]
    weights = 1./block.cost.max(axis=1)
    c = np.r_[np.zeros(n), -1.]
    D = np.zeros((u+j, n+1))
    D[:u, -1] = 1.
    D[u:, :-1] = block.cost.T*weights
    b = np.r_[np.zeros(u), np.ones(j)]
    for it in range(1, 21):
        D[:u, :-1] = (xi*block.total - block.signal).T*weights
        with warnings.catch_warnings():
            # SciPy forwards the unlisted per-HiGHS worker option to HiGHS.
            warnings.filterwarnings("ignore", "Unrecognized options detected.*threads", OptimizeWarning)
            sol = linprog(c, D, b, method="highs-ds",
                          options=dict(threads=1, dual_feasibility_tolerance=1.e-9,
                                       primal_feasibility_tolerance=1.e-9))
        need(sol.success, f"power LP status {sol.status}")
        x = weights*sol.x[:-1]
        t = simplex(-sol.ineqlin.marginals[:u])
        rho = simplex(-sol.ineqlin.marginals[u:])
        eta = sol.x[-1]
        if eta > 0 and abs(eta-xi) < 1.e-10:
            return lower(block, x)[1], t, rho, it
        if eta <= 0:
            xi *= .5
        else:
            xi += (eta-xi)/(1. + x@(block.total@t))
    return lower(block, x)[1], t, rho, it


def solve(prob, start=None):
    """Maximize a common SINR. Return the measured design and a separate upper bound."""
    c = prob.c
    t = np.ones(c.u)/c.u if start is None else start['t'].copy()
    rho = np.r_[1., np.zeros(c.j)]
    done, t = equalize(prob, t, rho)
    status, refine = 0, 0
    if done is not None:
        block, p, t, rho, steps, it = done
    elif prob.mr is not None:
        block = prob.fixed
        z = block.fractions(t, rho)[0]
        p, t, rho, it = allocation(block, z.max())
        steps = 0
    else:
        if start is not None:
            rho = start['rho'].copy()
            if rho[0] < .999:
                t = start['t'].copy()
        t, rho, steps, status = refine_prices(prob, t, rho)
        block = prob.matrix(t, rho)
        z = block.fractions(t, rho)[0]
        p, _, _, it = allocation(block, z.max())
    xi, p = lower(block, p)
    z = block.fractions(t, rho)[0].max()
    need(0 < xi < 1 and xi <= z+1.e-9 and z < 1., "bracket")
    limit = z/(1-z)
    if prob.mr is None:
        x = block.direction * np.sqrt(p.reshape(c.j, c.u))[..., None]
        s, d, power, leak = prob.x.active(x)
    else:
        x = p.reshape(c.j, c.u) / prob.mr.power
        s, d, power, leak = prob.mr.metrics(x)
    ratio = s/d
    need(np.isfinite(ratio).all() and abs(xi/(1-xi)-ratio.min()) < 1.e-8 and
         leak <= c.cfg.limit+1.e-8 and max(power) <= c.cfg.power+1.e-7,
         "direct endpoint replay")
    gap = (limit-ratio.min())/max(1., limit)
    return dict(value=float(ratio.min()), sinr=ratio, power=power, gt=float(leak),
                v=x, t=t, rho=rho, upper=float(limit), gap=float(gap),
                steps=int(steps), lp=it, solver_status=status, certified=bool(-1.e-9 <= gap <= TOL))
