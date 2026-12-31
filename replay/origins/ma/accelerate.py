"""Refine the same slow-timescale criteria using exact array gradients.

No scatter samples enter a design. A candidate is always scored for
feasibility, objective and KKT residual by separate code after SLSQP.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import minimize, nnls

from channels import require, lattice, TAU, steering
from archive import region, inspect_feasible

LN2 = float(np.log(2.))
CAP = 320
PRIMAL = 2e-9
DUAL = 1e-4
ACTIVE = 1e-7


class Criterion:
    def __init__(self, mode, n, u, b, kappa, power):
        m = len(b)
        require(mode in ("MRT", "ZF") and m < n and kappa > 0 and power > 0, "objective")
        self.n = n
        self.m = m
        self.u = u
        self.mode = mode
        g = power*b
        self.q = kappa/(1+kappa)
        self.constant = np.eye(m)/(1+kappa)
        self.eta = g*(n-m)/m
        self.cross = np.outer(g, g)
        np.fill_diagonal(self.cross, 0.)
        pedestal = n*(2*kappa+1)/(1+kappa)**2
        self.noise = n*g.sum() + pedestal*self.cross.sum(axis=1)
        self.target = (n*n+pedestal)*g*g

    def __call__(self, flat):
        h = steering(flat.reshape(self.n, 2), self.u)
        s = h.conj().T@h
        if self.mode == "MRT":
            d = self.noise + self.q**2*(self.cross*abs(s)**2).sum(axis=1)
            rate = np.log1p(self.target/d).sum()
            w = self.target/((d+self.target)*d)
            jac = -self.q**2*(w[:, None]+w[None])*self.cross*s
        else:
            a = np.linalg.solve(self.constant + self.q/self.n*s, np.eye(self.m))
            diag = a.diagonal().real
            rate = np.log1p(self.eta/diag).sum()
            w = self.eta/((diag+self.eta)*diag)
            jac = self.q/self.n*(a*w)@a
        derivative = (2*TAU/LN2)*(((h@jac)*h.conj()).imag@self.u)
        return float(rate/LN2), derivative.ravel()


class Geometry:
    def __init__(self, n, box, distance=.5):
        self.n = n
        self.i, self.j = np.triu_indices(n, 1)
        self.b = np.tile(np.asarray(box), n)
        self.distance = distance
        self.box = box
        self.bounds = [(-v, v) for v in self.b]
        self.matrix = (np.eye(n)[self.i]-np.eye(n)[self.j])

    def slack(self, z):
        xy = self.matrix@z.reshape(self.n, 2)
        return (xy*xy).sum(axis=1)-self.distance**2

    def jac(self, z):
        xy = self.matrix@z.reshape(self.n, 2)
        return (2*self.matrix[:, :, None]*xy[:, None, :]).reshape(len(xy), -1)

    def residuals(self, z, grad):
        # Residual of grad + sum(mu_j grad s_j) = 0 for constraints s_j >= 0.
        slacks = np.r_[self.slack(z), self.b-z, self.b+z]
        use = slacks <= ACTIVE
        slack = float(slacks.min())
        if not np.any(use):
            return slack, float(abs(grad).max()), 0.
        basis = np.eye(2*self.n)
        a = np.vstack([self.jac(z), -basis, basis])[use]
        lam = nnls(a.T, -grad, maxiter=500)[0]
        residual = float(abs(grad+lam@a).max())
        complement = float(abs(lam*slacks[use]).max())
        return slack, residual, complement


def refine(function, geometry, initial):
    """Joint constrained refinement, compared only by the slow-timescale criterion."""
    x0 = np.array(initial, dtype=float).ravel()
    f0, g0 = function(x0)
    require(np.min(geometry.slack(x0)) >= -PRIMAL and np.max(abs(x0)-geometry.b) <= PRIMAL,
            "feasible start")
    if function.m == 1:
        z = x0
        steps, calls, status = 0, 1, 0
    else:
        def loss(x):
            f, g = function(x)
            return -f, -g
        solution = minimize(loss, x0, method="SLSQP", jac=True,
                            bounds=geometry.bounds,
                            constraints=[dict(type="ineq", fun=geometry.slack, jac=geometry.jac)],
                            options=dict(ftol=1e-12, maxiter=CAP))
        z = solution.x
        steps, calls, status = int(solution.nit), int(solution.nfev), int(solution.status)
    require(np.isfinite(z).all(), "returned finite position")
    f, g = function(z)
    slack, grad, comp = geometry.residuals(z, g)
    valid = slack >= -PRIMAL and np.isfinite(f) and f >= f0-1e-9
    use = bool(valid and f >= f0)
    ok = bool(valid and grad <= DUAL and comp <= DUAL and steps < CAP)
    audit = dict(initial=f0, objective=f, slack=slack, gradient=grad, comp=comp, status=status,
                 steps=steps, calls=calls, used=use, stationarity=ok, limit=steps >= CAP)
    return (z if use else x0).reshape(geometry.n, 2), audit


def optimize(mode, n, u, b, kappa, power, aperture, seeds, distance=.5, inset=0.):
    box = region(n, aperture)-inset
    geom = Geometry(n, box, distance)
    require(len(seeds) > 0 and all(np.shape(v) == (len(b), n, 2) for v in seeds.values()),
            "initial arrays")
    for v in seeds.values():
        inspect_feasible(v, box, distance, PRIMAL)
    audits, values, positions = [], [], []
    for j in range(len(b)):
        obj = Criterion(mode, n, u[j], b[j], kappa, power)
        winner = -np.inf
        note = {}
        for tag, arrays in seeds.items():
            z, log = refine(obj, geom, arrays[j])
            note[tag] = log
            f = max(log["initial"], log["objective"]) if log["used"] else log["initial"]
            if f > winner:
                winner, chosen, t = f, tag, z
        y, g = obj(t.ravel())
        require(abs(y-winner) < 1e-8, "selected criterion")
        gap, grad, comp = geom.residuals(t.ravel(), g)
        require(gap >= -PRIMAL, "selected array")
        passed = bool(grad <= DUAL and comp <= DUAL and not note[chosen]["limit"])
        audits.append(dict(runs=note, selected=chosen, stationarity=passed,
                           worst_residual=max(grad, comp)))
        values.append(y)
        positions.append(t)
    t = np.array(positions)
    inspect_feasible(t, box, distance, 2*PRIMAL)
    return dict(t=t, objective=np.array(values), audit=audits)
