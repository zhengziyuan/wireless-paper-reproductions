"""Second-order checks on the small subset missed by the first-order policy.

Use an independent constrained trust-region solver and measured layout
differences. Every first-pass outcome remains available for comparison.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import minimize, Bounds, NonlinearConstraint

from channels import require, population, TAU
from accelerate import Criterion, Geometry, PRIMAL, DUAL, LN2
from archive import region, score
from metrics import interval

LIMIT = 1600


def mrt_hessian(fn, x):
    """Exact Hessian from phase differences and the quotient's chain rule."""
    n = fn.n
    m = fn.m
    d = fn.u[None,:,:]-fn.u[:,None,:]
    h = np.exp(1j*TAU*(x.reshape(n,2)@d.reshape(-1,2).T)).reshape(n,m,m)
    s = h.sum(axis=0)
    a = fn.q**2*fn.cross
    y = fn.noise+(a*abs(s)**2).sum(axis=1)
    g = fn.target/(y*(y+fn.target))
    grad = -2*TAU*np.einsum("ij,nij,ijd->ind",a,(h*s.conj()).imag,d).reshape(m,-1)
    unit = (1/y**2-1/(y+fn.target)**2)
    chain = (grad.T*unit)@grad
    kernel = (h[:,None]*h[None].conj()).real
    i = np.arange(n)
    kernel[i,i] -= (h*s.conj()).real
    curvature = np.einsum("i,ij,pqij,ijd,ije->pdqe",g,a,kernel,d,d).reshape(2*n,2*n)
    return (chain-2*TAU**2*curvature)/LN2


def differences(fn,x):
    result = []
    for direction in np.eye(len(x)):
        h = 1.e-5*direction
        value = (8*(fn(x+h)[1]-fn(x-h)[1]) -
                 (fn(x+2*h)[1]-fn(x-2*h)[1]))/12.e-5
        result.append(value)
    return np.array(result)


def independent(fn,geo,t):
    x = np.asarray(t).ravel()
    y0, gradient = fn(x)
    def hessian(v):
        if fn.mode == "MRT":
            return mrt_hessian(fn,v)
        second = differences(fn,v)
        return (second+second.T)*.5
    numerical = differences(fn,x)
    analytic = hessian(x)
    scale = max(1.,np.max(abs(analytic)))
    check = np.max(abs(numerical-analytic))/scale
    require(check<1.e-6, "second derivative")
    D = geo.matrix
    def constraint_curvature(z,v):
        return np.kron(2*(D.T*v)@D,np.eye(2))
    limits = NonlinearConstraint(geo.slack,0.,np.inf,jac=geo.jac,hess=constraint_curvature)
    def loss(z):
        val, grad = fn(z)
        return -val,-grad
    sol = minimize(loss,x,method="trust-constr",jac=True,hess=lambda z:-hessian(z),
                   constraints=[limits],bounds=Bounds(-geo.b,geo.b),
                   options=dict(gtol=1.e-12,xtol=1.e-13,barrier_tol=1.e-13,
                                initial_barrier_parameter=1.e-4,
                                initial_barrier_tolerance=1.e-5,maxiter=LIMIT))
    z = sol.x
    f,grad = fn(z)
    slack, err, comp = geo.residuals(z,grad)
    accepted = bool(slack>=-PRIMAL and f>=y0-1e-9 and
                    err<=DUAL and comp<=DUAL and sol.nit<LIMIT and np.isfinite(z).all())
    return dict(certified=accepted, hessian_relative=float(check), steps=int(sol.nit),
                status=int(sol.status), cap=bool(sol.nit>=LIMIT), variable=z.reshape(fn.n,2).tolist(),
                slack=slack,residual=err,complementarity=comp,initial=y0,objective=f)


def verify(refined,bank):
    cfg = refined["setup"]
    n,m,k,p,a = (cfg[q] for q in ("n","m","kappa","power","aperture"))
    geo = Geometry(n,region(n,a))
    rows = []
    for mode in ("MRT","ZF"):
        rec = refined[mode]
        v = np.asarray(rec["mean"]).copy()
        original = v.copy()
        for g,ok in enumerate(rec["passed"]):
            if ok:
                continue
            u,b,z = population(bank,n,m,[g])
            fn = Criterion(mode,n,u[0],b[0],k,p)
            info = independent(fn,geo,rec["positions"][g])
            t = np.array(info["variable"])[None]
            info.update(key=refined["key"],mode=mode,layout=g,old_rate=float(original[g]))
            if info["certified"]:
                rate = score(t,u,b,z,k,p,mode)[0].mean()
                info["rate"] = float(rate)
                v[g] = rate
            rows.append(info)
        if not all(rec["passed"]):
            for row in rows:
                if row["mode"]==mode:
                    row.update(corrected=interval(v),rate_change=interval(v-original))
    return rows


if __name__=="__main__":
    from channels import HERE, load_bank
    import json
    q = load_bank()
    for path in sorted((HERE/"refined").glob("*.json")):
        for item in verify(json.loads(path.read_bytes()),q):
            print(item["key"],item["mode"],item["layout"],item["certified"],item["residual"])
