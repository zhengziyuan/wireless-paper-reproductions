"""The interference-denominator quadratic transform for fixed MRT.

Use normalized real beam amplitudes. Each frozen-auxiliary maximization is
concave on the nonnegative unit ball intersected with its log domain.
A tangent bound at a candidate checks the inner optimum independently of
the sign convention of the Newton multiplier.
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import minimize

from channels import require

LN2 = np.log(2.)
GAP = 2e-8
CAP = 1500


def frozen(x, a, e, y2, hessian=False):
    t = 1-y2+2*a*x-(e@(x*x)[:, :, None])[:, :, 0]
    j = 2*(a[:, :, None]*np.eye(x.shape[1]) - e*x[:, None, :])
    with np.errstate(divide="ignore", invalid="ignore"):
        j = j/t[:, :, None]
        f = np.log(t).sum(axis=1)
    g = j.sum(axis=1)
    if hessian:
        return f, g, (2*(e/t[:, :, None]).sum(axis=1)[:, :, None]*np.eye(x.shape[1])
                      +j.swapaxes(1, 2)@j)
    return f, g


def certify(x, a, e, y2):
    f, g = frozen(x, a, e, y2)
    gap = np.linalg.norm(np.maximum(g, 0), axis=1)-(x*g).sum(axis=1)
    return f/LN2, gap/LN2


def score(x, d, cross):
    denominator = 1+(cross@(x*x)[:, :, None])[:, :, 0]
    y = d*x/denominator
    return np.log1p(d*x*y).sum(axis=1)/LN2, y


def safe_ball(x):
    x = np.maximum(x, 0.)
    return x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1.)


def scalar_inner(a, e, y2, x0):
    """Fallback using the same surrogate when the active set changes."""
    def z(x):
        return 1-y2 + 2*a*x - e@(x*x)

    def jac(x):
        return 2*(np.diag(a)-e*x)

    def f(x):
        t = z(x)
        u = np.maximum(t, 1e-10)
        # Extend outside the log domain with a supporting line, for trial steps only.
        return -(np.log(u)+(t-u)/u).sum(), -(jac(x)/u[:, None]).sum(axis=0)

    linear = dict(type="ineq", fun=lambda x: 1-x@x, jac=lambda x: -2*x)
    sol = minimize(f, x0, method="SLSQP", jac=True, constraints=[linear],
                   bounds=[(0., 1.)]*len(x0), options=dict(maxiter=300, ftol=1e-14))
    return safe_ball(sol.x[None])[0]


def finish_inner(a, e, y2, guess, previous):
    """Polish a rare SLSQP miss without changing the concave subproblem.

    The certificate is the maximum linearized improvement over the entire
    nonnegative ball. A small SLSQP step or function change is insufficient.
    First try the same ray on the sphere, then projected ascent with a
    safeguarded secant step and a domain-preserving backtrack.
    """
    a, e, y2 = a[None], e[None], y2[None]
    x = safe_ball(guess[None])
    f, g = frozen(x, a, e, y2)
    if not np.isfinite(f+g).all():
        x = safe_ball(previous[None])
    f, g, H = frozen(x, a, e, y2, True)
    require(np.isfinite(f+g).all(), "refinement domain")
    if np.linalg.norm(x)>0.:
        ray = x/np.linalg.norm(x)
        r, v = frozen(ray, a, e, y2)
        if np.isfinite(r+v).all() and r[0]>=f[0]:
            x, f, g = ray, r, v
    scale = 1./max(1.e-15, np.linalg.norm(H[0], ord=np.inf))
    for _ in range(10000):
        if certify(x, a, e, y2)[1][0] <= GAP*.75:
            break
        for _ in range(65):
            trial = safe_ball(x+scale*g)
            step = trial-x
            r, v = frozen(trial, a, e, y2)
            if (np.isfinite(r+v).all() and
                    r[0] >= f[0]+.05*np.sum(g*step)-5.e-15*max(1.,abs(f[0]))):
                break
            scale *= .5
        else:
            break
        if np.array_equal(trial, x):
            break
        curvature = np.sum(step*(g-v))
        scale = (np.clip(np.sum(step**2)/curvature, 1.e-18, 1.e14)
                 if curvature>0. else min(2*scale, 1.e14))
        x, f, g = trial, r, v
    return x[0]


def inner(a, e, y2, x0):
    x = x0/np.linalg.norm(x0, axis=1, keepdims=True)
    f, g = frozen(x, a, e, y2)
    require(np.isfinite(f).all(), "initial inner log domain")
    lam = np.maximum((x*g).sum(axis=1)/2, 1e-9)
    m = a.shape[1]
    active = np.ones(len(a), bool)
    for it in range(25):
        ids = np.flatnonzero(active)
        if not len(ids):
            break
        z = x[ids]
        aa, ee, yy = a[ids], e[ids], y2[ids]
        l = lam[ids]
        val, grad, h = frozen(z, aa, ee, yy, True)
        norm = (z*z).sum(axis=1)
        g = grad-2*l[:, None]*z
        residual = np.maximum(abs(g).max(axis=1), abs(norm-1))
        done = residual <= 2e-11
        active[ids[done]] = False
        if done.all():
            break
        rhs = np.stack((g, z), axis=2)
        p = np.linalg.solve(h+2*l[:, None, None]*np.eye(m), rhs)
        v, w = p[:, :, 0], p[:, :, 1]
        dl = ((z*v).sum(axis=1) + .5*(norm-1))/(2*(z*w).sum(axis=1))
        step = v-2*dl[:, None]*w
        alpha = np.ones(len(z))
        for _ in range(20):
            candidate = z+alpha[:, None]*step
            dual = l+alpha*dl
            y, dg = frozen(candidate, aa, ee, yy)
            nxt = np.maximum(abs(dg-2*dual[:, None]*candidate).max(axis=1),
                             abs((candidate*candidate).sum(axis=1)-1))
            okay = ((dual > 0) & (candidate.min(axis=1) >= -1e-12) &
                    np.isfinite(y) & (nxt < residual))
            if (okay|done).all():
                break
            alpha[~okay] *= .5
        ids_update = ids[okay & ~done]
        x[ids_update] = candidate[okay & ~done]
        lam[ids_update] = dual[okay & ~done]
        active[ids[~okay]] = False
    x = safe_ball(x)
    f, gap = certify(x, a, e, y2)
    redo = np.flatnonzero((gap > GAP) | ~np.isfinite(f+gap))
    for i in redo:
        x[i] = scalar_inner(a[i], e[i], y2[i], x0[i])
        value, bound = certify(x[i:i+1], a[i:i+1], e[i:i+1], y2[i:i+1])
        if not np.isfinite(value+bound).all() or bound[0]>GAP:
            x[i] = finish_inner(a[i], e[i], y2[i], x[i], x0[i])
    f, gap = certify(x, a, e, y2)
    require(np.isfinite(f+gap).all() and gap.max() <= GAP and gap.min() >= -1e-10,
            f"amplitude certificate {gap.max()}")
    return x, f, gap, len(redo)


def legacy_mrt(h, power):
    m = h.shape[-1]
    b = np.sum(abs(h)**2, axis=1)
    v = h/np.sqrt(b[:, None])
    cross = power*abs(h.conj().swapaxes(1, 2)@v)**2
    j = np.arange(m)
    cross[:, j, j] = 0
    d = np.sqrt(power*b)
    # The original coefficient starts at 1e-7 in a channel with 1e-3 noise.
    x = np.sqrt(1e-10*b/power)
    active = np.arange(len(h))
    last = np.full(len(h), 1e-9)
    terminal = np.zeros_like(x)
    displayed = np.empty(len(h))
    iterations = np.zeros(len(h), int)
    max_gap = 0.
    min_change = 0.
    rare = 0
    for i in range(1, CAP+1):
        q, y = score(x, d, cross)
        x, lower, gap, count = inner(y*d, y[:, :, None]**2*cross, y*y, x)
        max_gap = max(max_gap, float(gap.max()))
        min_change = min(min_change, float((lower-q).min()))
        rare += count
        require(min_change >= -GAP, "quadratic transform bound")
        passed = ((lower-last)/last < 5e-5)
        if i == CAP:
            passed[:] = True
        done = active[passed]
        terminal[done] = x[passed]
        displayed[done] = lower[passed]
        iterations[done] = i
        if passed.all():
            break
        active, x, d, cross, last = (v[~passed] for v in (active, x, d, cross, lower))
    amplitude = terminal*np.sqrt(power)
    precoder = v*amplitude[:, None, :]
    power_excess = float((np.sum(abs(precoder)**2, axis=(1, 2))-power).max())
    y = abs(h.conj().swapaxes(1, 2)@precoder)**2
    signal = y[:, j, j].copy()
    y[:, j, j] = 0.
    rates = np.log2(1+signal/(1+y.sum(axis=-1))).sum(axis=-1)
    require(power_excess < 1e-10 and np.all(rates >= displayed - 1e-9), "terminal score")
    return displayed, rates, amplitude**2, dict(max_gap=max_gap, rare=rare, min_change=min_change,
                steps=int(iterations.sum()), longest=int(iterations.max()),
                cap=int((iterations >= CAP).sum()), power_excess=power_excess)
