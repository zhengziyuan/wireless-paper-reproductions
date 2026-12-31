"""Historical full-beam quadratic transform with a declared feasibility seed.

No CVX solver state survives in the supplied material. We use the unique
minimum-norm point of the stored linear desired-signal inequalities.
A frozen-auxiliary convex subproblem is solved via its small dual and
checked with a bound on the true primal log utility.
"""
from __future__ import annotations

import numpy as np

from channels import require
from fast_fixed import adj

CAP = 1500
GAP = 2e-7
LN2 = np.log(2.)


def true_rate(h, w):
    y = adj(h)@w
    m = h.shape[2]
    j = np.arange(m)
    gain = y[:, j, j].copy()
    y[:, j, j] = 0
    denominator = 1+(abs(y)**2).sum(axis=2)
    snr = abs(gain)**2/denominator
    return np.log2(1+snr).sum(axis=1), gain/denominator, 1/(1+snr)


def terms(C, w, v):
    y = adj(C)@w
    j = np.arange(w.shape[2])
    t = 1.-v+2*y[:, j, j].real
    y[:, j, j] = 0
    t -= (abs(y)**2).sum(axis=2)
    y[:, j, j] = -1.
    return t, -y


def dual(C, v, x, curvature):
    """u are positive variational log weights. Last entry is the power price."""
    length, n, m = C.shape
    u, lam = x[:, :m], x[:, m]
    slices = C.transpose(0, 2, 1)
    rank = (slices*u[:, :, None])[:, :, :, None]*slices.conj()[:, :, None, :]
    A = lam[:, None, None]*np.eye(n) + rank.sum(axis=1)
    B = A[:, None]-rank
    w = np.linalg.solve(B, (slices*u[:, :, None])[..., None])[..., 0].swapaxes(1, 2)
    t, coupling = terms(C, w, v)
    slack = 1.-np.sum(abs(w)**2, axis=(1, 2))
    value = (u*t-1.-np.log(u)).sum(axis=1) + lam*slack
    gradient = np.column_stack([t-1/u, slack])
    if not curvature:
        return value, gradient
    j = C[:, None, :, :]*coupling.transpose(0, 2, 1)[:, :, None, :]
    R = np.concatenate((j, -w.transpose(0, 2, 1)[:, :, :, None]), axis=3)
    hessian = 2*(adj(R)@np.linalg.solve(B, R)).sum(axis=1).real
    i = np.arange(m)
    hessian[:, i, i] += 1./u**2
    return value, gradient, hessian, w


def certify(C, v, w):
    scale = np.maximum(1., np.linalg.norm(w, axis=(1, 2)))
    w = w/scale[:, None, None]
    t, coupling = terms(C, w, v)
    with np.errstate(invalid="ignore", divide="ignore"):
        utility = np.log2(t).sum(axis=1)
        g = (2./LN2)*(C/t[:, None])@coupling
        gap = np.linalg.norm(g, axis=(1, 2)) - (w.conj()*g).real.sum(axis=(1, 2))
    return w, utility, gap


def inner(h, y, u):
    C = h*y[:, None, :]
    v = abs(y)**2
    # Initial price comes from a feasible unit-norm design. At the tiny
    # feasibility seed its scale is instead set by the linear term.
    lam = np.maximum((u*v).sum(axis=1), 1e-8)
    tiny = (u.min(axis=1) > .99999)
    lam[tiny] = np.linalg.norm(C[tiny], axis=(1, 2))
    initial = np.column_stack([u, lam])
    m = u.shape[1]
    out = np.zeros_like(h)
    lower = np.zeros(len(h))
    gaps = np.full(len(h), np.inf)
    waiting = np.arange(len(h))
    x = initial
    calls = 0
    for iteration in range(50):
        c, z = C[waiting], v[waiting]
        value, g, B, w = dual(c, z, x, True)
        test, scores, gap = certify(c, z, w)
        calls += len(x)
        hit = np.isfinite(scores+gap) & (gap >= -1e-9) & (gap <= GAP)
        ids = waiting[hit]
        out[ids] = test[hit]
        lower[ids] = scores[hit]
        gaps[ids] = gap[hit]
        if np.all(hit):
            break
        waiting = waiting[~hit]
        c, z, x, B, g, value = [a[~hit] for a in (c, z, x, B, g, value)]
        delta = np.linalg.solve(B, -g[..., None])[..., 0]
        deriv = (delta*g).sum(axis=1)
        require(np.max(deriv) <= 1e-10, "dual descent")
        ratio = np.maximum(0., -delta/x).max(axis=1)
        step = np.minimum(1., .98/np.maximum(ratio, 1e-30))
        for _ in range(35):
            trial = x + step[:, None]*delta
            f, _ = dual(c, z, trial, False)
            accept = f <= value+1e-4*step*deriv+1e-12
            if accept.all():
                x = trial
                break
            step[~accept] *= .5
        else:
            raise ArithmeticError("dual line search")
    else:
        raise ArithmeticError(f"frozen full beam not certified in {len(waiting)} cases")
    return out, lower, gaps, calls


def full_qt(channel, power):
    h = np.sqrt(power)*channel
    needed = 1e-6/np.sqrt(.001)
    w = h*(needed/(abs(h)**2).sum(axis=1))[:, None]
    require(np.linalg.norm(w, axis=(1, 2)).max() <= 1., "minimum-norm start")
    ids = np.arange(len(h))
    previous = np.full(len(h), 1e-9)
    upper_gap = 0.
    loss = 0.
    solves = 0
    steps = np.zeros(len(h), int)
    finished = np.zeros(len(h), bool)
    beams = np.zeros_like(w)
    display = np.zeros(len(h))
    for iteration in range(1, CAP+1):
        rate, y, u = true_rate(h[ids], w)
        w, values, gap, count = inner(h[ids], y, u)
        upper_gap = max(upper_gap, float(gap.max()))
        loss = min(loss, float((values-rate).min()))
        solves += count
        require(loss >= -GAP-1e-9, "accepted full beam")
        stop = (values-previous)/previous < 5e-5
        steps[ids] = iteration
        finished[ids] = stop
        beams[ids] = w
        display[ids] = values
        if stop.all():
            break
        ids, w, previous = ids[~stop], w[~stop], values[~stop]
    final = true_rate(h, beams)[0]
    norm = np.linalg.norm(beams, axis=(1, 2))
    require(np.all(final >= display-1e-8) and np.max(norm) <= 1+1e-10, "full endpoint")
    return beams*np.sqrt(power), display, final, dict(outer=int(steps.sum()), longest=int(steps.max()),
        limit=int((~finished).sum()), inner=solves, support=upper_gap, monotonicity=loss,
        power_excess=float(np.max(norm**2-1)*power))
