"""Additional fixed-array beamformer with reproducible starts.

The variable W is normalized to Frobenius norm one. H includes sqrt(P).
Optimize the equivalent weighted-MSE objective with the common transmit
scale free during each inner update. Normalize only the returned precoder.
"""
from __future__ import annotations

import numpy as np

from channels import require

MAX_ITERS = 1500
REL_STOP = 5e-7
KKT = 2e-3


def adj(x):
    return x.conj().swapaxes(-1, -2)


def normalized(x):
    norm = np.linalg.norm(x, axis=(1, 2))
    require(np.min(norm) > 0, "nonzero beam")
    return x/norm[:, None, None]


def start(h, style):
    m = h.shape[2]
    if style == "mrt":
        return h/np.linalg.norm(h, axis=1, keepdims=True)/np.sqrt(m)
    if style == "rzf":
        gram = adj(h)@h
        return normalized(h@np.linalg.inv(gram+m*np.eye(m)))
    if style == "water":
        q, r = np.linalg.qr(h)
        beam = q@adj(np.linalg.inv(r))
        d = (abs(beam)**2).sum(axis=1)
        levels = (1+np.cumsum(np.sort(d), axis=1))/np.arange(1, m+1)
        p = np.maximum(levels.min(axis=1, keepdims=True)-d, 0.)
        return normalized(beam*np.sqrt(p/d)[:, None, :])
    if style == "one":
        choose = np.linalg.norm(h, axis=1).argmax(axis=1)
        return normalized(h*np.eye(m)[choose, None])
    raise ValueError("start")


def coefficients(h, w, policy="full"):
    y = adj(h)@w
    m = h.shape[2]
    j = np.arange(m)
    desired = y[:, j, j].copy()
    y[:, j, j] = 0
    interference = 1.+(abs(y)**2).sum(axis=-1)
    snr = abs(desired)**2/interference
    f = np.log2(1+snr).sum(axis=1)
    u = desired/interference
    z = snr/(interference+abs(desired)**2)
    # z=w_i |a_i|^2 and u=w_i a_i for the WMMSE weight and receive scalar.
    linear = h*u[:, None, :]
    normal = (h*z[:, None, :])@adj(h)+np.eye(h.shape[1])*z.sum(axis=1)[:, None, None]
    if policy == "mrt":
        v = h/np.linalg.norm(h, axis=1, keepdims=True)
        normal = (v.conj()*(normal@v)).sum(axis=1).real
        linear = (v.conj()*linear).sum(axis=1).real
        residual = linear - normal*(v.conj()*w).sum(axis=1).real
        gap = np.linalg.norm(residual, axis=1)/np.maximum(1., np.linalg.norm(linear, axis=1))
        tx = v*(linear/normal)[:, None, :]
    else:
        require(policy == "full", "beamforming policy")
        residual = linear-normal@w
        gap = np.linalg.norm(residual, axis=(1, 2))/np.maximum(1., np.linalg.norm(linear, axis=(1, 2)))
        tx = np.linalg.solve(normal, linear)
    return f, gap, normalized(tx)


def improve(h, style, policy, seed=None):
    """Per-draw stopping. A cap never gets dropped from a mean."""
    w = normalized(seed.copy()) if style == "power" else start(h, style)
    f, gap, candidate = coefficients(h, w, policy)
    active = np.arange(len(h))
    old = f.copy()
    iterations = np.zeros(len(h), int)
    converged = np.zeros(len(h), bool)
    first = np.zeros(len(h), int)
    min_increment = 0.
    for step in range(1, MAX_ITERS+1):
        val, r, nxt = coefficients(h[active], candidate, policy)
        change = val-f[active]
        min_increment = min(min_increment, float(change.min()))
        require(min_increment > -1e-7 and np.isfinite(val+r).all(), "beamforming ascent")
        relative = change/np.maximum(f[active], 1.)
        initial_hit = (first[active]==0)&(relative < 5e-5)
        first[active[initial_hit]] = step
        stop = (relative < REL_STOP)&(r <= KKT)
        f[active] = val
        w[active] = candidate
        gap[active] = r
        iterations[active] = step
        converged[active] = stop
        if stop.all():
            break
        active = active[~stop]
        candidate = nxt[~stop]
    return w, f, converged, dict(start=style, min_change=min_increment,
        mean_rate=float(f.mean()), mean_initial=float(old.mean()),
        steps=int(iterations.sum()), longest=int(iterations.max()),
        first_budget=int(first.sum()), first_missed=int((first == 0).sum()),
        cap=int((~converged).sum()), maximum_scaled_residual=float(gap.max()))


def suite(h, power, policy="full", seed=None):
    y = h*np.sqrt(power)
    m = h.shape[-1]
    styles = ["mrt", "rzf", "water"] if policy == "full" else ["mrt"]
    if policy == "full" and seed is not None:
        styles.append("power")
    probes = []
    best = start(y, "one")
    values = np.log2(1+np.max(np.sum(abs(y)**2, axis=1), axis=1))
    selected = np.zeros(len(y), int)
    passed = np.ones(len(y), bool)
    for i, style in enumerate(styles):
        w, f, done, report = improve(y, style, policy, seed)
        probes.append(report)
        use = f > values
        best[use] = w[use]
        values[use] = f[use]
        selected[use] = i+1
        passed[use] = done[use]
    extra = {}
    if policy == "mrt":
        from power_challenge import compete
        best, candidate, check = compete(y, best)
        extra = dict(power=check, seed_mean=float(values.mean()))
        values = candidate
    field = abs(adj(y)@best)**2
    j = np.arange(m)
    useful = field[:, j, j].copy()
    field[:, j, j] = 0.
    carrier = np.log2(1+useful/(1+field.sum(axis=2))).sum(axis=1)
    error = float(np.max(abs(carrier-values)))
    norm = float(np.max(abs(np.sum(abs(best)**2, axis=(1, 2))-1)))
    require(error < 1e-10 and norm < 1e-10, "fixed beam verification")
    return best*np.sqrt(power), carrier, dict(starts=probes, selected_cap=int((~passed).sum()),
        selected=np.bincount(selected, minlength=1+len(styles)).tolist(), error=error, norm=norm, **extra)
