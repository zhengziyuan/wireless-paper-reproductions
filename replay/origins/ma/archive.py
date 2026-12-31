"""Rebuild Algorithms 1 and 2 with the recovered angular law and grid.

Use the previously verified two-variable minorants. Only simultaneous
linear algebra across different layouts is vectorized. Inside a layout
every update sees each preceding element at its *new* location.
"""
from __future__ import annotations
import sys
from pathlib import Path
from functools import partial

import numpy as np

from channels import HERE, require, lattice, channel, steering

STRICT = HERE.parents[1]/"strict"/"validation"/"two-timescale-ma-20261229"
if STRICT.is_dir():
    sys.path[:0] = [str(HERE), str(STRICT/"models"), str(STRICT)]

import block_moves as bm
import physics as rx

STOP = 5e-5
CAP = 10000


def region(n, aperture):
    """Half-width and half-height, in wavelengths, for two rows."""
    return np.array([n/4., 1.])*aperture


def inspect_feasible(t, box, d=.5, eps=2e-10):
    i, j = np.triu_indices(t.shape[-2], 1)
    closest = np.linalg.norm(t[..., i, :] - t[..., j, :], axis=-1).min(axis=-1)
    wall = np.max(np.abs(t) - box, axis=(-1, -2))
    require(np.isfinite(t).all() and np.min(closest) >= d-eps and np.max(wall) <= eps,
            "motion region or spacing")
    return float(np.min(closest)), float(-np.max(wall))


def historical(mode, n, u, b, kappa, power=1., aperture=2., pitch=None, record=0, *, half_sizes=None):
    """Terminal is the first accepted minorant stop.

    For the convergence panels alone, preserve the separate 600-sweep run.
    A repeated state still counts as an executed sweep when recording.
    """
    require(mode in ("MRT", "ZF") and kappa > 0 and power > 0, "setup")
    count, m = b.shape
    require(count > 0 and u.shape == (count, m, 2) and 0 < m < n, "dimensions")
    gain = b*power
    state = np.broadcast_to(lattice(n, aperture if pitch is None else pitch),
                            (count, n, 2)).copy()
    box = region(n, aperture) if half_sizes is None else np.asarray(half_sizes, float)
    require(box.shape==(2,) and np.isfinite(box).all(), "array half sizes")
    inspect_feasible(state, box)
    start = state.copy()
    stats = partial(bm.stats_mrt if mode == "MRT" else bm.stats_zf, K=kappa)
    ids = np.arange(count)
    stopped = np.zeros(count, int)
    change = np.zeros(count)
    terminal = np.zeros_like(state)
    actual = stats(state, None, u, gain)
    initial = actual.copy()
    result = np.empty_like(initial)
    previous = np.full(count, .01)
    lower = np.zeros_like(initial)
    monitor = np.zeros((count, 6))
    if record:
        trace = dict(positions=[start], actual=[initial], lower=[initial])
    else:
        trace = {}
    if m == 1:
        # With one user both objectives are invariant to the LoS phases.
        result[:] = initial
        lower[:] = initial
        terminal[:] = start
        change.fill(0.)
        if record:
            for seq in trace.values():
                seq.extend([seq[0]]*record)
        return dict(t=terminal, s=stopped, relative=change, initial=initial, value=result,
                    bound=lower, diagnostics=monitor, trace=trace)
    for sweep in range(1, CAP+1):
        prior = actual.copy()
        for antenna in range(n):
            step = stats(state, antenna, u, gain)
            if antenna:
                # An accepted minorant must bound the next objective.
                gap = step[0]-bound
                monitor[ids, 2] = np.minimum(monitor[ids, 2], gap)
                require(np.min(gap) >= -1e-8, "intermediate lower bound")
            else:
                require(np.max(abs(prior-step[0])) <= 1e-8, "coordinate objective")
            delta, inc, rare, err, primal = bm.solve_row(state, antenna, box, step, True)
            require(np.min(inc) >= -1e-10 and np.isfinite(delta).all(), "accepted step")
            state[:, antenna] += delta
            bound = step[0] + inc
            monitor[ids, 0] = np.maximum(monitor[ids, 0], err)
            monitor[ids, 1] = np.maximum(monitor[ids, 1], primal)
            monitor[ids, 3] += rare
            monitor[ids, 4] += 1
        actual = stats(state, None, u, gain)
        monitor[ids, 2] = np.minimum(monitor[ids, 2], actual-bound)
        monitor[ids, 5] = np.minimum(monitor[ids, 5], actual-prior)
        require(np.all(np.isfinite(actual)) and np.all(actual >= bound - 1e-8)
                and np.all(actual >= prior - 1e-8), "accepted design")
        inspect_feasible(state, box)
        if sweep <= record:
            trace["positions"].append(state.copy())
            trace["actual"].append(actual.copy())
            trace["lower"].append(bound.copy())
        rel = (bound-previous)/previous
        require(np.all(rel >= -1e-8), "decreasing minorant")
        hit = (stopped[ids] == 0) & (rel < STOP)
        where = ids[hit]
        stopped[where] = sweep
        change[where] = rel[hit]
        terminal[where] = state[hit]
        lower[where] = bound[hit]
        result[where] = actual[hit]
        previous = bound
        if sweep >= record:
            keep = stopped[ids] == 0
            if not keep.any():
                break
            if not np.all(keep):
                ids, state, u, gain, previous, actual = (
                    a[keep] for a in (ids, state, u, gain, previous, actual))
    else:
        raise RuntimeError(f"historical cap reached by {len(ids)} layouts")
    require(np.all(stopped > 0) and np.all(change < STOP), "first stop")
    return dict(t=terminal, s=stopped, relative=change, initial=initial, value=result,
                bound=lower, diagnostics=monitor, trace=trace)


def score(t, u, b, z, kappa, power, mode, root=None):
    h = channel(t, u, b, z, kappa, root)
    g, l, n, m = h.shape
    values, norm, leak = rx.mobile(h.reshape(-1, n, m), power, mode)
    wrong = np.max(abs(norm-power))
    require(np.isfinite(values).all() and wrong <= 1e-9, "power and score")
    if mode == "ZF":
        require(leak.max() < 1e-12, "ZF interference")
    return values.reshape(g, l), float(wrong), float(leak.max()) if mode == "ZF" else 0.


def pack_solution(res, u, b, z, kappa, power, mode):
    t = res["t"]
    score_, err, leak = score(t, u, b, z, kappa, power, mode)
    d = res["diagnostics"]
    return dict(positions=t.tolist(), mean=score_.mean(axis=1).tolist(),
                initial=res["initial"].tolist(), objective=res["value"].tolist(),
                bound=res["bound"].tolist(), first=res["s"].tolist(),
                relative=res["relative"].tolist(), power_error=err, leak=leak,
                diagnostics=dict(support_ratio=float(d[:, 0].max()),
                                 primal_ratio=float(d[:, 1].max()),
                                 lower_slack=float(d[:, 2].min()),
                                 fallback=int(d[:, 3].sum()),
                                 moves=int(d[:, 4].sum()),
                                 increase=float(d[:, 5].min())))


def fixed(u, b, z, n, kappa, power):
    """Paired half-wave baselines with explicit nonnegative powers.

    Compare identical power policies in two auxiliary columns. The legacy
    power problem without p>=0 is scored separately for diagnosis only.
    """
    t = lattice(n, .5)
    g, l, _, m = z.shape
    h = channel(t, u, b, z, kappa).reshape(-1, n, m)
    values = {}
    logs = {}
    for mode in ["MRT", "ZF"]:
        values["matched_"+mode] = rx.mobile(h, power, mode)[0]
    for mode in ["MRT", "OPT"]:
        v, audit = rx.fixed_qt(h, power, "FPA-"+mode)
        values[mode] = v
        logs[mode] = {k: x.item() if isinstance(x, np.generic) else x for k, x in audit.items()}
    values["ZF"] = rx.waterfill(h, power)
    cost = np.sum(np.abs(np.linalg.inv(np.linalg.qr(h, mode="r")))**2, axis=-1)
    raw = (power + cost.sum(axis=1, keepdims=True))/m - cost
    values["relaxed_ZF"] = np.log2(1+raw/cost).sum(axis=1)
    neg = np.sum(np.min(raw, axis=1) < -1e-12)
    require(all(np.all(np.isfinite(v)) for v in values.values()), "fixed rates")
    require(np.min(values["ZF"] - values["matched_ZF"]) >= -1e-10 and
            np.min(values["relaxed_ZF"] - values["ZF"]) >= -1e-9,
            "nonnegative allocation")
    return dict(mean={key: v.reshape(g, l).mean(axis=1).tolist() for key, v in values.items()},
                logs=logs, negative=int(neg), min_power=float(raw.min()))
