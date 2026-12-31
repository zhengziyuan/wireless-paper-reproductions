"""Position-error checks with a precommitted array and bounded actuator noise."""
from __future__ import annotations

import numpy as np

from channels import load_bank, population, require
from archive import region, inspect_feasible, score
from accelerate import optimize
from improve import tiled, settings, summarize
from metrics import interval

MAX_JITTER = .05


def displacement(n, count):
    """Common unit displacements at all amplitudes and for both schemes."""
    rng = np.random.default_rng([241005912, 17, n])
    return (rng.uniform(-1., 1., size=(count, n-1, 3)),
            rng.uniform(-1., 1., size=(count, n, 2)))


def moved_users(u, b, z, unit, scale):
    # X sign is immaterial for the archived two-direction projection.
    x = np.sqrt(np.maximum(0., 1-(u*u).sum(axis=2)))
    direction = np.concatenate((x[:, :, None], u), axis=2)
    radius = (1e7/b)**(1/2.8)
    actual = radius[:, :, None]*direction + scale*unit
    r = np.linalg.norm(actual, axis=2)
    direction = actual/r[:, :, None]
    v = np.stack((direction[:, :, 1], abs(direction[:, :, 2])), axis=2)
    g = 1e7*r**-2.8
    field = z*np.sqrt(g[:, None, None, :]/b[:, None, None, :])
    return v, g, field


def violations(t, box):
    i, j = np.triu_indices(t.shape[1], 1)
    gaps = np.linalg.norm(t[:, i]-t[:, j], axis=2).min(axis=1)
    wall = (box-abs(t)).min(axis=(1, 2))
    mask = (gaps < .5-1e-8)|(wall < -1e-8)
    return [int(mask.sum()), float(gaps.min()), float(wall.min())]


def run(source, design, bank):
    n, m, k, p, a = settings(source)
    require(n == m+1 and k == 100 and a == 2. and p == 1., "position test setup")
    box = region(n, a)
    u, b, z = population(bank, n, m, range(50))
    unit, jitter = displacement(n, len(b))
    gap = .5+2*np.sqrt(2)*MAX_JITTER
    out = dict(key=source["key"])
    for mode in ("MRT", "ZF"):
        nominal = np.asarray(design[mode]["positions"])
        safe = optimize(mode, n, u, b, k, p, a,
                        dict(spread=tiled(n, 2.), compact=tiled(n, gap)),
                        distance=gap, inset=MAX_JITTER)
        inspect_feasible(safe["t"], box-MAX_JITTER, gap, 1e-8)
        rows = []
        for index in range(51):
            user_m = index/50
            shift = index/1000
            moved = moved_users(u, b, z, unit, user_m)
            row = dict(index=index, user_error=user_m, antenna_error=shift)
            for label, t in [("nominal", nominal), ("guarded", safe["t"])]:
                x = t+shift*jitter
                drift = score(t, *moved, k, p, mode)[0].mean(axis=1)
                actual = score(x, u, b, z, k, p, mode)[0].mean(axis=1)
                violation = violations(x, box)
                if label == "guarded":
                    require(violation[0] == 0, "worst-case margin")
                if index == 0:
                    require(np.max(abs(drift-actual)) < 1e-8, "zero error invariant")
                row[label] = dict(user=interval(drift), antenna=interval(actual), violation=violation)
            rows.append(row)
        out[mode] = dict(positions=safe["t"].tolist(), objective=safe["objective"].tolist(),
                         summary=summarize(safe), rows=rows)
    return out


if __name__ == "__main__":
    from recheck import read_key
    from channels import HERE
    import json
    for key in ("p-100-30", "k-4-40"):
        src = read_key(key)
        des = json.loads((HERE/"refined"/f"{key}.json").read_bytes())
        r = run(src, des, load_bank())
        for mode in ("MRT", "ZF"):
            print(key, mode, r[mode]["rows"][-1])
