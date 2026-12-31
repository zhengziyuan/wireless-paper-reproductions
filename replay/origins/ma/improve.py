"""New paired controls on the same simulated layouts.

Evaluation uses only statistics available to the corresponding method.
Historical and strengthened fixed-array baselines stay separate.
"""
from __future__ import annotations
import json

import numpy as np

from channels import require, lattice, load_bank, population, channel
from archive import score, region, inspect_feasible
from accelerate import optimize, Criterion, Geometry, PRIMAL, DUAL
from metrics import interval
from fast_fixed import suite


def tiled(n, pitch, count=50):
    return np.broadcast_to(lattice(n, pitch), (count, n, 2)).copy()


def settings(source):
    cfg = source["setup"]
    return tuple(cfg[k] for k in ("n", "m", "kappa", "power", "aperture"))


def summarize(result):
    audit = result["audit"]
    names = list(audit[0]["runs"])
    rows = []
    for name in names:
        chosen = np.array([r["selected"] == name for r in audit])
        c = [r["runs"][name] for r in audit]
        worst = max(max(r["gradient"], r["comp"]) for r in c)
        misses = [dict(layout=i, **log) for i, log in enumerate(c)
                  if not log["stationarity"] or log["status"]]
        rows.append(dict(start=name, selected=int(chosen.sum()), missed=misses,
                         rejects=int(sum(not r["used"] for r in c)),
                         steps=sum(r["steps"] for r in c), calls=sum(r["calls"] for r in c),
                         caps=sum(r["limit"] for r in c),
                         longest=max(r["steps"] for r in c), residual=worst,
                         status=[r["status"] for r in c],
                         objective=[r["objective"] for r in c],
                         first=[r["initial"] for r in c],
                         stationarity=[r["stationarity"] for r in c]))
    return dict(starts=rows, selected=[r["selected"] for r in audit],
                passed=[r["stationarity"] for r in audit],
                residual=[r["worst_residual"] for r in audit])


def optimize_points(source, mode, u, b):
    n, m, kappa, power, aperture = settings(source)
    pitch = source["setup"]["pitch"]
    starts = dict(warm=np.array(source[mode]["positions"]), spread=tiled(n, pitch))
    if pitch != .5:
        starts["compact"] = tiled(n, .5)
    return optimize(mode, n, u, b, kappa, power, aperture, starts)


def compare(source, bank, reuse=None):
    """At each point refine the archived solution and two deterministic starts."""
    n, m, kappa, power, aperture = settings(source)
    u, b, z = population(bank, n, m, range(50))
    out = dict(key=source["key"], setup=source["setup"])
    for mode in ("MRT", "ZF"):
        result = optimize_points(source, mode, u, b) if reuse is None else reuse[mode]
        t = result["t"]
        final = result["objective"]
        original = np.array(source[mode]["objective"])
        require(np.all(final >= original-1e-8), "retention of initial criterion")
        v, norm, leak = score(t, u, b, z, kappa, power, mode)
        start = tiled(n, source["setup"]["pitch"])
        fixed = tiled(n, .5)
        initial = score(start, u, b, z, kappa, power, mode)[0]
        control = score(fixed, u, b, z, kappa, power, mode)[0]
        old = np.asarray(source[mode]["mean"])
        mean = v.mean(axis=1)
        info = summarize(result)
        out[mode] = dict(objective=final.tolist(), positions=t.tolist(), mean=mean.tolist(),
                         initial=initial.mean(axis=1).tolist(), fixed=control.mean(axis=1).tolist(),
                         power_error=norm, leak=leak, **info,
                         gain=interval(mean-old), criterion_gain=interval(final-original),
                         over_initial=interval((v-initial).mean(axis=1)),
                         over_fixed=interval((v-control).mean(axis=1)))
    return out


def benchmark(source, bank):
    n, m, kappa, power, aperture = settings(source)
    u, b, z = population(bank, n, m, range(50))
    hf = channel(lattice(n, .5), u, b, z, kappa).reshape(-1, n, m)
    out = dict(key=source["key"], setup=source["setup"])
    beams = {}
    for mode, kind in [("MRT", "mrt"), ("OPT", "full")]:
        w, rates, logs = suite(hf, power, kind, beams.get("MRT"))
        beams[mode] = w
        avg = rates.reshape(50, 10).mean(axis=1)
        if kind == "full":
            require(np.min(avg-out["MRT"]["mean"])>=-1e-7 and
                    np.min(avg-source["fixed"]["mean"]["ZF"])>=-1e-7,
                    "joint fixed control dominates both feasible starts")
        out[mode] = dict(mean=avg.tolist(), matched_difference=interval(
                         avg-source["fixed"]["mean"][mode]), checks=logs)
    return out, beams


def independent(source, bank, ids, convention, draws):
    """Additional blind evaluation. Every array is set before fresh scoring."""
    n, m, kappa, power, aperture = settings(source)
    u, b, z = population(bank, n, m, ids, convention=convention, fresh=draws)
    out = dict(ids=list(ids), convention=convention, draws=draws)
    for mode in ("MRT", "ZF"):
        pitch = source["setup"]["pitch"]
        wide, small = [tiled(n, p, len(ids)) for p in (pitch, .5)]
        search = optimize(mode, n, u, b, kappa, power, aperture,
                          dict(spread=wide, compact=small))
        v, norm, leak = score(search["t"], u, b, z, kappa, power, mode)
        fixed = score(small, u, b, z, kappa, power, mode)[0]
        initial = score(wide, u, b, z, kappa, power, mode)[0]
        info = summarize(search)
        out[mode] = dict(positions=search["t"].tolist(),
                         objective=search["objective"].tolist(),
                         mean=v.mean(axis=1).tolist(), fixed=fixed.mean(axis=1).tolist(),
                         initial=initial.mean(axis=1).tolist(), **info,
                         over_fixed=interval((v-fixed).mean(axis=1)),
                         over_initial=interval((v-initial).mean(axis=1)),
                         power_error=norm, leak=leak)
    return out


if __name__ == "__main__":
    import argparse
    from recheck import read_key
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key")
    parser.add_argument("--held-out", action="store_true")
    parser.add_argument("--strong-fixed", action="store_true")
    a = parser.parse_args()
    source, bank = read_key(a.key), load_bank()
    if a.held_out:
        for convention in ["folded", "xy"]:
            q = independent(source, bank, range(50, 100), convention, 1000)
            print(convention, {mode: q[mode]["over_fixed"] for mode in ("MRT", "ZF")})
    elif a.strong_fixed:
        q = benchmark(source, bank)[0]
        print({mode: np.mean(q[mode]["mean"]) for mode in ("MRT", "OPT")})
    else:
        q = compare(source, bank)
        for mode in ("MRT", "ZF"):
            print(mode, np.mean(q[mode]["mean"]), q[mode]["gain"])
