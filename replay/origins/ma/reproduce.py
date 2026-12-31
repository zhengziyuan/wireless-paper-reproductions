"""Rebuild one slot using the recovered population and auditable settings."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from channels import load_bank, population, require, channel, lattice, as_pair
from plan import plan
from historical import solve
from qtransform import legacy_mrt
from quad_beam import full_qt
from improve import compare, benchmark


def fixed_qt(bank, cfg, ids, joint=True):
    n, m, k, p = [cfg[s] for s in ("n", "m", "kappa", "power")]
    u, b, z = population(bank, n, m, ids)
    g = len(ids)
    h = channel(lattice(n, .5), u, b, z, k).reshape(-1, n, m)
    low, realized, allocation, notes = legacy_mrt(h, p)
    d = dict(key="power", log=notes, lower=low.reshape(g, 10).mean(axis=1).tolist(),
             mean=realized.reshape(g, 10).mean(axis=1).tolist(), power=allocation.tolist())
    result = dict(qt=d)
    if joint:
        w, value, rate, info = full_qt(h, p)
        result["joint"] = dict(log=info, lower=value.reshape(g, 10).mean(axis=1).tolist(),
                               mean=rate.reshape(g, 10).mean(axis=1).tolist(),
                               witness=as_pair(w[:10]))
    return result


def run(bank, key, extended=False):
    cfg = plan()[key]
    source = solve(key, bank)
    result = dict(historical=source)
    if cfg["fixed"]:
        controls = fixed_qt(bank, cfg, list(range(50)), joint=key.startswith(("p-", "k-")))
        source["qt"] = controls["qt"]
        source["qt"]["key"] = key
        if "joint" in controls:
            result["joint"] = controls["joint"]
            result["joint"]["key"] = key
    if extended:
        result["refined"] = compare(source, bank)
        if cfg["fixed"]:
            fixed, arrays = benchmark(source, bank)
            fixed["witness"] = {name: as_pair(w[:10]) for name, w in arrays.items()}
            result["strong_fixed"] = fixed
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key", choices=sorted(plan()))
    parser.add_argument("--extended", action="store_true",
                        help="also run joint position refinements and applicable fixed controls")
    parser.add_argument("--output", type=Path,
                        help="write a new JSON file, never overwrite a retained record")
    args = parser.parse_args()
    data = run(load_bank(), args.key, args.extended)
    h = data["historical"]
    print(args.key, h["setup"])
    for mode in ("MRT","ZF"):
        print("MA-"+mode, np.mean(h[mode]["mean"]))
    if "fixed" in h:
        fixed = h["fixed"]["mean"]
        print("FPA-MRT", np.mean(h["qt"]["mean"]))
        print("FPA-ZF", np.mean(fixed["ZF"]))
        print("ZF relaxation", np.mean(fixed["relaxed_ZF"]))
        print("Negative allocations on", h["fixed"]["negative"], "draws")
    if "joint" in data:
        print("Full fixed QT", np.mean(data["joint"]["mean"]))
    if "refined" in data:
        for mode in ("MRT", "ZF"):
            print("Refined", mode, np.mean(data["refined"][mode]["mean"]))
    if "strong_fixed" in data:
        for mode in ("MRT", "OPT"):
            print("Stronger FPA-"+mode, np.mean(data["strong_fixed"][mode]["mean"]))
    if args.output:
        with args.output.open("x", encoding="utf8") as stream:
            json.dump(data, stream, separators=(",", ":"), allow_nan=False)
            stream.write("\n")
