"""One setting of the recovered MA experiment."""
from __future__ import annotations

import argparse
import json

import numpy as np

from channels import load_bank, population, require
from archive import historical, pack_solution, fixed
from metrics import converge
from plan import plan


def solve(key, bank, ids=None, modes=("MRT", "ZF"), include_fixed=True):
    params = plan()[key]
    n, m, k, p = (params[a] for a in ("n", "m", "kappa", "power"))
    ids = list(range(50)) if ids is None else list(ids)
    u, b, z = population(bank, n, m, ids)
    record = params["trace"]
    out = dict(key=key, setup=params, ids=ids)
    for mode in modes:
        state = historical(mode, n, u, b, k, p, params["aperture"],
                           params["pitch"], record=record)
        out[mode] = pack_solution(state, u, b, z, k, p, mode)
        if record:
            out[mode]["trace"] = converge(state, u, b, z, k, p, mode, params["spatial"])
    if params["fixed"] and include_fixed:
        out["fixed"] = fixed(u, b, z, n, k, p)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key", choices=sorted(plan()))
    parser.add_argument("--geometries", type=int, default=50)
    parser.add_argument("--output", type=str)
    args = parser.parse_args()
    require(2 <= args.geometries <= 50, "2 to 50 geometries")
    q = solve(args.key, load_bank(), range(args.geometries))
    print(q["setup"])
    for mode in ["MRT", "ZF"]:
        print(mode, np.mean(q[mode]["mean"]), q[mode]["diagnostics"])
    if "fixed" in q:
        print("fixed", {k: np.mean(x) for k, x in q["fixed"]["mean"].items()})
    if args.output:
        with open(args.output, "x", encoding="utf8") as f:
            json.dump(q, f, separators=(",", ":"), allow_nan=False)
