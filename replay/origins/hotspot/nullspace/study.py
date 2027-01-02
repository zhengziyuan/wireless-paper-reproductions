"""Run a matched null-space experiment without any figure inputs."""
import argparse
import json
from pathlib import Path
import time

import numpy as np

from null_solver import (ROOT, METRICS, SCALES, PHASE_LIMIT, ACTIVE_LIMIT,
                         PHASE_TOL, ACTIVE_TOL, spaces, policy, probe)
from transfer import grid, parameters, generate, limits, describe
from channel import need

POINTS = grid()[:35]
DRAWS = 1000
DIGITS = 8
MOMENTS = ("rate", "overlap", "spill")


def ids(mask):
    return np.flatnonzero(mask).tolist()


def summarize(z, phase, values, physical, derivative):
    active = z["stopped"]
    angles = phase["stopped"]
    accepted = active & angles
    state = []
    for i in (0, min(17, len(active)-1)):
        state.append(dict(index=i, theta=z["theta"][i].tolist(), share=z["weights"][i].tolist(),
                          active_gap=float(z["gap"][i]), norm=float(phase["raw"][i]),
                          curvature=float(phase["curvature"][i]),
                          **{k: float(v[i]) for k, v in values.items()}))
    return dict(
        raw={k: np.rint(v*10**DIGITS).astype(np.int64).tolist() for k, v in values.items()},
        stops=int(sum(accepted)), active_failed=ids(~active), phase_failed=ids(~angles),
        active_blocked=ids(z["blocked"]), phase_blocked=ids(phase["blocked"]),
        active_steps=float(z["steps"].mean()), angle_steps=float(phase["steps"].mean()),
        max_gap=float(max(z["gap"])), max_norm=float(max(phase["raw"])),
        max_curvature=float(max(phase["curvature"])), min_margin=float(min(z["margin"])),
        error=physical, derivatives=derivative, witnesses=state)


def study(index, draws=DRAWS, clock=None):
    need(0 <= index < len(POINTS) and 2 <= draws <= DRAWS, "experiment range")
    panel, i = POINTS[index]
    cfg = parameters(panel, i)
    info = describe(cfg)
    need(info["watts"] == 100. and info["cells"] == 25, "physical input")
    answer = dict(index=index, panel=panel, argument=i, n=draws, description=info, digits=DIGITS,
                  phase_limit=PHASE_LIMIT, active_limit=ACTIVE_LIMIT, phase_tolerance=PHASE_TOL,
                  active_tolerance=ACTIVE_TOL, results={})
    with limits(info["watts"], info["threshold"]):
        (H, G, R, theta, base), rows, gate = generate(cfg, draws)
        need(not gate["excluded"] and np.array_equal(rows, np.arange(draws)), "paired admissions")
        weights, answer["geometry"] = spaces(H, 16-cfg["user"])
        take = np.array([0, min(17, draws-1)])
        for name, c in SCALES.items():
            for category in METRICS:
                start = time.perf_counter()
                check = probe(H[take]*c, G[take]*c, R[take], theta[take], weights[category][take])
                z, phase, scores, err = policy(H, G, R, theta, base, weights, category, c)
                tag = name + "_" + category
                answer["results"][tag] = summarize(z, phase, scores, err, check)
                if clock is not None:
                    clock[tag] = time.perf_counter() - start
    return answer


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=range(35), default=3)
    parser.add_argument("--draws", type=int, default=DRAWS)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    rec = study(args.case, args.draws)
    print(rec["panel"], rec["argument"], "n", rec["n"])
    for name, q in rec["results"].items():
        print(name, {k: np.mean(v)/10**DIGITS for k, v in q["raw"].items()}, "stops", q["stops"])
    if args.output:
        with args.output.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(rec, f, allow_nan=False, separators=(",", ":"))
            f.write("\n")
