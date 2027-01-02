"""Check the influence of the phase cap at three and six hotspots.

The explicit experiment stays separate from the 240-step comparison. Only
draws outside the first-stage stop tolerance get more phase work. A restarted
trust radius of one is used on the retained angles at each new block.
"""
import argparse
import json

import numpy as np

from null_solver import (ROOT, METRICS, SCALES, PHASE_LIMIT, PHASE_TOL, ACTIVE_LIMIT,
                         ACTIVE_TOL, phase_for_metric, spaces, peak)
from instant_solver import run
from transfer import parameters, generate, limits
from trust_phase import solve
from report import POINTS, config, csv_text, decode, load, mean_se, require

CASES = (2, 5, 8, 11)
CAPS = (PHASE_LIMIT, 2*PHASE_LIMIT, 3*PHASE_LIMIT, 4*PHASE_LIMIT)


def extend(z, fields, weights, method, c):
    # Preserve original channel IDs and both original stop lists.
    ids = np.asarray(z["phase_failed"], dtype=int)
    result = dict(ids=ids.tolist(), updates=[], replay_error=0., replay_changed=0)
    if len(ids) == 0:
        return result
    h, g, b, t0, p = (a[ids] for a in fields)
    Q = weights[method][ids]

    def stage(ix, angles):
        H, G, B = h[ix]*c, g[ix]*c, b[ix]
        if method == "Original":
            return solve(H, G, B, angles, cap=PHASE_LIMIT, tol=PHASE_TOL)
        return phase_for_metric(H, G, B, angles, Q[ix])

    def beams(t):
        y = run(h, g, b, t, p, "Random", iterations=ACTIVE_LIMIT, tolerance=ACTIVE_TOL)
        require(peak(y["power"]-100.) < 1.e-7 and min(y["margin"]) >= -1.e-8, "beam constraints")
        return y

    all_ids = np.arange(len(ids))
    t, check = stage(all_ids, t0)
    q0 = beams(t)
    # Price refinement may terminate at a different iteration in a shorter batch.
    diff = q0["rates"].sum(axis=1)-np.array(z["raw"]["rate"])[ids]/10**8
    result["replay_error"] = peak(diff)
    result["replay_changed"] = int(sum(check["stopped"]))
    require(result["replay_error"] < 1.e-6 and result["replay_changed"] == 0,
            "cannot match retained starting points")
    pending = all_ids
    for cap in CAPS[1:]:
        if not len(pending):
            break
        a, check = stage(pending, t[pending])
        t[pending] = a
        pending = pending[~check["stopped"]]
        y = beams(t)
        result["updates"].append(dict(
            cap=cap, phase_failed=ids[pending].tolist(),
            active_failed=ids[~y["stopped"]].tolist(), steps=int(sum(check["steps"])),
            power_error=peak(y["power"]-100.), min_margin=float(min(y["margin"])),
            rate=np.rint(y["rates"].sum(axis=1)*10**8).astype(np.int64).tolist()))
    return result


def experiment(i, root=ROOT):
    require(i in CASES, "sensitivity setting")
    cfg = parameters(*POINTS[i])
    q = load(root, i)
    records = {}
    with limits(100., 10.**.3):
        fields, ids, admitted = generate(cfg, 1000)
        require(not admitted["excluded"] and np.array_equal(ids, np.arange(1000)), "admission")
        metrics, _ = spaces(fields[0], 16-cfg["user"])
        for scale, c in SCALES.items():
            for m in METRICS:
                tag = scale+"_"+m
                records[tag] = extend(q["results"][tag], fields, metrics, m, c)
    return dict(index=i, schemes=records)


def at_cap(x, rec, cap):
    original, _ = decode(x)
    y = original["rate"].copy()
    initial = rec["ids"]
    require(initial == x["phase_failed"] and rec["replay_error"] < 1.e-6 and
            not rec["replay_changed"], "replay controls")
    pending = set(initial)
    failed = set(x["active_failed"])
    count = 0
    for a, target in enumerate(CAPS[1:]):
        if target > cap or not pending:
            break
        q = rec["updates"][a]
        require(q["cap"] == target and set(q["phase_failed"]) <= pending and
                set(q["active_failed"]) <= set(initial), "continued statuses")
        require(q["power_error"] < 1.e-7 and q["min_margin"] >= -1.e-8, "continued constraints")
        count += q["steps"]
        for j, value in zip(initial, q["rate"], strict=True):
            require(value >= 0, "negative rate")
            y[j] = value / 10**8
        pending = set(q["phase_failed"])
        failed = (failed-set(initial)) | set(q["active_failed"])
    delta = [a-b for a,b in zip(y, original["rate"], strict=True)]
    d, e = mean_se(delta)
    return y, dict(n=1000, initial_pending=len(initial), extra_steps=count,
                   phase_pending=len(pending), share_pending=len(failed),
                   stops=1000-len(pending | failed), mean_rate=mean_se(y)[0],
                   change_from_240=d, change_se=e,
                   improved=sum(t > 1.e-7 for t in delta), declined=sum(t < -1.e-7 for t in delta),
                   replay_difference=rec["replay_error"])


def table(items, root=ROOT):
    rows = []
    require([t["index"] for t in items] == list(CASES), "sensitivity grid")
    for ref in items:
        i = ref["index"]
        obj = load(root, i)
        for scale in SCALES:
            for cap in CAPS:
                for m in METRICS:
                    tag = scale+"_"+m
                    y, info = at_cap(obj["results"][tag], ref["schemes"][tag], cap)
                    if m=="Original":
                        control = y
                    diff = [a-b for a,b in zip(y, control, strict=True)]
                    d, se = mean_se(diff)
                    rows.append(dict(config(i), scale=scale, cap=cap, metric=m,
                                     change_vs_original=d, paired_se=se, **info))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, choices=CASES)
    args = parser.parse_args()
    saved = json.loads((ROOT/"continued.json").read_bytes())
    if args.case is None:
        rows = table(saved)
        require((ROOT/"continued.csv").read_bytes()==csv_text(rows).encode("utf-8"), "continued table")
        print("Verified", len(rows), "rows")
    else:
        data = experiment(args.case)
        saved[CASES.index(args.case)] = data
        print(csv_text([r for r in table(saved) if r["case"]==args.case]), end="")
