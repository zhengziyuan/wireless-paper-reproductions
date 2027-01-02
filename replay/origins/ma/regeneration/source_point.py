"""Fresh physical curves for Figures 3–18. This module accepts no saved designs."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from archive import inspect_feasible, region, rx
from channels import channel, lattice, population, require
from contacts import postprocess
from curvature import verify
from fast_fixed import improve, start, suite
from historical import solve
from improve import compare
from measurement import experiment
from plan import axes, plan
from qtransform import legacy_mrt
from quad_beam import full_qt
from retain_fixed import physical, select, summarize
from sensitivity import run as guarded
from user_policy import evaluate

MODES = ("MRT", "ZF")
NOMINAL = {4: "k-4-40", 6: "p-100-30"}


def keys(figures):
    """Each distinct physical setting once, regardless of shared figure slots."""
    chosen = {}
    for number in sorted(figures):
        if 3 <= number <= 16:
            for line in axes(number).values():
                for _, key in line:
                    chosen[key] = None
        if number in (17, 18):
            chosen.update(dict.fromkeys(NOMINAL.values()))
    return list(chosen)


def fixed_cases(key, bank, source):
    """Compute the instantaneous controls from the same 500 channels.

    Store only the means, choices and diagnostics needed by the main panels.
    No prior beams, allocation powers or comparison rates are arguments.
    """
    cfg = source["setup"]
    n, m, k, p = (cfg[i] for i in ("n", "m", "kappa", "power"))
    u, b, z = population(bank, n, m, range(50))
    h = channel(lattice(n, .5), u, b, z, k).reshape(500, n, m)
    zf = rx.waterfill(h, p)
    source["fixed"] = dict(mean={"ZF": summarize(zf).tolist()})
    _, rate, amplitude, log = legacy_mrt(h, p)
    support, fresh, checks = suite(h, p, "mrt")
    out = {"search": {"amplitude": log, "support": checks}}
    if key.startswith("m-") or key in ("p-6-30", "p-100-30"):
        require(p == 1., "user loading power")
        more = (abs(support)**2).sum(axis=1)
        x, y = evaluate(h, amplitude), evaluate(h, more)
        use = y >= x
        selected = evaluate(h, np.where(use[:, None], more, amplitude))
        require(max(abs(x-rate)) < 1e-8 and max(abs(y-fresh)) < 1e-8 and
                max(abs(selected-np.maximum(x, y))) < 1e-8, "MRT per-realization policy")
        out["loading"] = dict(fixed=dict(mean=summarize(selected).tolist(),
                                         support_count=int(use.sum())))
    if key.startswith(("p-", "k-")):
        qt_mrt = h / np.linalg.norm(h, axis=1, keepdims=True) * np.sqrt(amplitude)[:, None]
        opt, _, opt_log = suite(h, p, "full", support)
        qt, _, full_rates, full_log = full_qt(h, p)
        v_wf = np.sqrt(p)*start(np.sqrt(p)*h, "water")
        w, _, done, seeded_log = improve(np.sqrt(p)*h, "power", "full", qt)
        w *= np.sqrt(p)
        seeded_log["converged"] = int(done.sum())
        out["search"].update(full=opt_log, qt=full_log, seeded=seeded_log)
        for beam, reference in ((qt_mrt, rate), (support, fresh), (qt, full_rates), (v_wf, zf)):
            require(max(abs(physical(h, beam, p)-reference)) < 1e-7, "fixed beam replay")
        selected, tight = select(h, p, dict(support=support, amplitude=qt_mrt))
        joint, _ = select(h, p, dict(multistart=opt, joint_QT=qt, QT_seeded=w, MRT=tight, ZF=v_wf))
        out["retained"] = {k: {f: row[f] for f in ("mean", "counts", "selected", "order")}
                           for k, row in (("MRT", selected), ("OPT", joint))}
        if "loading" in out:
            require(max(abs(np.subtract(out["loading"]["fixed"]["mean"], selected["mean"]))) < 1e-7,
                    "shared fixed policy")
    return out


def polish(fresh, bank):
    """Certify the selected positions in this run without inserting a fallback."""
    second = verify(fresh, bank)
    extra = []
    for row in second:
        if not row["certified"]:
            require(row["mode"] == "MRT", "unresolved ZF point")
            result = postprocess(fresh, row, bank)
            require(result["certified"], "contact search did not certify a position")
            extra.append(result)
    ok = [row for row in second if row["certified"]] + extra
    missing = {(mode, i) for mode in MODES for i, passed in enumerate(fresh[mode]["passed"])
               if not passed}
    require(len(ok) == len(missing) and
            {(row["mode"], row["layout"]) for row in ok} == missing,
            "one new certificate per missed position")
    cfg = fresh["setup"]
    box = region(cfg["n"], cfg["aperture"])
    for mode in MODES:
        final = np.array(fresh[mode]["positions"])
        for row in ok:
            if row["mode"] == mode:
                final[row["layout"]] = row["variable"]
        inspect_feasible(final, box, eps=1e-8)
    return {"second": second, "contacts": extra}


def point(key, bank):
    """Run the coordinate iteration before the joint solver, even at shared points."""
    require(key in keys(range(3, 19)), "setting is outside the primary figures")
    source = solve(key, bank, include_fixed=False)
    out = {"results": source}
    if not key.startswith("s-"):
        fresh = compare(source, bank)
        out["refined"] = fresh
        out.update(polish(fresh, bank))
    if plan()[key]["fixed"]:
        out.update(fixed_cases(key, bank, source))
    return out


def changes(rows):
    chosen = {}
    for key, data in rows.items():
        for kind in ("second", "contacts"):
            for row in data.get(kind, []):
                require(row["key"] == key, "point identity")
                if row["certified"]:
                    target = chosen.setdefault((key, row["mode"]), {})
                    i = row["layout"]
                    require(i not in target, "unique certificate")
                    target[i] = row
    return chosen


def position_scan(data, bank, indices):
    """Return the Figure 17 measurement experiment, with a separate actuator control."""
    source = data["results"]
    require(source["key"] in NOMINAL.values(), "measurement anchor")
    result = experiment(source, bank, list(indices))
    # Keep geometry summaries, first-stop counters and constraint diagnostics.
    # A time-indexed log of all 10,000 user-error perturbation commands is optional.
    for row in result:
        for mode in MODES:
            for label in ("commands", "objective"):
                del row[mode][label]
    return result


def actuator(data, bank):
    """Solve the reserve design from the two specified pitches for Figure 18."""
    return guarded(data["results"], data["refined"], bank)
