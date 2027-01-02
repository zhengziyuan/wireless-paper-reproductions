"""Investigate missed local angular and box cases, with no reference case list."""
import math

import active_box
import escape
from retune import TIE, accurate, pivots
from review_reception import csv_text
from scope import load, diagnostics, near, TOL, CHANGE
from fresh_inputs import changes, joined, key, need, ordered, read, save


def pending(prior):
    # As in inspect_angles.states, use the local candidate when admitted,
    # the earlier control if it won, and defer all imports to the other loop.
    decisions = {key(r): r for r in changes(prior)}
    for a, b, pair in zip(*joined(prior, "destination"), strict=True):
        change = decisions.get(key(pair))
        row, other, prefix = a, b, "before_"
        if change is not None:
            if change["kind"] != "receiving" or change["id"] != change["origin"]:
                continue
            near(float(change["utility"]), float(pair["after_utility"]), 1.e-10)
            row, other, prefix = b, None, "after_"
        if int(pair[prefix+"clear"]):
            continue
        x, state = load(row)
        d = diagnostics(x, state)
        for k in ("utility", "nmse", "rate", "side", "overlap"):
            near(d[k], float(pair[prefix+k]))
        yield row, x, state, d, other


def confirm(initial, final, box):
    records = []
    for a, b in zip(initial, final, strict=True):
        need(key(a) == key(b) and a["source"] == b["source"], "unchanged draw")
        x, s = load(a)
        _, t = load(b)
        start, end = diagnostics(x, s), diagnostics(x, t)
        old = max(pivots(x, s, start)[1].values())
        new = max(pivots(x, t, end)[1].values())
        gain = end["utility"] - start["utility"]
        path = b["path"]
        limit = active_box.STEPS if box else escape.PASSES
        need(1 <= len(path) <= limit and all(k["gain"] >= -TIE for k in path),
             "angular steps")
        near(path[-1]["side"], end["side"])
        near(path[-1]["probe"], new)
        near(gain, math.fsum(p["gain"] for p in path), 1.e-10)
        near(gain, end["rate"]-start["rate"]-x.rho*(end["nmse"]-start["nmse"]), 1.e-9)
        if box:
            near(start["side"], a["path"][-1]["side"])
            near(old, a["path"][-1]["probe"])
        precise = None
        if box or (gain <= TIE and a["state"] != b["state"]):
            precise = float(accurate(x, t)-accurate(x, s))
            near(gain, precise, 1.e-8)
            need(precise >= 0. and (gain > TIE or a["state"] == b["state"] or precise > 0.),
                 "decimal check on normalized controls")
        clear = end["side"] <= TOL and new <= CHANGE
        need(clear or path[-1]["chosen"] == "incoming" or len(path) == limit, "stop")
        records.append(dict(id=b["id"], seed=b["seed"], box=int(box), passes=len(path),
                            initial_side=start["side"], initial_probe=old, side=end["side"],
                            probe=new, clear=int(clear), gain=gain, precise=precise))
    return records


def run(args, out, prior, local):
    old, new = [], []
    for entry in pending(prior):
        old.append(entry[0])
        new.append(escape.solve(*entry))
    need(old, "no local boundary queue in this run")
    save(out, "incumbents.json", ordered(old))
    save(out, "states.json", ordered(new))
    angular = confirm(old, read(out/"states.json"), False)
    box_cases = list(active_box.unresolved(out))
    need([key(q) for q in box_cases] == [key(r) for r in angular if not r["clear"]],
         "box population")
    save(out, "box.json", ordered(active_box.run(out)))
    box = confirm(box_cases, read(out/"box.json"), True)
    save(out, "angular.csv", csv_text(angular + box))
    return dict(solved=len(new), after_angles=sum(a["clear"] for a in angular),
                box=len(box), after_box=sum(a["clear"] for a in box),
                unresolved=sum(1-a["clear"] for a in box),
                steps=sum(a["passes"] for a in angular+box),
                changed=sum(int(a["gain"] > 1.e-7) for a in angular+box))
