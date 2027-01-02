"""Figures 19 and 20 from grid geometry, with optional fresh MATLAB operands."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

MA = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(MA), str(MA/"fullgrid")]
from fullgrid_search import MODES, LAYOUTS, divisions, orbits, relation, search
from fullgrid_rates import grid_points, baseline, rates, refresh
from fullgrid_report import csv_text, values
from fullgrid_plot import grid_plot, ordering, parse
from channels import require
from grids import compute as local, sites
from continuous import compute as sequence
from finite import ordered
from metrics import interval

COLUMNS = ("stat", "original", "fresh")


def enumerate_rows(n, d, kernel, fields=None, first=0, last=LAYOUTS):
    """Freeze the full-search winners using geometry only, before scoring."""
    require(d in divisions(n) and 0 <= first < last <= LAYOUTS, "grid selection")
    width = 4 if fields is None else 2
    rows = []
    for start in range(first, last, width):
        batch = list(range(start, min(start+width, last)))
        candidates, _ = search(n, d, batch, kernel, fields)
        rows.extend(candidates)
    require([r["layout"] for r in rows] == list(range(first, last)), "grid coverage")
    return rows


def designs(n, d, mode, rows, comparison, order):
    """Deploy the ordered sets. Keep the 10-draw selection study separate."""
    grid = sites(n, d)
    selected = {}

    def add(label, index):
        selected[label] = grid_points(grid, index, n, d)

    for tag, name in (("python", "grid"), ("matlab", "native")):
        if tag == "matlab" and tag not in rows[0]:
            continue
        chosen = [q[tag][mode]["chosen"] for q in rows]
        require(all(v == sorted(set(v)) for v in chosen), "canonical deployment")
        add(name, chosen)
        if "matlab" in rows[0]:
            add("frozen" if tag == "python" else "frozen_native",
                [q[tag][mode]["strict"] for q in rows])
    prior = comparison[mode]["rows"][d-3]
    require(prior["D"] == d and prior["exact"] == (d <= 4), "local comparator")
    add("prior", prior["index"])
    add("sorted_prior", np.sort(prior["index"], axis=1))
    if d == 3 and order is not None:
        trials = [q[mode]["index"] for q in order["layouts"]]
        require(np.array_equal(prior["index"], [q[0] for q in trials]) and
                np.array_equal(prior["index"], np.sort([q[1] for q in trials], axis=1)),
                "permutations of the same unordered solution")
        add("permuted", [q[1] for q in trials])
        add("oracle", [q[2] for q in trials])
    return selected


def column(case, mode, matrix, n, d, rows, comparison):
    """One fullgrid/figXX.csv row. Empty diagnostics mean no MATLAB lane."""
    x = matrix["grid"]
    target = np.array([r["python"][mode]["maximum"] for r in rows])
    require(max(abs(x[0]-target)) < 1e-8, "deployed objective")
    prior = comparison[mode]["rows"][d-3]
    require(min(x[0]-matrix["prior"][0]) >= -1e-8, "full versus local search")
    require(max(abs(matrix["prior"][1]-prior["mean"])) < 1e-7 and
            max(abs(matrix["prior"][0]-prior["objective"])) < 1e-7 and
            max(abs(matrix["prior"][0]-matrix["sorted_prior"][0])) < 1e-8,
            "matched grid controls")
    out = dict(figure=17+n//2, n=n, mode=mode, D=d,
               sets=rows[0]["total"], shapes=rows[0]["shapes"])
    for k, vector in zip(COLUMNS, x, strict=True):
        stat = interval(vector)
        out[k], out[k+"_se"] = stat["mean"], stat["se"]
    out["conditional_se"] = case[mode]["methods"]["grid"]["conditional_se"]
    for label in ("source", "refined", "fixed", "wide", "prior", "sorted_prior"):
        for name, vector in zip(COLUMNS, matrix[label], strict=True):
            out[label+"_"+name] = float(vector.mean())
    cross = "matlab" in rows[0]
    how = [relation(r["python"][mode]["strict"], r["matlab"][mode]["strict"], d)
           for r in rows] if cross else []
    for name in ("same", "translated", "inverted", "other"):
        out["same_strict" if name == "same" else name] = how.count(name) if cross else None
    out["deployment_changes"] = (sum(q["python"][mode]["chosen"] != q["matlab"][mode]["chosen"]
                                     for q in rows) if cross else None)
    out["coarse_changes"] = (sum(q["python"][mode]["chosen"] != ix
                             for q, ix in zip(rows, prior["index"], strict=True)) if d <= 4 else None)
    out["strict_fresh_change"] = out["max_cross_score"] = None
    if cross:
        out["strict_fresh_change"] = float(max(abs(matrix["frozen"][2]-matrix["frozen_native"][2])))
        out["max_cross_score"] = float(max(abs(x[0]-matrix["native"][0])))
        require(out["max_cross_score"] < 1e-8, "independent grid coefficients")
    return out


def ordering_rows(mode, n, order, matrix):
    rows = []
    for i, label in enumerate(("prior", "permuted", "oracle")):
        x = matrix[label]
        for j, name in ((1, "train"), (2, "validation")):
            reference = [q[mode][name][i] for q in order["layouts"]]
            require(max(abs(x[j]-reference)) < 1e-7, "order experiment replay")
        item = dict(figure=17+n//2, n=n, mode=mode, D=3, method=label, ordered_arrays=order["count"])
        for j, name in enumerate(COLUMNS):
            item[name] = float(x[j].mean())
            stat = interval(x[j]-matrix["prior"][j])
            item[name+"_effect"] = stat["mean"]
            item[name+"_paired_se"] = stat["se"]
        rows.append(item)
    return rows


def score_grid(n, packets, bank, history, include_order=False):
    """Build both continuous controls and the matched prior grid in this run."""
    require(sorted(packets) == list(divisions(n)), "all resolutions")
    comparison = local(n, bank)
    experiment = ordered(comparison, bank, range(LAYOUTS), 1000) if include_order else None
    state = refresh(n)
    table, order_rows, checked = [], [], {}
    for mode in MODES:
        control = baseline(n, mode, comparison, history)
        page = {mode: rates(control, n, mode, state)[0]}
        controls = {k: values(page, mode, k) for k in control}
        for key, record in (("source", history), ("refined", comparison)):
            require(max(abs(controls[key][1]-record[mode]["mean"])) < 1e-7, "continuous baseline")
        objectives = {}
        checks = [page[mode]["check"]]
        for d in divisions(n):
            rows = packets[d]
            require([(r["n"], r["d"], r["layout"]) for r in rows] ==
                    [(n, d, i) for i in range(LAYOUTS)] and
                    len({(r["total"], r["shapes"], "matlab" in r) for r in rows}) == 1,
                    "one complete resolution")
            selected = designs(n, d, mode, rows, comparison, experiment)
            case = {mode: rates(selected, n, mode, state)[0]}
            checks.append(case[mode]["check"])
            matrix = {**controls, **{k: values(case, mode, k) for k in selected}}
            table.append(column(case, mode, matrix, n, d, rows, comparison))
            objectives[d] = matrix["grid"][0]
            for coarse in range(3, d):
                if (d-1) % (coarse-1) == 0:
                    require(min(objectives[d]-objectives[coarse]) >= -1e-8, "nested grid optimum")
            if d == 3 and include_order:
                order_rows.extend(ordering_rows(mode, n, experiment, matrix))
        checked[mode] = checks
    return dict(rows=table, ordering=order_rows, checks=checked)


def grid_tables(scores):
    result = {}
    controls = []
    for n in sorted(scores):
        name = "fig"+str(17+n//2)
        data = csv_text(scores[n]["rows"])
        result[name+".csv"] = data
        result[name+".svg"] = grid_plot(parse(data))
        controls.extend(scores[n]["ordering"])
    if controls:
        sheet = csv_text(controls)
        result["ordering.csv"] = sheet
        if len(scores) == 2:
            result["ordering.svg"] = ordering(parse(sheet))
    return result


def pilot_scores(n, rows):
    """Score a freshly enumerated 4×4 grid before committing to the full sweep."""
    state = refresh(n)
    result = {}
    for mode in MODES:
        ids = [item["python"][mode]["chosen"] for item in rows]
        terminal = grid_points(sites(n, 4), ids, n, 4)
        data = rates({"grid": terminal}, n, mode, state)[0]["methods"]["grid"]
        require(max(abs(np.subtract(data["stat"], [item["python"][mode]["maximum"]
                                                    for item in rows]))) < 1e-8, "pilot score")
        result[mode] = {k: interval(data[k]) for k in COLUMNS}
    return result
