"""Inspect the published two-timescale MA settings. Standard library, no solver.

Every sweep on an iterative axis is listed in one x_values field. Other axes
use one row per panel and abscissa. Check the complete archive before filtering.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parents[1] / "replay"
PAPER = "two-timescale-ma"
FIGURES = range(3, 21)
BEAMS = ("MRT", "ZF")
TRACES = (3, 4, 13, 14, 15, 16)
PANELS = ("convergence", "power", "factor", "area", "users",
          "spatial", "spatial", "position")
UNITS = ("sweep", "dBm", "dB", "wavelengths", "users",
         "sweep", "sweep", "metres", "sites_per_axis")
COLUMNS = (
    "paper figure panel_kind panel x_name x_unit x_values x_count setting_key "
    "N M kappa_linear power_W A_lambda xmin_lambda xmax_lambda ymin_lambda ymax_lambda "
    "dmin_lambda boundary_reserve_lambda command_dmin_lambda start_pitches_lambda "
    "fixed_pitch_lambda layout_count stored_draws_per_layout fresh_draws_per_layout "
    "slow_policy ma_beams fixed_beams scoring input_record config table chart"
).split()


def need(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        yield from csv.DictReader(file)


def check_provenance(replay, ma):
    """Check the recorded source/input identities without importing any of them."""
    audit = read(ma / "regeneration/verification.json")
    model = audit["inputs"]
    need((model["direction"], model["layouts"], model["paired_draws"]) ==
         ("folded", 50, 10), "geometry or sample protocol")
    codes = audit["validation"]["source_sha256"]
    need(len(codes) == 48, "clean regeneration file count")
    for name, expected in codes.items():
        path = (replay / name).resolve()
        need(path.is_relative_to(replay) and name.startswith(("origins/ma/", "strict/")),
             f"unexpected model path {name}")
        data = path.read_bytes().replace(b"\r\n", b"\n")
        need(hashlib.sha256(data).hexdigest() == expected, f"frozen model changed: {name}")
    for name in ("geometry.json", "fields-00.json", "fields-25.json"):
        need(codes[f"origins/ma/inputs/{name}"] == model["inputs"][name], name)
    geometry = read(ma / "inputs/geometry.json")
    need(geometry["kind"] == "simulated-tts-ma" and len(geometry["folded"]) == 100,
         "geometry population")
    for start in (0, 25):
        block = read(ma / f"inputs/fields-{start:02d}.json")
        need(block["first"] == start, "field order")
        for side in ("real", "imag"):
            layouts = block[side]
            need(len(layouts) == 25 and all(len(g) == 10 for g in layouts)
                 and all(len(z) == 8 and all(len(row) == 7 for row in z)
                         for g in layouts for z in g), "field dimensions")
    return audit


def axis(f):
    """Explicit plotting contract, checked against table rows and saved setups."""
    if f <= 4:
        return "kappa_linear", "sweep", {k: range(1, 601) for k in (6, 100)}
    if f <= 6:
        return "N", "power", {6: range(9, 34, 3)}
    if f <= 8:
        return "N", "kappa", {6 if f == 7 else 4: range(-20, 31, 5)}
    if f <= 10:
        return "kappa_linear", "A", {k: [j/10 for j in range(5, 14)] for k in (6, 100)}
    if f <= 12:
        return "N", "M", {n: range(1, n) for n in (6, 8)}
    if f <= 16:
        return "kappa_dB", "sweep", {k: range(1, 601) for k in (5, 10, 15)}
    if f <= 18:
        divisor = 50 if f == 17 else 1000
        label = "user_axis_bound" if f == 17 else "actuator_axis_bound"
        return "N", label, {n: [i/divisor for i in range(51)] for n in (6, 4)}
    return "N", "D", ({4: range(3, 19)} if f == 19 else {6: range(3, 13)})


def setup(f, group, x):
    """Return the plan key and independent cross-check of the physical settings."""
    p, a = 1., 2.
    if f <= 4:
        n, m, k = 6, 5, group
        key = f"p-{k}-30"
    elif f <= 6:
        n, m, k, p = 6, 5, 100 if f == 5 else 6, 10**((x-30)/10)
        key = f"p-{k}-{x}"
    elif f <= 8:
        n, m, k = group, group-1, 10**(x/10)
        key = "p-100-30" if (n, x) == (6, 20) else f"k-{n}-{x+20}"
    elif f <= 10:
        n, k, a = 6 if f == 9 else 4, group, x
        m = n-1
        key = f"a-{n}-{k}-{round(x*10)}"
    elif f <= 12:
        n, m, k = group, x, 100 if f == 11 else 6
        key = f"p-{k}-30" if (n, m) == (6, 5) else f"m-{n}-{k}-{m}"
    elif f <= 16:
        n, m, k = 8 if f < 15 else 6, 5, 10**(group/10)
        key = f"s-8-{group}" if n == 8 else f"k-6-{group+20}"
    elif f <= 18:
        n, m, k = group, group-1, 100
        key = {6: "p-100-30", 4: "k-4-40"}[n]
    else:
        return "", dict(n=group, m=group-1, kappa=100, power=1, aperture="")
    spatial = key.startswith("s-") or key in {"k-6-25", "k-6-30", "k-6-35"}
    trace = 600 if spatial or key in {"p-100-30", "p-6-30"} else 0
    return key, dict(n=n, m=m, kappa=k, power=p, aperture=a, pitch=a,
                     trace=trace, spatial=spatial, fixed=key.startswith(("p-", "k-", "m-")))


def policies(f):
    if f <= 4:
        return {"MC": "iid_log_rate", "minorant": "last_subproblem",
                "statistical": "updated_design_objective"}
    if f <= 12:
        names = {"MA-"+beam: "joint_and_checked_contacts" for beam in BEAMS}
        if f not in (9, 10):
            names["FPA-MRT"] = "instantaneous_feasible_candidates"
            names["FPA-ZF"] = "nonnegative_water_filling"
            if f <= 8:
                names["FPA-OPT"] = "instantaneous_feasible_candidates"
        return names
    if f <= 16:
        return dict.fromkeys(("iid", "bessel", "sinc"), "all_ten_logs")
    if f <= 18:
        return dict.fromkeys(BEAMS, "design_from_noisy_location" if f == 17
                             else "worst_case_actuator_reserve")
    return dict.fromkeys(BEAMS, "complete_grid")


def unit(f):
    return "wavelengths" if f == 18 else UNITS[(f-3)//2]


def paths(f):
    if f <= 18:
        return f"curves/fig{f:02d}.csv", f"plots/{PANELS[(f-3)//2]}.svg"
    return f"fullgrid/fig{f}.csv", f"fullgrid/fig{f}.svg"


def points(ma, f, audit):
    table, chart = paths(f)
    need((ma / chart).is_file() and audit["charts"][chart]["exact_bytes"], chart)
    expected = policies(f)
    data = {}
    count = 0
    for line, row in enumerate(records(ma / table), 2):
        where = f"{table}:{line}"
        need(int(row["figure"]) == f, where)
        if f <= 18:
            panel, x, label = int(row["panel"]), Decimal(row["x"]), row["curve"]
            need(row["x_unit"] == unit(f) and row["calculation"] == expected.get(label), where)
            need(math.isfinite(float(row["value"])), where)
            se = row["se"]
            if label in ("minorant", "statistical"):
                need(se == "", where)
            else:
                need(math.isfinite(float(se)) and float(se) >= 0, where)
        else:
            panel, x, label = int(row["n"]), Decimal(row["D"]), row["mode"]
            need(label in expected and int(row["sets"]) >= int(row["shapes"]) > 0, where)
            for name in ("stat", "original", "fresh"):
                need(math.isfinite(float(row[name])) and 0 <= float(row[name+"_se"]) < math.inf, where)
        group = data.setdefault((panel, x), {})
        need(label not in group, f"duplicate curve: {where}")
        group[label] = row
        count += 1
    info = audit["tables"][table]
    need(info["within_tolerance"] and count == info["rows"], table)
    need(all(r.keys() == expected.keys() for r in data.values()), f"missing curves: {table}")
    return data, count


def check_base(ma, key, spec, known):
    if key not in known:
        result = read(ma / f"results/{key}.json")
        need(result["key"] == key and result["ids"] == list(range(50)), key)
        known[key] = result["setup"]
        for beam in BEAMS:
            need(len(result[beam]["mean"]) == 50, key)
            if spec["trace"]:
                tr = result[beam]["trace"]
                need(len(tr["curves"]["iid"]["mean"]) == 601, key)
                need(tr["samples"] == 601*50*10*(3 if spec["spatial"] else 1), key)
    cfg = known[key]
    need(cfg.keys() == spec.keys(), f"fields: {key}")
    for name, value in spec.items():
        other = cfg[name]
        ok = (math.isclose(value, other, rel_tol=1e-14) if name in ("power", "kappa")
              else value == other)
        need(ok, f"{key}: {name} expected {value}, got {other}")
    return cfg


def compare_errors(ma, f, n, group):
    """Index archived measurement commands and guarded actuator results."""
    if f == 17:
        entries = [r for first in range(1, 51, 10)
                   for r in read(ma / f"errors/n{n}-{first:02d}.json")]
        need([q["index"] for q in entries] == list(range(1, 51)), "measurement index")
        for item in entries:
            x = item["user"]
            need(x == item["index"]/50, "user error units")
            for beam in BEAMS:
                point = group[n, Decimal(str(x))][beam]
                need(len(item[beam]["commands"]) == 50 and
                     float(point["value"]) == item[beam]["user"]["mean"], "user error mean")
    else:
        key, _ = setup(f, n, 0)
        design, = [r for r in read(ma / "drift.json")["rows"] if r["key"] == key]
        for beam in BEAMS:
            rows = design[beam]["rows"]
            need([r["index"] for r in rows] == list(range(51)), "actuator index")
            for item in rows:
                x, safe = item["antenna_error"], item["guarded"]
                need(x == item["index"]/1000 and safe["violation"][0] == 0, "actuator reserve")
                point = group[n, Decimal(str(x))][beam]
                need(float(point["value"]) == safe["antenna"]["mean"], "guarded mean")


def compare_grid(ma, n, d, rows):
    metadata = read(ma / f"fullgrid/sets-{n}-{d:02d}.json")
    rates = read(ma / f"fullgrid/rates-{n}-{d:02d}.json")
    for obj in (metadata, rates):
        need((obj["n"], obj["d"]) == (n, d), "grid setting")
    need(metadata["layouts"] == 50 and [i["layout"] for i in metadata["rows"]] ==
         list(range(50)), "layout count and order")
    for mode, row in rows.items():
        need(int(row["sets"]) == metadata["total"] and int(row["shapes"]) == metadata["shapes"],
             f"grid counts: N={n}, D={d}, {mode}")
        for name in ("grid", "sorted_prior"):
            saved = rates[mode]["methods"][name]
            need(all(len(saved[score]) == 50 for score in ("stat", "original", "fresh")),
                 f"grid scores: N={n}, D={d}, {mode}")


def describe(f, group, values, kind, axis_name, key, cfg):
    n, m, a = cfg["n"], cfg["m"], cfg["aperture"]
    beams = ("MRT" if f % 2 else "ZF") if f in TRACES else "MRT|ZF"
    fixed = "|".join(c for c in policies(f) if c.startswith("FPA-"))
    if f >= 19:
        box = (-1.6, 1.6, -1.6, 1.6 if n == 4 else 2.4)
        starts = "1.6|0.5"
    else:
        width = round(n*a/4, 8)
        box = (-width, width, -a, a)
        starts = str(a)
        if 5 <= f <= 12 and a != 0.5:
            starts += "|0.5"
    cmd_min = 0.5
    config = "plan.py"
    detail = f"results/{key}.json"
    scoring = "iid"
    if f in TRACES:
        slow = "sequential_trace"
        scoring = "iid|minorant|statistical" if f < 5 else "iid|bessel|sinc"
    elif f <= 12:
        slow = "joint_checked"
    elif f == 17:
        slow = "observed_first_stop"
        config = "measurement.py"
        i = round(values[0]*50)
        if i:
            detail = f"errors/n{n}-{1+10*((i-1)//10):02d}.json"
    elif f == 18:
        slow = "joint_guarded"
        config, detail = "sensitivity.py", "drift.json"
        cmd_min = 0.5 + 2*math.sqrt(2)*0.05
        starts = "2|" + str(cmd_min)
    else:
        slow = "full_grid"
        scoring = "original|fresh"
        config = "fullgrid/fullgrid_search.py"
        detail = f"fullgrid/sets-{n}-{values[0]:02d}.json"
    data, chart = paths(f)
    cells = [
        PAPER, f, kind, group, axis_name, unit(f), "|".join(map(str, values)), len(values), key,
        n, m, cfg["kappa"], cfg["power"], a, *box, 0.5, 0.05 if f == 18 else 0, cmd_min,
        starts, 0.5 if fixed else "", 50, 10, 1000 if f >= 19 else 0,
        slow, beams, fixed, scoring, detail, config, data, chart,
    ]
    return dict(zip(COLUMNS, map(str, cells), strict=True))


def collect(replay: Path):
    replay = Path(replay).resolve()
    ma = replay / "origins/ma"
    audit = check_provenance(replay, ma)
    rows, known = [], {}
    totals = {"table_rows": 0, "axis_points": 0, "grids": 0}
    for f in FIGURES:
        data, size = points(ma, f, audit)
        totals["table_rows"] += size
        totals["axis_points"] += len(data)
        kind, axis_name, panels = axis(f)
        need(data.keys() == {(g, Decimal(str(x))) for g, xs in panels.items() for x in xs},
             f"axis or panel mismatch: figure {f}")
        for group, ticks in panels.items():
            if f in (17, 18):
                compare_errors(ma, f, group, data)
            batches = [ticks] if f in TRACES else [[x] for x in ticks]
            for values in batches:
                key, cfg = setup(f, group, values[0])
                if key:
                    cfg = check_base(ma, key, cfg, known)
                else:
                    d = values[0]
                    compare_grid(ma, group, d, data[group, Decimal(d)])
                    totals["grids"] += 1
                rows.append(describe(f, group, values, kind, axis_name, key, cfg))
    need(len(known) == audit["settings"] == 100 and totals["grids"] == audit["grids"] == 26,
         "shared setting count")
    return rows, dict(figures=len(FIGURES), settings=len(rows), base_keys=len(known), **totals)


def verify_rows(expected, actual):
    need(len(actual) == len(expected), "different number of parameter rows")
    for i, (a, b) in enumerate(zip(expected, actual), 2):
        need(list(b) == COLUMNS, f"settings.csv:{i} column mismatch")
        for key in COLUMNS:
            need(a[key] == b[key], f"settings.csv:{i} {key}: expected {a[key]}, got {b[key]}")


def check(replay: Path = DEFAULT):
    """Re-read numerical metadata and compare every cell of the public index."""
    expected, totals = collect(replay)
    verify_rows(expected, list(records(HERE / "settings.csv")))
    return totals


def lookup(rows, *, figure=None, panel=None, x=None, key=None):
    """Select archived settings. Decimal equality accepts equivalent decimal spellings."""
    for item in rows:
        if figure is not None and int(item["figure"]) != figure:
            continue
        if panel is not None and int(item["panel"]) != panel:
            continue
        if key is not None and item["setting_key"] != key:
            continue
        if x is not None and Decimal(str(x)) not in map(Decimal, item["x_values"].split("|")):
            continue
        yield item


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, default=DEFAULT)
    parser.add_argument("--export", type=Path, help="write a new CSV without overwriting any file")
    parser.add_argument("--figure", type=int, choices=FIGURES)
    parser.add_argument("--panel", type=int)
    parser.add_argument("--x", type=Decimal)
    parser.add_argument("--key")
    args = parser.parse_args()
    keys = dict(figure=args.figure, panel=args.panel, x=args.x, key=args.key)
    filtering = any(v is not None for v in keys.values())
    if args.export is not None:
        if filtering:
            parser.error("--export writes all settings; omit lookup options")
        rows, totals = collect(args.replay)
        with args.export.open("x", newline="", encoding="utf-8") as stream:
            out = csv.DictWriter(stream, fieldnames=COLUMNS, lineterminator="\n")
            out.writeheader()
            out.writerows(rows)
        verify_rows(rows, list(records(args.export)))
    else:
        totals = check(args.replay)
    print(json.dumps(totals))
    if filtering:
        selected = list(lookup(records(HERE / "settings.csv"), **keys))
        if not selected:
            parser.error("no such setting")
        for row in selected:
            if int(row["x_count"]) > 1:
                row["x_values"] = "1..600"
            print(json.dumps(row))


if __name__ == "__main__":
    main()
