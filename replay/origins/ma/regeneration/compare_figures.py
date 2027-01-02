"""Post-computation checks for a completed run, separate from regeneration."""
from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parent
TOL = 1e-6
CATEGORICAL = set(("figure panel curve x x_unit calculation n mode D method sets shapes "
                   "ordered_arrays coarse_changes same_strict translated inverted other "
                   "deployment_changes").split())
MATLAB = set(("same_strict translated inverted other deployment_changes "
              "strict_fresh_change max_cross_score").split())
FAMILIES = (("convergence", (3, 4)), ("power", (5, 6)), ("factor", (7, 8)),
            ("area", (9, 10)), ("users", (11, 12)), ("spatial", (13, 14, 15, 16)),
            ("position", (17, 18)))


def read(p):
    return json.loads(Path(p).read_bytes())


def digest(p):
    return sha256(Path(p).read_bytes()).hexdigest()


def data(p):
    with Path(p).open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def verify(ok, message):
    if not ok:
        raise ValueError(message)


def compare_table(fresh, reference, matlab):
    a, b = data(fresh), data(reference)
    verify(len(a) == len(b) and a, f"row count {fresh.name}")
    errors = {}
    missing, count = 0, 0
    for i, (row, target) in enumerate(zip(a, b, strict=True), 2):
        verify(list(row) == list(target), f"headers {fresh.name}")
        for key, cell in row.items():
            name = f"{fresh.name}, line {i}, {key}"
            if not matlab and key in MATLAB:
                verify(cell == "", f"unavailable lane needs blank cells {name}")
                missing += 1
            elif key in CATEGORICAL or target[key] == "":
                verify(cell == target[key], f"label or diagnostic mismatch {name}")
            else:
                error = abs(float(cell)-float(target[key]))
                verify(math.isfinite(error), f"invalid statistic {name}")
                errors[key] = max(error, errors.get(key, 0.))
                count += 1
    maximum = max(errors.values())
    return dict(rows=len(a), numeric=count, omitted_matlab=missing, max_abs=maximum,
                within_tolerance=maximum <= TOL, exact_bytes=digest(fresh) == digest(reference))


def compare_svg(fresh, reference):
    root = ElementTree.parse(fresh).getroot()
    verify(root.tag.split("}")[-1] == "svg", f"not an SVG {fresh.name}")
    return dict(exact_bytes=digest(fresh) == digest(reference))


def check_outputs(root, run, reference=REFERENCE):
    selected = set(run["figures"])
    verify(selected, "use --figures or --pilot for a chart comparison")
    tables, graphics = {}, []

    def check(base):
        csv_file = base+".csv"
        tables[csv_file] = compare_table(root/csv_file, reference/csv_file, run["matlab"])

    for f in sorted(selected):
        if f < 19:
            check(f"curves/fig{f:02d}")
        else:
            check(f"fullgrid/fig{f}")
            graphics.append(f"fullgrid/fig{f}.svg")
    for name, group in FAMILIES:
        if set(group).issubset(selected):
            graphics.append(f"plots/{name}.svg")
    if run["ordering"] and {19, 20}.issubset(selected):
        check("fullgrid/ordering")
        graphics.append("fullgrid/ordering.svg")
    return dict(tables=tables, charts={k: compare_svg(root/k, reference/k) for k in graphics})


def check_pilot(root, reference=REFERENCE):
    """Additional primary values for the pilot, beyond the two full charts."""
    selected = {}

    def put(f, panel, label, x, r):
        key = (f, panel, label, float(x))
        verify(key not in selected, "duplicate pilot row")
        if isinstance(r, list):
            verify(len(r) == 50, "pilot layouts")
            value = statistics.mean(r), statistics.stdev(r)/math.sqrt(len(r))
        else:
            value = r["mean"], r["se"]
        selected[key] = value

    points = {
        "p-100-30": ((5, 6, 30), (7, 6, 20), (11, 6, 5)),
        "p-6-30": ((6, 6, 30), (12, 6, 5)),
        "m-8-100-3": ((11, 8, 3),),
        "k-4-40": ((8, 4, 20),),
    }
    for name, addresses in points.items():
        def point(folder):
            return read(root/folder/(name+".json"))
        source = point("results")
        mobile = point("refined")
        for label in ("MRT", "ZF"):
            remaining = {i for i, ok in enumerate(mobile[label]["passed"]) if not ok}
            for record in point("second")+point("contacts"):
                if record["certified"] and record["mode"] == label:
                    i = record["layout"]
                    remaining.remove(i)
                    mobile[label]["mean"][i] = record["rate"]
            verify(not remaining, "missing contact certificate")
        for f, n, x in addresses:
            for mode in ("MRT", "ZF"):
                put(f, n, "MA-"+mode, x, mobile[mode]["mean"])
            put(f, n, "FPA-ZF", x, source["fixed"]["mean"]["ZF"])
            if f in (11, 12):
                put(f, n, "FPA-MRT", x, point("loading")["fixed"]["mean"])
            else:
                for mode in ("MRT", "OPT"):
                    put(f, n, "FPA-"+mode, x, point("retained")[mode]["mean"])
    for n, name in ((4, "k-4-40"), (6, "p-100-30")):
        case = read(root/"results"/(name+".json"))
        actuator = next(q for q in read(root/"drift.json")["rows"] if q["key"] == name)
        for mode in ("MRT", "ZF"):
            put(17, n, mode, 0., case[mode]["mean"])
            for row in read(root/"errors"/f"n{n}-01.json"):
                put(17, n, mode, row["user"], row[mode]["user"])
            for row in actuator[mode]["rows"]:
                verify(row["guarded"]["violation"][0] == 0, "actuator feasibility")
                put(18, n, mode, row["antenna_error"], row["guarded"]["antenna"])
    maximum, total = 0., 0
    for f in sorted({key[0] for key in selected}):
        for r in data(reference/"curves"/f"fig{f:02d}.csv"):
            key = f, int(r["panel"]), r["curve"], float(r["x"])
            if key in selected:
                mean, se = selected.pop(key)
                maximum = max(maximum, abs(mean-float(r["value"])), abs(se-float(r["se"])))
                total += 2
    verify(not selected, "missing primary pilot rows")
    scores = read(root/"fullgrid"/"pilot.json")
    for n in (4, 6):
        table = data(reference/"fullgrid"/f"fig{17+n//2}.csv")
        for mode, row in scores[str(n)].items():
            item = next(q for q in table if q["mode"] == mode and int(q["D"]) == 4)
            for label in ("stat", "original", "fresh"):
                for key, suffix in (("mean", ""), ("se", "_se")):
                    error = abs(row[label][key]-float(item[label+suffix]))
                    verify(math.isfinite(error), "finite grid score")
                    maximum = max(maximum, error)
                    total += 1
    return dict(numeric=total, max_abs=maximum, within_tolerance=maximum <= TOL)


def compare(root, reference=REFERENCE):
    root = Path(root)
    run = read(root/"complete.json")
    for name, file_hash in run["outputs"].items():
        verify(digest(root/name) == file_hash, f"modified output {name}")
    result = check_outputs(root, run, reference)
    if run["pilot"]:
        result["extra_pilot"] = check_pilot(root, reference)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    result = compare(args.directory)
    print(json.dumps(result, indent=2))
    verify(all(r["within_tolerance"] for r in result["tables"].values()) and
           result.get("extra_pilot", {}).get("within_tolerance", True), "numeric tolerance")
