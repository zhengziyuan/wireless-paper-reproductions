"""Semantic comparison of fresh and archived products. Never loaded by start.py."""
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

import start
from start import stamp, digest, need, ROUTINES

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
UPSTREAM = HERE.parent/"independent"/"validation.json"
LABELS = {p+"-"+str(i)+".svg" for p in ("received", "rounds") for i in (14, 15, 16)}


def read(path):
    return json.loads(path.read_bytes())


def csv_rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def sources():
    """Return the shared model signature and the individual entry signatures."""
    base, wrappers = {}, {}
    for step, module in ROUTINES.items():
        src = start.inventory(step)
        for key, path in src.items():
            if key.stem == module:
                wrappers[step] = {key.as_posix(): digest(path)}
            elif key.as_posix() not in base:
                raw = path.read_bytes()
                if key == start.COLD["TITLE_FILE"]:
                    raw = start.COLD["run_source"](raw).replace(
                        start.COLD["RUN_TITLE"], start.COLD["PUBLIC_TITLE"])
                base[key.as_posix()] = hashlib.sha256(raw).hexdigest()
    need(set(wrappers) == set(ROUTINES), "runners")
    return base, wrappers


def ledger(folders):
    """Check a complete DAG of stage receipts, independent of partition cuts."""
    roots = {}
    base, workers = sources()
    for folder in folders:
        folder = Path(folder).resolve()
        receipt = folder/"stage.json"
        row = read(receipt)
        phase = row["stage"]
        need(row["schema"] == 1 and phase in ROUTINES and row["reads"]["excluded_probe"],
             "unverified stage")
        need(row["base"] == stamp(base) and row["inventory"] == base and
             row["worker"] == workers[phase] and row["runner"] == digest(HERE/"start.py"),
             "source changed")
        data = folder/"data"
        expected = row["outputs"]
        paths = {p.relative_to(data).as_posix(): p for p in data.rglob("*") if p.is_file()}
        need(paths.keys() == expected.keys() and all(
            digest(start.check_path(p, data)) == expected[name] for name, p in paths.items()),
            "output changed in "+phase)
        roots.setdefault(phase, []).append((folder, row, digest(receipt)))
    need(set(roots) == set(ROUTINES), "provide all eight stages")
    screen = roots["screen"][0]
    for phase, nodes in roots.items():
        if phase in ("additional", "destination"):
            nodes.sort(key=lambda item: item[1]["result"]["first"])
            cursor = 0
            for _, info, _ in nodes:
                q = info["result"]
                need(q["first"] == cursor < q["stop"], "interval")
                cursor = q["stop"]
            need(cursor == screen[1]["result"][phase], "incomplete trigger coverage")
        else:
            need(len(nodes) == 1, "one output for "+phase)
        for _, info, _ in nodes:
            parents = {k: sorted(p[2] for p in roots[k]) for k in start.PREREQUISITES[phase]}
            need(info["prior"] == parents and info["screen"] == (screen[2] if parents else None),
                 "mixed predecessor runs")
            if phase == "physical":
                need(info["joint"] == screen[1]["joint"], "different local bank")
    return roots


def index(roots=None):
    """One logical file may consist of many interval pieces; join in row order."""
    cold = roots is not None
    r = ROOT/"receiving"
    e = ROOT/"extension"
    mapping = {}

    def allfiles(phase, pattern, reference, filename=None):
        paths = ([p for folder, _, _ in roots[phase] for p in sorted((folder/"data").glob(pattern))]
                 if cold else sorted(reference[0].glob(reference[1])))
        need(paths and all(p.is_file() and not p.is_symlink() for p in paths), phase+"/"+pattern)
        if filename is not None:
            mapping[phase+"/"+filename] = paths
            return
        for p in paths:
            anchor = roots[phase][0][0]/"data" if cold else reference[0]
            name = phase+"/"+p.relative_to(anchor).as_posix()
            need(name not in mapping, "duplicate "+name)
            mapping[name] = [p]

    for name, folder in (("selection.csv", ROOT), ("run.json", ROOT.parent/"isac")):
        allfiles("screen", name, (folder, name))
    allfiles("screen", "selected/draws-*.csv", (ROOT/"selected/results", "draws-*.csv"),
             "selected.csv")
    allfiles("screen", "starts/group-*.json", (r, "starts/group-*.json"), "starts.json")
    allfiles("screen", "extension/scope.json", (ROOT, "extension/scope.json"))
    allfiles("screen", "extension/states/before-*.json", (e, "states/before-*.json"), "before.json")
    allfiles("additional", "solutions-*.json", (e, "states/after-*.json"), "solutions.json")
    allfiles("additional", "pairs.csv", (e, "pairs.csv"), "pairs.csv")
    allfiles("destination", "solutions-*.json", (r, "results/group-*.json"), "solutions.json")
    for name in ("pairs", "contacts"):
        allfiles("destination", name+".csv", (r/"checks", name+"-*.csv"), name+".csv")
    for name in ("states.json", "box.json"):
        allfiles("corners", name, (r/"corners", name))
    for phase, folder in (("exchange", r), ("rounds", r/"rounds"), ("merge", r/"final")):
        patterns = ["summary.csv", "assessment.json", "coordinates.csv", "charts/*.svg"]
        if phase == "exchange":
            patterns += ["exchange/*.csv", "exchange/signals-*.json"]
        else:
            patterns += ["round-*/trial-*.json", "round-*/statistics.json", "round-*/*.csv"]
            patterns += (["main.csv", "rounds.csv"] if phase == "rounds" else ["increment.csv"])
            if (roots[phase][0][0]/"data" if cold else folder).joinpath("remaining.csv").exists():
                patterns.append("remaining.csv")
        for pattern in patterns:
            allfiles(phase, pattern, (folder, pattern))
    if cold:
        # These auxiliary files have no one-to-one reference. They still have
        # a recorded hash. C checks its states directly. P replays final controls.
        generated = {folder/"data"/k for group in roots.values() for folder, row, _ in group
                     for k in row["outputs"]}
        auxiliary = {roots[phase][0][0]/"data"/name for phase, name in
                     [("corners", "incumbents.json"), ("corners", "angular.csv"),
                      ("physical", "classification.json"), ("physical", "physics.csv")]}
        actual = [file for files in mapping.values() for file in files]
        need(len(actual) == len(set(actual)) and set(actual) == generated-auxiliary,
             "unaccounted output")
    return mapping


def combine(label, paths):
    if label.endswith(".csv"):
        header, records = None, []
        for f in paths:
            with f.open(encoding="utf8", newline="") as stream:
                table = csv.reader(stream)
                first = next(table)
                if header is None:
                    header = first
                need(header == first, "same columns")
                records.extend(table)
        need(all(len(r) == len(header) for r in records), "row length")
        return [header, records]
    if label.endswith(".json"):
        return read(paths[0]) if len(paths) == 1 else [v for f in paths for v in read(f)]
    need(len(paths) == 1 and label.endswith(".svg"), "one chart")
    path = paths[0]
    svg = path.read_text(encoding="utf8")
    if path.name in LABELS:
        old, new = (start.COLD[k].decode() for k in ("RUN_TITLE", "PUBLIC_TITLE"))
        need(svg.count(old)+svg.count(new) == 1, "unique angle label")
        svg = svg.replace(old, new)
    return svg


def fingerprint(mapping, other=None):
    """Coordinates and complete histories must agree, including CSV precision."""
    hashes, facts, mismatch = {}, {}, []
    if other is not None:
        need(mapping.keys() == other.keys(), "different artifact lists")
    for label, paths in sorted(mapping.items()):
        phase = label.split("/")[0]
        obj = combine(label, paths)
        hashes[label] = stamp(obj)
        c = facts.setdefault(phase, Counter())
        c["products"] += 1
        if label.endswith(".svg"):
            c["charts"] += 1
        elif label.endswith(".csv"):
            c["csv_rows"] += len(obj[1])
        elif isinstance(obj, list):
            c["json_records"] += len(obj)
        if other is not None and hashes[label] != stamp(combine(label, other[label])):
            mismatch.append(label)
    return dict(signature=stamp(hashes), counts={k: dict(v) for k, v in facts.items()},
                differences=mismatch)


def axes(plan, summary, coordinates, measured=None):
    """Validate settings, both axes, all six mean/SE columns, and plot multiplicity."""
    panels = {"power0": (2, 4, 6), "power2": (3, 5, 7), "array": (8, 9, 10),
              "users": (11, 12, 13), "range": (14, 15, 16), "weights": (17,)}
    mapping = {}
    for name, coord, mode, i in plan["axes"]:
        if name not in panels or (name == "weights" and mode.endswith("+None")):
            continue
        figures = panels[name]
        quantities = ["rate"] if name == "weights" else ["utility", "rate", "nmse"]
        for order, quantity in enumerate(quantities):
            token = (figures[order], name, float(coord), mode)
            need(token not in mapping, "unique figure assignment")
            mapping[token] = (i, quantity)
    need(len(summary) == 390 and len(coordinates) == len(mapping), "figure and setting size")
    seen, errors = set(), []
    for row in coordinates:
        chart, name = int(row["figure"]), row["axis"]
        coord = float(row["coordinate"])
        i, k = mapping.pop((chart, name, coord, row["scheme"]))
        seen.add(i)
        s = summary[i]
        need(i == int(row["id"]) == int(s["id"]) and row["quantity"] == k and
             int(row["channels"]) == 100 and float(row["rho"]) == plan["settings"][i][5],
             "point identity")
        for field in ("rate", "nmse", "utility", "rate_se", "nmse_se", "utility_se"):
            need(row[field] == s["final_"+field], "point versus summary")
            if measured is not None:
                need(int(measured[i]["id"]) == i, "fresh setting")
                errors.append(abs(float(row[field])-float(measured[i][field])))
        x, sx = (float(row["nmse"]), float(row["nmse_se"])) if name == "weights" else (coord, 0.)
        need((float(row["x"]), float(row["x_se"])) == (x, sx)
             and row["y"] == row[k] and row["y_se"] == row[k+"_se"], "abscissa or ordinate")
    need(not mapping and max(errors, default=0.) < 1.e-8, "all plot assignments")
    return dict(points=len(coordinates), settings=len(seen), checked_cells=len(errors),
                max_physical_delta=max(errors, default=0.))
