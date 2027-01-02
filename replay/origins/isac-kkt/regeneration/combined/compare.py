"""Post-computation comparison. Run only after obtaining all eight stage receipts."""
import argparse
import csv
import hashlib
import io
import statistics
import json
import platform
from pathlib import Path

import start
from catalog import (axes, csv_rows, digest, fingerprint, HERE, index, ledger,
                     need, read, sources, stamp, UPSTREAM)
from walk import replay


def release_link():
    """Connect the upstream run by its model and independent check record."""
    previous = read(UPSTREAM)
    original = {}
    for key, p in start.COLD["files"]().items():
        raw = p.read_bytes()
        if key == start.COLD["TITLE_FILE"]:
            raw = start.COLD["run_source"](raw)
        original[key.as_posix()] = hashlib.sha256(raw).hexdigest()
    need(original == previous["model"], "upstream sources differ from isolated study")
    return dict(signature=stamp(previous), seconds=previous["resources"]["elapsed_seconds"],
                software=previous["software"], model_inputs=len(original))


def continuation(plan, snapshots):
    """Continue the earlier six-setting table with paired, draw-wise differences."""
    prior = UPSTREAM.with_name("stages-30dbm.csv")
    need(digest(prior) == read(UPSTREAM)["stage_table_sha256"], "upstream stage table")
    selected = {int(r["id"]): r for r in csv_rows(prior) if r["stage"] == "selected"}
    schemes = {i: mode for axis, x, mode, i in plan["axes"] if axis == "power2" and x == 30}
    need(set(schemes) == set(selected) == set(range(42, 48)), "30 dBm settings")
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(selected[42]), lineterminator="\n")
    writer.writeheader()
    errors = []
    for i, reference in selected.items():
        need(reference["scheme"] == schemes[i] and int(reference["draws"]) == 100,
             "upstream design and draw count")
        for name in ("selected", "exchange", "rounds", "merge"):
            q = snapshots[name][i]
            r = dict(id=i, scheme=schemes[i], stage=name, draws=len(q))
            for k in ("utility", "rate", "nmse"):
                series = [float(z[k]) for z in q]
                r[k] = statistics.fmean(series)
                r[k+"_se"] = statistics.stdev(series)/10.
            if name == "selected":
                errors.extend(abs(r[k]-float(reference[k])) for k in
                              ("utility", "rate", "nmse", "utility_se", "rate_se", "nmse_se"))
            else:
                gains = [float(y["utility"])-float(x["utility"])
                         for x, y in zip(before, q, strict=True)]
                r.update(gain=statistics.fmean(gains), gain_se=statistics.stdev(gains)/10.)
                writer.writerow(r)
            before = q
    raw = buf.getvalue().encode("utf8")
    need(max(errors) < 1.e-8, "inconsistent 30 dBm starting point")
    return raw, dict(points=18, upstream_max_error=max(errors), sha256=hashlib.sha256(raw).hexdigest())


def report(folders):
    import numpy
    import scipy

    runs = ledger(folders)
    archive = index()
    fresh = index(runs)
    tested = fingerprint(fresh, archive)
    need(not tested["differences"], "different files or joined tables: "+
         str(tested["differences"][:20]))
    graph = axes(read(fresh["screen/run.json"][0]), csv_rows(fresh["merge/summary.csv"][0]),
                 csv_rows(fresh["merge/coordinates.csv"][0]),
                 csv_rows(runs["physical"][0][0]/"data/physics.csv"))
    sample = {}
    decisions = replay(fresh, sample)
    payload, continuity = continuation(read(fresh["screen/run.json"][0]), sample)
    stages = []
    for stage in start.ROUTINES:
        for folder, q, control in runs[stage]:
            retained = (folder/"stage.json").stat().st_size + sum(
                (folder/"data"/key).stat().st_size for key in q["outputs"])
            stages.append(dict(stage=stage, seconds=round(q["seconds"], 3),
                               files=len(q["outputs"]), bytes=retained,
                               read_files=q["reads"]["inputs"], admitted=q["input_count"],
                               model_reads=len(q["reads"]["opened"]),
                               exclusion_test=q["reads"]["excluded_probe"], receipt=control,
                               inputs=q["inputs"], products=stamp(q["outputs"]), result=q["result"]))
    status = runs["merge"][0][1]["result"]
    physics = runs["physical"][0][1]["result"]
    need(status["distinct_changes"] == decisions["distinct"] and
         decisions["tests"] == status["tests"] and physics["tests"] == decisions["tests"] and
         not physics["classification_changes"], "physical classifications differ")
    base, workers = sources()
    signatures = {name: digest(HERE/name) for name in ("start.py", "catalog.py", "walk.py",
                                                       "compare.py")}
    return dict(schema=1,
                software=dict(python=platform.python_version(), numpy=numpy.__version__,
                              scipy=scipy.__version__),
                established=release_link(), source=dict(model=stamp(base), files=len(base),
                workers=stamp(workers), methods=signatures), inputs=runs["screen"][0][1]["joint"],
                stage_seconds=round(sum(q["seconds"] for q in stages), 3),
                stage_bytes=sum(q["bytes"] for q in stages), stages=stages,
                titles=dict(revised=start.COLD["PUBLIC_TITLE"].decode(),
                            earlier=start.COLD["RUN_TITLE"].decode(),
                            normalized_only="received-14..16, rounds-14..16"),
                comparison=tested, decisions=decisions, plots=graph, continuation=continuity), payload


def write(path, folders):
    need(not path.exists(), "use a new filename")
    notes = path.with_name(path.stem+"-30dbm.csv")
    need(not notes.exists(), "use a new stage table filename")
    result, data = report(folders)
    path.parent.mkdir(exist_ok=True, parents=True)
    with notes.open("xb") as file:
        file.write(data)
    with path.open("xb") as out:
        out.write((json.dumps(result, indent=2, allow_nan=False)+"\n").encode())
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path, help="new report.json outside the source tree")
    cli.add_argument("folders", type=Path, nargs="+", help="all stage directories")
    args = cli.parse_args()
    rec = write(args.output, args.folders)
    print("All controls, diagnostics, summaries and charts agree.")
    print(rec["decisions"], rec["plots"])
