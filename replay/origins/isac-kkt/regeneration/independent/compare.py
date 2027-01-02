"""Read-only comparison after a complete, separate optimization and reconstruction."""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
from pathlib import Path

ORIGINS = Path(__file__).resolve().parents[3]
TRIALS = {
    "transfers": "scores/changes-*.csv",
    "target_powers": "signals/powers-*.csv",
    "adoptions": "fields/states-*.csv",
}
BATCHES = [f"scores/batch-{i:03d}.csv" for i in range(0, 450, 12)]
PRIMARY_IDS = [f"selection/source-{i:03d}.csv" for i in range(0, 450, 12)]
GROUPS = {
    "primary": {
        "primary_draws": BATCHES,
        "primary_sources": PRIMARY_IDS,
        "primary_points": ["revised.csv"],
        "primary_summaries": ["paired.csv", "weights.csv", "statistics.json", "run.json"],
        "primary_svgs": [f"charts/revised-{n:02d}.svg" for n in range(2, 18)],
    },
    "transfer": {
        "target_summaries": ["axes.csv", "methods.csv", "pairs.csv", "settings.csv",
                             "policy.json", "summary.json"],
        "incoming_summaries": ["rescan-axes.csv", "rescan-pairs.csv", "rescan-settings.csv",
                               "rescan-fields.json", "rescan.json"],
        "incoming_sources": ["rescan-sources.csv"],
        "target_svgs": ["charts/"+name+".svg" for name in
                        ("receiver", "subsets", "derivatives", "gain", "weight", "order", "rescan")],
    },
    "final": {
        "final_summaries": ["settings.csv", "audit.json", "protocol.json"],
        "final_sources": ["selection.csv"],
        "final_witnesses": ["witnesses.csv"],
        "final_points": ["coordinates.csv"],
        "final_svgs": [f"charts/joint-{n:02d}.svg" for n in range(2, 18)],
    },
}
DOMAINS = dict(primary="isac", transfer="isac-polish", final="isac-kkt")


def need(ok, label):
    if not ok:
        raise ValueError(label)


def read(path):
    return json.loads(path.read_bytes())


def bank(directories):
    jobs = {}
    for d in directories:
        paths = sorted(d.glob("run-*.json"))
        nested = sorted((d/"results").glob("run-*.json"))
        need(bool(paths) != bool(nested), "Choose one result tree per interval")
        for f in paths or nested:
            i = int(f.stem[4:])
            need(i not in jobs and f.name == f"run-{i:03d}.json", "Duplicate local run")
            jobs[i] = f
    need(sorted(jobs) == list(range(390)), "Missing local solutions")
    return jobs


def inputs(roots, jobs):
    paths = [roots[key]/path for key in GROUPS
             for group in GROUPS[key].values() for path in group]
    for pattern in [*TRIALS.values(), "examples/sample-*.json"]:
        paths.extend(sorted(roots["transfer"].glob(pattern)))
    return paths + list(jobs.values())


class Difference:
    def __init__(self):
        self.numeric = 0
        self.changed = 0
        self.max_abs = 0.
        self.max_scaled = 0.
        self.largest_field = None

    def value(self, a, b, field):
        if a is None or b is None or isinstance(a, bool) or isinstance(b, bool):
            need(a is b, field)
            return
        if isinstance(a, dict):
            need(isinstance(b, dict) and set(a) == set(b), "Fields differ: "+field)
            for key in a:
                self.value(a[key], b[key], key)
            return
        if isinstance(a, list):
            need(isinstance(b, list) and len(a) == len(b), "List lengths: "+field)
            for left, right in zip(a, b, strict=True):
                self.value(left, right, field)
            return
        try:
            x, y = float(a), float(b)
        except (TypeError, ValueError):
            need(a == b and isinstance(a, str), "Label differs: "+field)
            return
        need(math.isfinite(x) and math.isfinite(y), "Nonfinite value: "+field)
        self.numeric += 1
        error = abs(x-y)
        self.changed += int(error > 0.)
        if error > self.max_abs:
            self.max_abs = error
            self.largest_field = field
        self.max_scaled = max(self.max_scaled, error/max(1., abs(y)))

    def table(self, left, right):
        a, b = csv.reader(io.StringIO(left)), csv.reader(io.StringIO(right))
        fields = next(a)
        need(fields == next(b), "Table header")
        rows = 0
        for x, y in zip(a, b, strict=True):
            for label, u, v in zip(fields, x, y, strict=True):
                self.value(u, v, label)
            rows += 1
        return rows


def compare_fixed(left, right):
    result = {}
    for stage, groups in GROUPS.items():
        for label, names in groups.items():
            diffs, rows, changed = Difference(), 0, []
            for name in names:
                a, b = left[stage]/name, right[stage]/name
                if a.suffix == ".json":
                    x, y = read(a), read(b)
                    if name == "audit.json":
                        need("native" not in x, "Rebuilt selection must have no native attribution")
                        y.pop("native", None)
                    diffs.value(x, y, name)
                    continue
                if a.read_bytes() != b.read_bytes():
                    changed.append(name)
                if a.suffix == ".csv":
                    rows += diffs.table(a.read_text("utf8"), b.read_text("utf8"))
            if label.endswith("_svgs"):
                result[label] = dict(files=len(names), byte_differences=changed)
            else:
                result[label] = dict(rows=rows, **vars(diffs), csv_byte_differences=changed)
    return result


def merged(folder, pattern):
    """Target export chunk boundaries are arbitrary. Pair by actual setting and draw."""
    rows = {}
    for f in sorted(folder.glob(pattern)):
        with f.open(encoding="utf8", newline="") as fd:
            for record in csv.DictReader(fd):
                key = int(record["id"]), int(record["seed"])
                need(key not in rows, "Duplicate trial")
                rows[key] = record
    return rows


def examples(folder):
    jobs = {}
    for f in sorted(folder.glob("examples/sample-*.json")):
        for item in read(f):
            key = item["id"]
            need(key not in jobs, "Duplicate target example")
            jobs[key] = item
    return jobs


def compare_trials(left, right):
    result = {}
    for label, pattern in [*TRIALS.items(), ("target_examples", None)]:
        a, b = [merged(d, pattern) if pattern else examples(d) for d in (left, right)]
        need(a and set(a) == set(b), "Unpaired "+label)
        delta = Difference()
        for key in a:
            delta.value(a[key], b[key], label)
        result[label] = dict(rows=len(a), **vars(delta))
    return result


def compare_local(left, right):
    rows = 0
    draws, auxiliary = Difference(), Difference()
    for i in range(390):
        a, b = read(left[i]), read(right[i])
        for z in (a, b):
            need(z["report"]["id"] == i, "Joint setting ID")
            z["report"].pop("seconds")
        rows += draws.table(a.pop("csv"), b.pop("csv"))
        auxiliary.value(a, b, "joint")
    return dict(joint_draws=dict(rows=rows, **vars(draws)), joint_other=vars(auxiliary))


def compare(primary, transfer, directories, final, reference=ORIGINS):
    roots = dict(primary=primary, transfer=transfer, final=final)
    earlier = {k: reference/d for k, d in DOMAINS.items()}
    need(all(roots[k].resolve() != earlier[k].resolve() for k in roots), "Separate output trees")
    fresh, stored = bank(directories), bank([earlier["final"]])
    need(not set(f.resolve() for f in fresh.values()) &
         set(f.resolve() for f in stored.values()), "Use the new solver records")
    result = compare_fixed(roots, earlier)
    result.update(compare_trials(transfer, earlier["transfer"]))
    result.update(compare_local(fresh, stored))
    for label, n in (("primary_draws", 45000), ("joint_draws", 39000),
                     ("primary_sources", 450), ("incoming_sources", 390), ("final_sources", 390),
                     ("primary_points", 706), ("final_points", 706), ("final_witnesses", 1170)):
        need(result[label]["rows"] == n, "Comparison coverage: "+label)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("primary", type=Path)
    cli.add_argument("transfer", type=Path)
    cli.add_argument("final", type=Path)
    cli.add_argument("--joint", type=Path, nargs="+", required=True)
    cli.add_argument("--exact", action="store_true", help="require identical numbers and plots")
    args = cli.parse_args()
    summary = compare(args.primary, args.transfer, args.joint, args.final)
    print(json.dumps(summary, indent=2, allow_nan=False))
    if args.exact:
        need(all(not c.get("changed") and not c.get("byte_differences")
                 for c in summary.values()), "Different numbers or SVGs")
