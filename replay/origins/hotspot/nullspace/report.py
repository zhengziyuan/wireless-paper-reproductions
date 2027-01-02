"""Summaries for the matched experiment. Uses only new simulation records."""
import argparse
import csv
import io
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
POINTS = [(p, j) for p, span in (("4a", range(1, 7)), ("4b", range(1, 7)),
                                 ("8a", range(9)), ("8b", range(8)), ("9", range(1, 7)))
          for j in span]
SCALES = ("Trust", "Normalized")
METRICS = ("Original", "Null", "Trace")
KEYS = ("rate", "overlap", "spill")
ROUNDING = 1.e-7


def require(ok, message):
    if not ok:
        raise ValueError(message)


def mean_se(x):
    n = len(x)
    require(n > 1 and all(math.isfinite(v) for v in x), "sample")
    mean = math.fsum(x) / n
    se = math.sqrt(math.fsum((v-mean)**2 for v in x) / (n*(n-1)))
    return mean, se


def config(i):
    panel, j = POINTS[i]
    u = j if panel.startswith("4") else 1 if panel == "8b" else 6
    db = {"4a": 10, "4b": 20, "8a": 3*j, "8b": 3*j, "9": 12}[panel]
    return dict(case=i, panel=panel, users=u, db=db, elements=4000*j if panel=="9" else 28000)


def load(root, i):
    obj = json.loads((root/"records"/f"grid-{i:02d}.json").read_bytes())
    c = config(i)
    d = obj["description"]
    require((obj["index"], obj["panel"], obj["argument"]) == (i, *POINTS[i]), "setting order")
    require(obj["n"] == 1000 and obj["digits"] == 8, "sample count and resolution")
    require(obj["active_limit"] == 600 and obj["phase_limit"] == 240 and
            obj["active_tolerance"] == 1.e-5 and obj["phase_tolerance"] == 1.e-6, "limits")
    require(d["users"] == c["users"] and d["cells"] == 25 and d["watts"] == 100 and
            d["bandwidth"] == 2.e8 and d["gain"] == 1.e5 and
            abs(10.*math.log10(d["ratio"])-c["db"]) < 1.e-10 and
            abs(d["threshold"] - 10.**.3) < 1.e-10 and
            abs(d["amplitude"] - c["elements"]/100000.) < 1.e-10, "physics")
    x = obj["geometry"]
    require(max(x["errors"].values()) < 2.e-10 and x["min_singular"] > 0. and
            1.-1.e-10 <= x["trace_factor_min"] <= x["trace_factor_mean"] <= x["trace_factor_max"]
            and x["lambda_min"] <= x["lambda_mean"] <= x["lambda_max"]
            and 0 <= x["above_two"] <= 1000, "projection controls")
    require(set(obj["results"]) == {s+"_"+m for s in SCALES for m in METRICS}, "design coverage")
    return obj


def decode(z):
    """Recreate arrays from integer ticks of 10^-8 in original draw order."""
    require(set(z["raw"]) == set(KEYS), "observables")
    arrays = {k: [v/10**8 for v in z["raw"][k]] for k in KEYS}
    require(all(len(v) == 1000 and min(v) >= 0. for v in arrays.values()) and
            max(arrays["overlap"]) <= 1., "physical ranges")
    require(max(z["error"].values()) < 1.e-7 and z["min_margin"] >= -1.e-8, "power, leakage and SINR")
    require(max(z["derivatives"].values()) < 2.e-6, "phase derivatives")
    pending = set()
    for name in ("active", "phase"):
        failed = set(z[name+"_failed"])
        block = set(z[name+"_blocked"])
        require(block <= failed <= set(range(1000)) and len(failed) == len(z[name+"_failed"]),
                "status identifiers")
        pending |= failed
        e = z["max_gap"] if name == "active" else max(z["max_norm"], z["max_curvature"])
        limit = 1.e-5 if name == "active" else 1.e-6
        require(failed or e <= limit, "convergence declaration")
    require(1000-len(pending) == z["stops"], "joint stops")
    require([a["index"] for a in z["witnesses"]] == [0, 17], "sample identifiers")
    for a in z["witnesses"]:
        require(abs(math.fsum(a["share"])-1.) < 1.e-9 and min(a["share"]) >= 0. and
                len(a["theta"]) == 25 and all(math.isfinite(t) for t in a["theta"]), "state")
        for k in KEYS:
            require(abs(a[k]-arrays[k][a["index"]]) < 5.1e-9, "witness tick")
        if a["index"] not in pending:
            require(a["active_gap"] <= 1.e-5 and max(a["norm"], a["curvature"]) <= 1.e-6,
                    "witness convergence")
    return arrays, pending


def comparison(a, b):
    # Keep all admitted channels, including phase and active-stage exceptions.
    x, fx = a
    y, fy = b
    excluded = fx | fy
    row = dict(n=1000, both_pass=1000-len(excluded))
    for k in KEYS:
        d = [p-q for p, q in zip(x[k], y[k], strict=True)]
        m, se = mean_se(d)
        row[k+"_change"] = m
        row[k+"_paired_se"] = se
        if k == "rate":
            row.update(wins=sum(v > ROUNDING for v in d), losses=sum(v < -ROUNDING for v in d),
                       lower=m-1.96*se, upper=m+1.96*se)
            keep = [v for j, v in enumerate(d) if j not in excluded]
            row["rate_change_both_pass"] = math.fsum(keep)/len(keep) if keep else None
    return row


def tables(root=ROOT):
    summary, paired, geometry = [], [], []
    for i in range(len(POINTS)):
        obj = load(root, i)
        c = config(i)
        g = obj["geometry"]
        geometry.append(dict(c, n=1000, **{k: v for k, v in g.items() if k != "errors"},
                             max_error=max(g["errors"].values())))
        for s in SCALES:
            a = {}
            for m in METRICS:
                z = obj["results"][s+"_"+m]
                x, pending = a[m] = decode(z)
                row = dict(c, scale=s, metric=m, n=1000)
                for k in KEYS:
                    row[k], row[k+"_se"] = mean_se(x[k])
                row.update(stops=1000-len(pending), active_failed=len(z["active_failed"]),
                           phase_failed=len(z["phase_failed"]), active_steps=z["active_steps"],
                           phase_steps=z["angle_steps"], max_gap=z["max_gap"], max_norm=z["max_norm"],
                           max_curvature=z["max_curvature"], min_margin=z["min_margin"],
                           power_error=z["error"]["power"], downlink_error=z["error"]["rate"],
                           gradient_error=z["derivatives"]["grad"], hessian_error=z["derivatives"]["hessian"])
                summary.append(row)
            for first, second in (("Null", "Original"), ("Trace", "Original"), ("Trace", "Null")):
                paired.append(dict(c, scale=s, metric=first, reference=second,
                                   **comparison(a[first], a[second])))
    require(len(summary) == len(paired) == 210 and len(geometry) == 35, "coverage")
    return summary, paired, geometry


def compare_original(root=ROOT, required=True):
    """Optional consistency check on parent simulation outputs, never used to select designs."""
    peak, cases = 0., []
    for i in range(len(POINTS)):
        p = root.parent/"transferred"/f"case-{i:02d}.json"
        if not required and (not (root/"records"/f"grid-{i:02d}.json").is_file() or not p.is_file()):
            continue
        ref = json.loads(p.read_bytes())
        obj = load(root, i)
        require(ref["description"] == obj["description"] and ref["n"] == 1000 and
                not ref["admission"]["excluded"], "same channels")
        for s in SCALES:
            q = ref["methods"][s]
            z = obj["results"][s+"_Original"]
            x, failed = decode(z)
            error = max(abs(p-v) for p, v in zip(ref["raw"][s], x["rate"], strict=True))
            require(error < 1.e-7 and z["stops"] == q["stops"] and
                    failed == set(q["limited"]+q["blocked"]), "control replay")
            peak = max(peak, error)
        cases.append(i)
    return dict(matched=cases, peak=peak)


def csv_text(rows):
    target = io.StringIO(newline="")
    wr = csv.DictWriter(target, fieldnames=list(rows[0]), lineterminator="\n")
    wr.writeheader()
    for row in rows:
        wr.writerow({k: format(v, ".11g") if isinstance(v, float) else v for k, v in row.items()})
    return target.getvalue()


def render(root=ROOT):
    from plot_null import charts
    summary, paired, geom = tables(root)
    files = {"means.csv": csv_text(summary), "paired.csv": csv_text(paired), "geometry.csv": csv_text(geom)}
    files.update(charts(summary, paired))
    return files


def verify(root=ROOT):
    files = render(root)
    for name, data in files.items():
        require((root/name).read_bytes() == data.encode("utf-8"), "regeneration of "+name)
    return list(files)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", action="store_true")
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    if args.write:
        args.write.mkdir(parents=True, exist_ok=True)
        for name, data in render().items():
            with (args.write/name).open("x", encoding="utf-8", newline="\n") as f:
                f.write(data)
    else:
        print("Verified", verify())
    if args.controls:
        print(compare_original())
