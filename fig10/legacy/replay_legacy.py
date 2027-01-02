"""Recompute the restricted direct benchmark and replay archived Fig. 10 endpoints.

Inputs include no figure readings. The RIS endpoints are saved optimizer outputs,
not a new fit, a new optimization, or a Monte Carlo average.
"""
import argparse
import csv
import json
import math
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LABELS = ("NoRIS", "TwoStage", "AO")
DB = {1: 0, 10: 10, 100: 20}
COLUMNS = "db U scheme returned id version n best mean median unit protected".split()


def require(ok, label):
    if not ok:
        raise ValueError(label)


def stored(records):
    """Process all 41 blocks before selecting the pre-specified 33."""
    scripts = records["scripts"]
    require(len(scripts) == 17 and all(
        v["P_T"] == [25] and v["beta_G"] == [100] and v["protected"] == 1
        and v["diagonal"] == 2 and v["displayed"] == v["noise"] > 0
        for v in scripts), "historical script family")
    groups, ids = {}, set()
    for v in records["series"]:
        method, u, version = v["scheme"], v["U"], v["version"]
        key = (DB[v["beta_S"]], u, method)
        require(method in LABELS[1:] and u in range(1, 7), "RIS key")
        require(version == "joint" or (version == "single" and method == "TwoStage"),
                "run type")
        choices = groups.setdefault(key, {})
        require(version not in choices and v["id"] not in ids, "duplicate record")
        ids.add(v["id"])
        last, prior = v["last"], v["previous"]
        require(len(last) == len(prior) == 50 and v["steps"] in (30, 40, 50),
                "run dimensions")
        require(all(math.isfinite(x) and x >= 0 for x in last + prior),
                "invalid rate")
        # One-based start index. The maximum over *all iterations* is unused.
        choices[version] = dict(
            id=v["id"], version=version, n=len(last), best=1 + last.index(max(last)),
            returned=max(last), mean=statistics.fmean(last), median=statistics.median(last))
    require(len(groups) == 33 and len(ids) == 41 and
            all("joint" in choices for choices in groups.values()), "block inventory")
    return {key: choices.get("single", choices["joint"]) for key, choices in groups.items()}


def recompute(hot):
    sys.path.insert(0, str(hot.resolve()))
    from single_beam import direct

    scenes = json.loads((hot / "scenes.json").read_bytes())
    require([v["U"] for v in scenes] == list(range(1, 7)), "six old layouts")
    scores = stored(json.loads((hot / "records.json").read_bytes()))
    rows, count, missing = [], 0, []
    for db in DB.values():
        for u, scene in enumerate(scenes, 1):
            solved = direct(scene, db, u)["all"]
            require(len(solved) == u and all(
                max(x["root"], x["constraint"]) < 1e-8 and x["inner"] <= 80
                for x in solved), "restricted direct optimization")
            count += len(solved)
            # Optimize with noise. Only after choosing the stream, form old SIR.
            winner = max(solved, key=lambda x: x["rate"])
            scores[db, u, "NoRIS"] = dict(
                id="direct", version="restricted", returned=winner["zero"],
                unit=winner["rate"], protected=winner["min_protected"])
            for method in LABELS:
                key = (db, u, method)
                if key not in scores:
                    missing.append(key)
                rows.append(dict(db=db, U=u, scheme=method, **scores.get(key, {})))
    require(count == 63 and len(rows) == 54 and len(scores) == 51 and
            missing == [(db, 5, "AO") for db in DB.values()], "coverage")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hot", type=Path,
                        default=HERE.parents[1] / "replay" / "origins" / "hotspot")
    parser.add_argument("--out", type=Path, required=True, help="new CSV file")
    args = parser.parse_args()
    rows = recompute(args.hot)
    with args.out.open("x", encoding="utf-8", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("18 direct solutions (63 candidates), 33 RIS replays, 3 unavailable.")


if __name__ == "__main__":
    main()
