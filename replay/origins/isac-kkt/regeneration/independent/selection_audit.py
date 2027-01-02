"""Scalar check of all ISAC transfers, using only the new numerical records."""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
from pathlib import Path
import statistics

SIX = range(42, 48)
FIELDS = ("rate", "nmse", "utility")
LABELS = ("Rot+Rot", "Rot+Fix", "Rot+None", "Fix+Rot", "Fix+Fix", "Fix+None")
NOISE = 0.001
OVERLAP = 1.e-14


def need(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        yield from csv.DictReader(f)


def summary(path, ids):
    result = {}
    for row in rows(path):
        i = int(row["id"])
        need(i not in result, "Repeated setting")
        result[i] = row
    need(set(result) == set(ids), "Missing settings in "+path.name)
    return result


def choices(paths, ids):
    result = {}
    for path in paths:
        for row in rows(path):
            i = int(row["id"])
            need(i not in result and len(row) == 101, "Repeated selection or missing draws")
            result[i] = [int(row[f"s{seed}"]) for seed in range(1, 101)]
    need(set(result) == set(ids), "Incomplete selection matrix")
    return result


def power(row):
    return tuple(float(row[k+str(j)]) for k in ("signal_", "interference_") for j in (1, 2))


def record(row, powers, prefix=""):
    rate, nmse, overlap = (float(row[prefix+k]) for k in ("rate", "nmse", "overlap"))
    need(math.isfinite(rate) and rate >= 0. and 0 <= nmse <= 1.+1.e-10 and
         math.isfinite(overlap) and overlap > OVERLAP, "Invalid or degenerate state")
    if powers:
        need(len(powers) == 4 and all(math.isfinite(v) and v >= 0. for v in powers),
             "Invalid stream power")
    return rate, nmse, overlap, powers


def put(bank, row, item):
    i, k = int(row["id"]), int(row["seed"])-1
    need(0 <= i < len(bank) and 0 <= k < 100 and bank[i][k] is None, "Draw key")
    bank[i][k] = item


def read_primary(folder):
    data = [[None]*100 for _ in range(450)]
    for path in sorted((folder/"scores").glob("batch-*.csv")):
        for row in rows(path):
            put(data, row, record(row, power(row) if row.get("signal_1") else None))
    need(all(all(group) for group in data), "Primary draws")
    return data


def read_transfer(folder):
    powers, before = {}, {}
    after = [[None]*100 for _ in range(390)]
    for path in sorted((folder/"signals").glob("powers-*.csv")):
        for row in rows(path):
            key = int(row["id"]), int(row["seed"])-1
            need(key not in powers, "Duplicate transfer powers")
            powers[key] = power(row)
    for path in sorted((folder/"scores").glob("changes-*.csv")):
        for row in rows(path):
            key = int(row["id"]), int(row["seed"])-1
            before[key] = (int(row["source"]), *(float(row["before_"+k]) for k in FIELDS))
            put(after, row, record(row, powers.pop(key, None), "after_"))
    need(not powers, "Unpaired transfer powers")
    return before, after


def read_joint(parts):
    prior = {}
    local = [[None]*100 for _ in range(390)]
    for folder in parts:
        d = folder/"results" if (folder/"results").is_dir() else folder
        for f in sorted(d.glob("run-*.json")):
            obj = read(f)
            i = obj["report"]["id"]
            need(f.name == f"run-{i:03d}.json", "Joint file ID")
            signal = obj["powers"]
            need(len(signal) in (0, 100), "Joint powers")
            for row in csv.DictReader(io.StringIO(obj["csv"])):
                k = int(row["seed"])-1
                need(i == int(row["id"]) and (not signal or signal[k][0] == k+1), "Joint row")
                prior[i, k] = int(row["origin"]), float(row["start_utility"])
                put(local, row, record(row, signal[k][1:] if signal else None))
    need(all(all(group) for group in local), "Local joint draws")
    return prior, local


def compatible(t, s):
    # [BSx, BSy, K, b, dBm, rho, BS limit, RIS limit or -1, rear]
    return (s[:4] == t[:4] and s[8] == t[8] and s[6] <= t[6] and
            (s[7] == -1) == (t[7] == -1) and s[7] <= t[7])


def candidates(t, points, bank, ids, offset=0):
    return [(j+offset, bank[j], 10.**((t[4]-points[j][4])/10.))
            for j in ids if compatible(t, points[j])]


def score(row, rho, ratio=1.):
    rate, nmse, overlap, levels = row
    need(overlap*ratio > OVERLAP, "Insufficient target overlap")
    if ratio != 1.:
        a, b, c, d = levels
        rate = (math.log2(1.+ratio*a/(NOISE+ratio*c)) +
                math.log2(1.+ratio*b/(NOISE+ratio*d)))
    return rate, nmse, rate-rho*nmse


def stats():
    return dict(draws=0, comparisons=0, rejected=0, scaled=0, other_id=0, max_regret=0.,
                source_changes=0, changes_above_1e_7=0, max_utility_gain=0.)


def select(k, rho, initial_id, initial, pool, label, status):
    """Report any scalar tie differences. Never use a label to score a candidate."""
    best, best_id = initial, initial_id
    chosen = initial if label == initial_id else None
    for j, rows_at_j, ratio in pool:
        row = rows_at_j[k]
        if row is None:
            continue
        status["comparisons"] += 1
        if ratio*row[2] <= OVERLAP:
            status["rejected"] += 1
            continue
        status["scaled"] += int(ratio != 1.)
        result = score(row, rho, ratio)
        if result[2] > best[2]:
            best, best_id = result, j
        if label == j:
            chosen = result
    status["draws"] += 1
    if label is None:
        return best
    need(chosen is not None, "Recorded ID outside the feasible pool")
    if label != initial_id:
        gain = chosen[2]-initial[2]
        status["source_changes"] += 1
        status["changes_above_1e_7"] += int(gain > 1.e-7)
        status["max_utility_gain"] = max(status["max_utility_gain"], gain)
    status["other_id"] += int(label != best_id)
    regret = best[2]-chosen[2]
    status["max_regret"] = max(status["max_regret"], regret)
    need(0. <= regret <= 1.e-11*max(1., abs(best[2])), "Inconsistent finite selection")
    return chosen


def close(values, expected):
    delta = max(abs(x-float(y)) for x, y in zip(values, expected, strict=True))
    need(math.isfinite(delta) and delta <= 2.e-7, "Inconsistent stage values")
    return delta


def summarize(v):
    return tuple(statistics.mean(a) for a in zip(*v, strict=True))


def errors(v):
    return tuple(statistics.stdev(a)/10. for a in zip(*v, strict=True))


def table_line(i, stage, values, prior):
    mu, se = summarize(values), errors(values)
    change = [x[2]-y[2] for x, y in zip(values, prior, strict=True)]
    return dict(id=i, scheme=LABELS[i-42], stage=stage, draws=len(values),
                **dict(zip(FIELDS, mu, strict=True)),
                **dict(zip((k+"_se" for k in FIELDS), se, strict=True)),
                gain=statistics.mean(change), gain_se=statistics.stdev(change)/10.)


def audit(primary, transfer, joint, final, out, restricted=None):
    points = read(primary/"run.json")["settings"]
    spec = read(final/"protocol.json")
    need(spec["minimum_positive_overlap"] == OVERLAP and len(points) == 450 and
         all(p[-1] == int(i >= 390) for i, p in enumerate(points)), "Study protocol")
    need([points[i][6:8] for i in SIX] == [[90, 90], [90, 0], [90, -1],
                                          [0, 90], [0, 0], [0, -1]] and
         all(points[i][:6] == [2, 2, 2, 2, 30, 10] for i in SIX), "30 dBm settings")
    base = read_primary(primary)
    before, after = read_transfer(transfer)
    start, local = read_joint(joint)
    all_ids = range(390)
    first = choices((primary/"selection").glob("source-*.csv"), range(450))
    second = choices([transfer/"rescan-sources.csv"], all_ids)
    selected = choices([final/"selection.csv"], all_ids)
    subset = choices([restricted/"smoke-selection.csv"], SIX) if restricted else None
    initial = read(primary/"statistics.json")
    summarized = summary(transfer/"settings.csv", all_ids)
    updated = summary(transfer/"rescan-settings.csv", all_ids)
    reported = summary(final/"settings.csv", all_ids)
    small = summary(restricted/"smoke.csv", SIX) if restricted else {}
    tests = {k: stats() for k in ("primary", "incoming", "restricted", "final")}
    difference = dict(transfer_start=0., joint_start=0., primary_mean=0., mean=0., se=0.)
    collected, negative, worst = [], 0, 0.
    for i, t in enumerate(points):
        own_pool = candidates(t, points, base, [j for j in range(450) if j != i])
        if i < 390:
            next_pool = candidates(t, points, after, all_ids, 1000)
            local_pool = candidates(t, points, local, all_ids)
            if i in SIX:
                trial_pool = candidates(t, points, local, SIX)
        stages = {k: [] for k in ("independent", "inherited", "refined", "incoming",
                                 "local", "restricted", "selected") if i in SIX or k != "restricted"}
        for k in range(100):
            own = score(base[i][k], t[5])
            j = first[i][k]
            inherited = select(k, t[5], i, own, own_pool, j, tests["primary"])
            stages["independent"].append(own)
            stages["inherited"].append(inherited)
            if i >= 390:
                continue
            need(((i, k) in before) == (j != i), "All and only transferred draws optimized")
            refined = inherited
            if j != i:
                old, *values = before[i, k]
                need(j == old, "Trial source")
                difference["transfer_start"] = max(difference["transfer_start"], close(values, inherited))
                refined = score(after[i][k], t[5])
            u = second[i][k]
            incumbent = select(k, t[5], j, inherited, next_pool, u, tests["incoming"])
            previous, merit = start[i, k]
            need(previous == u, "Joint origin")
            difference["joint_start"] = max(difference["joint_start"], close([merit], [incumbent[2]]))
            terminal = score(local[i][k], t[5])
            stages["refined"].append(refined)
            stages["incoming"].append(incumbent)
            stages["local"].append(terminal)
            if i in SIX:
                label = subset[i][k] if subset else None
                limited = select(k, t[5], i, terminal, trial_pool, label, tests["restricted"])
                stages["restricted"].append(limited)
            best = select(k, t[5], i, terminal, local_pool, selected[i][k], tests["final"])
            stages["selected"].append(best)
            path = [values[-1][2] for values in stages.values()]
            loss = max(a-b for a, b in zip(path, path[1:]))
            negative += int(loss > 2.e-7)
            worst = max(worst, loss)
        means = dict(zip(initial["keys"], initial["means"]["reuse"][i], strict=True))
        gap = close(summarize(stages["inherited"]), [means[k] for k in FIELDS])
        difference["primary_mean"] = max(difference["primary_mean"], gap)
        if i >= 390:
            continue
        for name, values in stages.items():
            if name in ("independent", "inherited", "refined"):
                row, prefix = summarized[i], name+"_"
            elif name == "incoming":
                row, prefix = updated[i], ""
            elif name == "restricted":
                if not restricted:
                    continue
                row, prefix = small[i], ""
            else:
                row, prefix = reported[i], "local_" if name == "local" else ""
            gap = close(summarize(values), [row[prefix+k] for k in FIELDS])
            difference["mean"] = max(difference["mean"], gap)
            if name != "restricted":
                gap = close(errors(values), [row[prefix+k+"_se"] for k in FIELDS])
                difference["se"] = max(difference["se"], gap)
        if i in SIX:
            last = stages["independent"]
            for name, values in stages.items():
                collected.append(table_line(i, name, values, last))
                last = values
    need(not negative and len(collected) == 42, "Per-draw utility or 30 dBm coverage")
    result = dict(tests=tests, max_abs=difference, transfer_draws=len(before),
                  max_downward_step=worst, decreases_above_2e_7=negative,
                  restricted_sources_checked=bool(restricted))
    out.mkdir(exist_ok=False, parents=True)
    with (out/"review.json").open("x", encoding="utf8", newline="\n") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    with (out/"stages-30dbm.csv").open("x", encoding="utf8", newline="\n") as f:
        w = csv.DictWriter(f, fieldnames=list(collected[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(collected)
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("primary", type=Path)
    cli.add_argument("transfer", type=Path)
    cli.add_argument("final", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--joint", type=Path, nargs="+", required=True)
    cli.add_argument("--restricted", type=Path, help="optional six-setting smoke results")
    args = cli.parse_args()
    report = audit(args.primary, args.transfer, args.joint, args.final, args.output, args.restricted)
    print(json.dumps(report, indent=2, allow_nan=False))
