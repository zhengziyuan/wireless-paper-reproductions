"""Portable replay of the sparse adoption log. No solver or numerical library."""
from collections import Counter
import statistics

from catalog import combine, need

METRICS = ("utility", "rate", "nmse")


def records(table, label):
    head, body = combine(label, table[label])
    return [dict(zip(head, row, strict=True)) for row in body]


def key(q):
    return int(q["id"]), int(q["seed"])


def near(a, b, tol=1.e-8):
    need(abs(a-b) < tol*max(1., abs(a), abs(b)), "numerical replay")


def compatible(x, y):
    # [shape (2), users, b, dBm, weight, BS angle, RIS angle (-1 absent), rear]
    return (x[:4] == y[:4] and x[8] == y[8] == 0 and x[6] >= y[6]
            and (x[7] == -1) == (y[7] == -1) and x[7] >= y[7])


def classify(row):
    w = max(float(row[k]) for k in ("w_residual", "phase_residual"))
    normal = max(w, float(row["rotation_residual"]))
    side = max(w, float(row["branch"]), float(row["slack"]))
    probe = max(float(row[k] if k in row else row[k+"_best"]) for k in ("micro", "tick"))
    return dict(ordinary=int(normal <= 1.e-5), branch=int(side <= 1.e-5),
                probe=int(probe > 1.e-6), clear=int(side <= 1.e-5 and probe <= 1.e-6))


def feasible(row, point):
    utility, rate, nmse = (float(row[k]) for k in METRICS)
    near(utility, rate-point[5]*nmse)
    need(0. <= nmse <= 1.+1.e-10 and rate >= 0. and float(row["overlap"]) > 1.e-14
         and float(row["inv"]) > 0. and max(float(row[k]) for k in
         ("box", "power_error", "modulus")) < 1.e-9, "stored physical metrics")


def replay(table, snapshots=None):
    plan = combine("screen/run.json", table["screen/run.json"])
    configs = plan["settings"][:390]
    initial = records(table, "screen/selected.csv")
    votes = records(table, "screen/selection.csv")
    need(len(configs) == len(votes) == 390 and len(initial) == 39000, "input length")
    latest = {}
    for n, row in enumerate(initial):
        i, draw = key(row)
        source = int(row["source"])
        need(n == 100*i + draw-1 and 1 <= draw <= 100 and
             int(votes[i]["s"+str(draw)]) == source and
             0 <= source < len(configs) and compatible(configs[i], configs[source]), "initial assignment")
        feasible(row, configs[i])
        latest[i, draw] = row

    def adopt(updates, proposals):
        seen = set()
        for row in updates:
            i, j = key(row)
            old = latest[i, j]
            origin, label = int(row["origin"]), int(row["label"])
            need((i, j) not in seen and 0 <= label < len(proposals)
                 and 0 <= origin < len(configs), "fresh proposal")
            seen.add((i, j))
            kind, solution = proposals[label]
            need(kind == row["kind"] and key(solution) == (origin, j)
                 and compatible(configs[i], configs[origin]), "same realization and valid range")
            near(float(row["scale"]), 10.**((configs[i][4]-configs[origin][4])/10.), 1.e-12)
            feasible(row, configs[i])
            for k in METRICS:
                near(float(row[k]), float(old[k])+float(row["change_"+k]))
            need(float(row["change_utility"]) >= -1.e-8, "sparse utility difference")
            latest[i, j] = row

    def track(name):
        if snapshots is not None:
            snapshots[name] = {i: [latest[i, j] for j in range(1, 101)]
                               for i in range(42, 48)}

    track("selected")
    pool = []
    for stage, kind in (("additional", "extra"), ("destination", "receiving")):
        name = stage+"/solutions.json"
        pool.extend((kind, q) for q in combine(name, table[name]))
    updates = [r for p in sorted(table) if p.startswith("exchange/exchange/changed-")
               for r in records(table, p)]
    adopt(updates, pool)
    track("exchange")
    history = {"exchange": len(updates)}
    for family in ("rounds", "merge"):
        accepted = []
        for label in sorted(table):
            if label.startswith(family+"/round-") and label.endswith("/updates.csv"):
                prefix = label.removesuffix("updates.csv")
                pool = [("round", r) for p in sorted(table) if p.startswith(prefix+"trial-")
                        for r in combine(p, table[p])]
                updates = records(table, label)
                adopt(updates, pool)
                accepted.append(len(updates))
        history[family] = accepted
        track(family)

    summary = records(table, "merge/summary.csv")
    tests, tradeoffs = Counter(), Counter()
    totals = 0
    for i, spec in enumerate(configs):
        q = summary[i]
        need(int(q["id"]) == i and float(q["rho"]) == spec[5] and float(q["dbm"]) == spec[4],
             "terminal configuration")
        new = [latest[i, j] for j in range(1, 101)]
        old = initial[100*i:100*i+100]
        totals += sum("origin" in t for t in new)
        scores = Counter()
        for row in new:
            scores.update(classify(row))
        tests.update(scores)
        for k, v in scores.items():
            need(int(q["final_"+k]) == v, "terminal classification")
        for k in METRICS:
            a = [float(z[k]) for z in new]
            b = [float(z[k]) for z in old]
            d = [x-y for x, y in zip(a, b, strict=True)]
            for tag, series in (("final_", a), ("previous_", b), ("delta_", d)):
                near(float(q[tag+k]), statistics.fmean(series), 1.e-10)
                near(float(q[tag+k+"_se"]), statistics.stdev(series)/10., 1.e-10)
            for sign, condition in (("_up", 1.), ("_down", -1.)):
                n = sum(condition*x > 1.e-7 for x in d)
                need(n == int(q[k+sign]), "material changes")
                tradeoffs[k+sign] += n
    return dict(draws=len(latest), adoptions=history, distinct=totals,
                tests=dict(tests), tradeoffs=dict(tradeoffs))
