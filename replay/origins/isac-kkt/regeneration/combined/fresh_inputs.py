"""File formats and joins for the independently generated stages."""
from collections import Counter
import contextlib
import csv
import io
import json
from pathlib import Path

from channels import need


def data(prior, name):
    return prior[name][0][0]


def read(path):
    return json.loads(path.read_bytes())


def rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def save(folder, name, item):
    file = folder/name
    if isinstance(item, str):
        payload = item
    else:
        payload = json.dumps(item, separators=(',', ':'), allow_nan=False)+"\n"
    file.parent.mkdir(parents=True, exist_ok=True)
    with file.open("xb") as f:
        f.write(payload.encode("utf8"))


def emit(folder, records):
    for name, value in records.items():
        save(folder/("charts" if name.endswith(".svg") else ""), name, value)


def key(record):
    return int(record["id"]), int(record["seed"])


def ordered(records):
    actual = [key(q) for q in records]
    need(actual == sorted(set(actual)), "duplicate or unordered IDs")
    return records


def initial(screen):
    from scope import source
    return [source(i, screen/"selected") for i in range(390)]


def starts(screen, stage):
    from gather import states
    from scope import cases
    if stage == "additional":
        return ordered(states(screen/"extension"))
    need(stage == "destination", "search type")
    return ordered(cases(screen/"starts"))


def joined(prior, family):
    """The intervals may have different boundaries, but cannot overlap or skip rows."""
    before = starts(data(prior, "screen"), family)
    steps = sorted(prior[family], key=lambda item: item[1]["result"]["first"])
    after, metrics = [], []
    for path, note, _ in steps:
        result = note["result"]
        need(result["first"] == len(after), "gap or overlap in "+family)
        for i in range(result["first"], result["stop"], 40):
            after.extend(read(path/f"solutions-{i:05d}.json"))
        metrics.extend(rows(path/"pairs.csv"))
        need(len(after) == len(metrics) == result["stop"], "local interval length")
    need(len(before) == len(after), "incomplete set of "+family+" endpoints")
    for a, b, c in zip(before, after, metrics, strict=True):
        need(key(a) == key(b) == key(c), "matched solve order")
    return before, after, metrics


def candidates(prior):
    extra = joined(prior, "additional")[1]
    received = joined(prior, "destination")[1]
    return [("extra", q) for q in extra]+[("receiving", q) for q in received]


def changes(prior):
    from report_receive import blocks
    return ordered(blocks(data(prior, "exchange")/"exchange", "changed"))


def count(grid):
    from report_receive import passes, residue
    tests = Counter()
    peak = (0., -1, -1)
    positive = total = 0
    need(len(grid) == 390, "all settings")
    for i, group in enumerate(grid):
        need(len(group) == 100, "all draws")
        for seed, q in enumerate(group, 1):
            need(key(q) == (i, seed), "draw coordinates")
            tests.update(passes(q))
            gain = residue(q)[2]
            positive += int(gain > 0.)
            peak = max(peak, (gain, i, seed))
            total += 1
    return dict(draws=total, tests=dict(tests), positive=positive, peak=list(peak))


def overlay(base, table):
    """Replay a sparse table on a shallow copy. All inputs remain unchanged."""
    from scope import near
    out = [group[:] for group in base]
    for q in ordered(table):
        i, j = key(q)
        need(0 <= i < len(base) and 1 <= j <= 100, "valid coordinate")
        old = out[i][j-1]
        for k in ("rate", "nmse", "utility"):
            near(float(q[k]), float(old[k])+float(q["change_"+k]), 1.e-8)
        need(float(q["change_utility"]) >= -1.e-8, "utility safeguard")
        out[i][j-1] = q
    return out


@contextlib.contextmanager
def inputs(module, **providers):
    """Replace data accessors only, within one serial step, and restore them on exit."""
    old = {k: getattr(module, k) for k in providers}
    try:
        for name, value in providers.items():
            setattr(module, name, value)
        yield
    finally:
        for name, value in old.items():
            setattr(module, name, value)
