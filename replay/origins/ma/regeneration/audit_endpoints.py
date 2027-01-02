"""Compare endpoint identity after regeneration, independently of display rounding."""
import argparse
import json
import math
from pathlib import Path

from compare_figures import REFERENCE, TOL, digest, read, verify

MODES = ("MRT", "ZF")


def endpoints(record, extras=()):
    """Flatten by receiver, then by layout, with precisely one accepted correction."""
    for mode in MODES:
        row = record[mode]
        count = len(row["positions"])
        verify(count == len(row["mean"]) == len(row["objective"]) == 50, "layout count")
        changes = {}
        for other in extras:
            if (other["key"], other["mode"]) == (record["key"], mode) and other["certified"]:
                i = other["layout"]
                verify(i not in changes, "duplicate correction")
                changes[i] = other["variable"], other["objective"], other["rate"]
        if "passed" in row:
            verify(set(changes) == {i for i, passed in enumerate(row["passed"]) if not passed},
                   "certification coverage")
        for i in range(count):
            position, objective, rate = changes.get(
                i, (row["positions"][i], row["objective"][i], row["mean"][i]))
            yield [v for antenna in position for v in antenna], objective, rate


def compare_positions(root, settings, reference=REFERENCE):
    summary = {kind: dict(arrays=0, coordinate=0., objective=0., rate=0., changed=0)
               for kind in ("coordinate", "joint")}
    earlier = read(reference/"second_stage.json")["rows"]+read(reference/"contacts.json")["rows"]
    stops = 0
    for key in settings:
        for kind, folder in (("coordinate", "results"), ("joint", "refined")):
            if kind == "joint" and key.startswith("s-"):
                continue
            path = Path(folder)/(key+".json")
            actual, target = read(root/path), read(reference/path)
            verify(actual["key"] == target["key"] == key and actual["setup"] == target["setup"],
                   "setup differs "+key)
            current, previous = [], []
            if kind == "joint":
                current = read(root/"second"/path.name)+read(root/"contacts"/path.name)
                previous = earlier
            else:
                verify(actual["ids"] == target["ids"] == list(range(50)), "layout identity")
                for mode in MODES:
                    stops += sum(a != b for a, b in zip(actual[mode]["first"],
                                                        target[mode]["first"], strict=True))
            stats = summary[kind]
            for a, b in zip(endpoints(actual, current), endpoints(target, previous), strict=True):
                gap = [abs(x-y) for x, y in zip(a[0], b[0], strict=True)]
                verify(all(math.isfinite(v) for v in gap), "coordinate finite")
                changes = dict(coordinate=max(gap), objective=abs(a[1]-b[1]), rate=abs(a[2]-b[2]))
                stats["arrays"] += 1
                stats["changed"] += int(max(changes.values()) > TOL)
                for name, value in changes.items():
                    verify(math.isfinite(value), "finite endpoint")
                    stats[name] = max(stats[name], value)
    return dict(**summary, different_stopping_indices=stops)


def compare_grids(root, cases, languages, reference=REFERENCE):
    total = different = strict = products = 0
    gap = 0.
    for n, d in cases:
        name = Path("fullgrid")/f"sets-{n}-{d:02d}.json"
        a, b = read(root/name), read(reference/name)
        verify(len(a["rows"]) == len(b["rows"]) == 50, "grid coverage")
        for i, (first, second) in enumerate(zip(a["rows"], b["rows"], strict=True)):
            for k, value in (("layout", i), ("n", n), ("d", d),
                             ("total", b["total"]), ("shapes", b["shapes"])):
                verify(first[k] == second[k] == value, "grid identities")
            for language in languages:
                for key in MODES:
                    x, y = first[language][key], second[language][key]
                    total += 1
                    strict += int(x["strict"] != y["strict"])
                    different += int(x["chosen"] != y["chosen"])
                    products += int(x["product"] != y["product"])
                    delta = abs(x["maximum"]-y["maximum"])
                    verify(math.isfinite(delta), "finite optimum")
                    gap = max(gap, delta)
    return dict(terminals=total, deployment_changes=different, strict_changes=strict,
                product_hash_changes=products, max_objective_gap=gap)


def grids(run):
    if run["pilot"]:
        return [(4, 4), (6, 4)]
    return [(n, d) for n in (4, 6) if (17+n//2) in run["figures"]
            for d in range(3, 19 if n == 4 else 13)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    root = parser.parse_args().directory
    run = read(root/"complete.json")
    for name, file_hash in run["outputs"].items():
        verify(digest(root/name) == file_hash, "modified output "+name)
    languages = ["python", "matlab"] if run["matlab"] else ["python"]
    state = compare_positions(root, run["settings"])
    state["grids"] = compare_grids(root, grids(run), languages)
    print(json.dumps(state, indent=2))
