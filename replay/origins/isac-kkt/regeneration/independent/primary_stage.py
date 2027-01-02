"""Independent intervals of the primary run, then a checked join."""
from __future__ import annotations

import time
from unittest.mock import patch


def piece(out, first, stop, *, seconds=None):
    """One interval of independent solves, preserving the 12-setting export groups."""
    from regeneration import primary as p

    started = time.monotonic()
    points, axes = p.layout()
    p.need(0 <= first < stop <= len(points) and first % p.STEP == 0 and
           (stop % p.STEP == 0 or stop == len(points)), "Primary group endpoints")
    out.mkdir(parents=True, exist_ok=False)
    p.compact(out/"run.json", dict(columns=p.KEYS, profile=p.profile(), configuration_columns=p.CONFIG,
                                   settings=[t.vector() for t in points],
                                   axes=[[*name, i] for name, i in axes.items()]))
    p.protocol(out)
    progress = []
    for start in range(first, stop, p.STEP):
        ids = range(start, min(start+p.STEP, stop))
        entries, values = [], {}
        for i in ids:
            info, item = p.solve(i)
            p.check(i, points[i], item)
            entries.append(item)
            values[i] = p.inputs_row(points[i], item)
            progress.append([i, info["means"]["utility"]])
        p.write(out/"scores"/f"batch-{start:03d}.csv", p.render_table(ids, values))
        p.export(out/f"states-{start:03d}.mat", entries)
        if seconds is not None and time.monotonic()-started >= seconds:
            break
    return dict(first=first, stop=first+len(progress), settings=len(progress),
                channels=100*len(progress), mean_utility=progress)


def packets(pieces):
    """Enumerate a full, nonoverlapping bank of the newly generated exchanges."""
    from regeneration import primary as p

    files = {}
    for folder in pieces:
        entries = sorted(folder.glob("states-*.mat"))
        p.need(bool(entries), "Empty primary interval")
        for path in entries:
            first = int(path.stem.split("-")[1])
            p.need(path.name == f"states-{first:03d}.mat" and first not in files,
                   "Duplicate or noncanonical primary group")
            files[first] = path
    p.need(sorted(files) == list(range(0, 450, p.STEP)), "Missing primary group")
    return [files[i] for i in sorted(files)]


def collect(out, pieces):
    """Run primary.build with fresh MAT results in place of a second optimization."""
    from regeneration import primary as p
    from experiments import read_packet

    points = p.layout()[0]
    groups = packets(pieces)
    previous = {}
    for f in groups:
        start = int(f.stem.split("-")[1])
        rows = read_packet(f)
        p.need([row["id"] for row in rows] == list(range(start, min(start+p.STEP, len(points)))),
               "Incorrect primary MAT sequence")
        for row in rows:
            # SciPy reads column-major arrays. Recover contiguous batches before
            # the independent score check against the original in-memory run.
            for key in ("records", "w", "phase", "angle"):
                row[key] = p.np.ascontiguousarray(row[key])
            previous[int(row["id"])] = row
    seen, exports = [], []

    def recover(i):
        seen.append(i)
        item = previous[i]
        values = p.fields(item["records"])
        return dict(means=dict(utility=values["utility"].mean())), item

    def exported(path, entries):
        i = len(exports)
        p.need(path.name == groups[i].name, "MAT group ordering")
        start = int(path.stem.split("-")[1])
        p.need(len(entries) == min(p.STEP, len(points)-start) and
               all(row is previous[start+j] for j, row in enumerate(entries)), "MAT row identity")
        exports.append(path.name)

    # The complete public assembly is executed, including all geometry checks,
    # reselections, statistics and figures. Keep one copy of the MAT exchanges.
    with patch.object(p, "solve", recover), patch.object(p, "export", exported):
        p.build(out)
    p.need(seen == list(range(len(points))) and len(exports) == len(groups), "Primary coverage")
    for folder in pieces:
        p.need((out/"run.json").read_bytes() == (folder/"run.json").read_bytes(),
               "Mismatched primary protocol")
        for f in (folder/"scores").glob("batch-*.csv"):
            p.need((out/"scores"/f.name).read_bytes() == f.read_bytes(),
                   "MAT round-trip changed the in-memory primary scores: "+f.name)
    raw, winners = p.read_grid(out)
    changed = [int((row["source"] != i).sum()) for i, row in sorted(winners.items())]
    return dict(settings=len(raw), channels=100*len(raw), exchanges=len(groups),
                front_transfers=sum(changed[:390]), rear_transfers=sum(changed[390:]),
                changed_settings=sum(n > 0 for n in changed[:390]), plots=16)
