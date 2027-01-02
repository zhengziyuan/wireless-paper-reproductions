"""Reconstruct the first selection and both new optimization queues."""
import csv
import io
import numpy as np

from regeneration import rebuild
import gather
import grazing
import scope
from fresh_inputs import count, need, ordered, save


class Shards:
    """Expose run-*.json from disjoint user-selected local intervals."""
    def __init__(self, files):
        self.files = files

    def __truediv__(self, name):
        return self.files[name]


def run(args, out, prior, local):
    # The local search is upstream. Do not use a saved selection.csv, any
    # previous angular continuation result, or plot data to decide a winner.
    protocol = rebuild.protocol(args.primary)
    previous = rebuild.previous_bank(args.primary, args.transfer)
    files = {i: local[f"run-{i:03d}.json"] for i in range(390)}
    evidence, matrices = rebuild.collect(files, previous, protocol["steps"], True)
    runs, signals, _, _ = evidence
    winners = rebuild.choose_available(runs, signals)
    save(out, "selection.csv", rebuild.sources(winners))
    save(out, "run.json", (args.primary/"run.json").read_text("utf8"))

    bank = {i: list(zip(*arrays, strict=True)) for i, arrays in matrices.items()}
    requested, base = gather.rows(Shards(local))
    extra = []
    for r in requested:
        i, seed = r["id"], r["seed"]
        extra.append(dict(id=i, seed=seed, reason=r["reason"], steps=r["steps"],
                          group=r["group"], config=gather.layout()[0][i].vector(),
                          state=gather.coordinates(bank[i][seed-1])))
    need(gather.verify_initial(ordered(extra), Shards(local)) == base,
         "independent extension initialization")
    gather.save(out/"extension", base, extra)

    grid, incoming = [], []
    max_difference = {k: 0. for k in ("utility", "rate", "nmse")}
    for i in range(390):
        # Same candidate on every user's data for this channel. The packet
        # is used directly here, without another full set of MAT files.
        metrics, packet = grazing.audit(i, bank, winners[i]["source"])
        for k in max_difference:
            diff = float(np.max(abs(metrics[k]-winners[i][k])))
            need(np.isfinite(diff) and diff < 2.e-7, "physical selection: "+k)
            max_difference[k] = max(diff, max_difference[k])
        body = grazing.serialize(metrics)
        save(out/"selected", f"draws-{i:03d}.csv", body)
        values = list(csv.DictReader(io.StringIO(body)))
        grid.append(values)
        for j, r in enumerate(values):
            trigger = scope.screen(r)
            if trigger == "skip":
                continue
            z = tuple(packet[k][j] for k in ("w", "phase", "angle"))
            row = dict(id=i, seed=j+1, source=int(r["source"]), why=trigger,
                       state=scope.coordinates(z))
            scope.compare(row, r)
            incoming.append(row)
    status = count(grid)
    need(status["draws"]-status["tests"]["clear"] == len(incoming), "all triggered draws")
    for index, part in scope.groups(ordered(incoming)):
        save(out/"starts", f"group-{index:03d}.json", part)
    return dict(settings=len(runs), local=base["total"], additional=len(extra),
                destination=len(incoming), peak_physical_error=max_difference, **status)
