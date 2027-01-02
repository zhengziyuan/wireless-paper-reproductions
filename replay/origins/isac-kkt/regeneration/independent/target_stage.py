"""Run independent destination searches and verify the joined MAT bank."""
from __future__ import annotations

from dataclasses import asdict
import json
from unittest.mock import patch


class Primary:
    """Logical primary folder whose unmodified MAT groups live in separate intervals."""
    def __init__(self, summary, exchanges):
        self.summary = summary
        self.exchanges = exchanges

    def __truediv__(self, label):
        return self.summary/label

    def glob(self, pattern):
        if pattern != "states-*.mat":
            raise ValueError(pattern)
        return self.exchanges


def read_if(loader, path, name):
    return loader(path) if (path/name).is_dir() else {}


def piece(out, first, stop, primary, exchanges):
    from run_refinement import ORDER, rebuild, need
    from transfer_audit import read_trials

    need(0 <= first < stop <= len(ORDER), "Target interval")
    selection = ORDER[first:stop]
    rebuild(Primary(primary, exchanges), out, selection, True)
    trials = read_if(read_trials, out, "scores")
    return dict(first=first, stop=stop, settings=len(selection), changed_settings=len(trials),
                channels=sum(len(v["seed"]) for v in trials.values()))


def packet_files(parts, tag):
    import numpy as np
    from improve import MEASURES, layout, need
    from scipy.io import loadmat

    points = layout()[0]
    entries = {}
    offset = {"before": 2000, "after": 3000}[tag]
    for folder in parts:
        for f in sorted((folder/"exchange").glob(tag+"-*.mat")):
            obj = loadmat(f, simplify_cells=True)
            need(tuple(obj["keys"]) == MEASURES, "Target MAT fields")
            items = obj["jobs"]
            for item in items if isinstance(items, list) else [items]:
                i = int(item["id"])-offset
                need(0 <= i < 390 and i not in entries, "Target exchange ID")
                p = points[i]
                need(np.array_equal(np.ravel(item["config"]), p.vector()), "Target configuration")
                rows = np.ascontiguousarray(item["records"]).reshape(-1, len(MEASURES))
                m = len(rows)
                item["records"] = rows
                item["w"] = np.ascontiguousarray(item["w"]).reshape(m, p.m, p.m+p.k)
                item["phase"] = np.ascontiguousarray(item["phase"]).reshape(m, 36)
                item["angle"] = np.ascontiguousarray(item["angle"]).reshape(m, 6)
                entries[i] = item
    return entries


def verify_state(p, packet, trial, prefix):
    import numpy as np
    from improve import core_metrics, check_geometry, MEASURES, need

    state = tuple(packet[k] for k in ("w", "phase", "angle"))
    ids = trial["seed"]
    x = p.active(ids)
    measured = core_metrics(ids, x.diagnostics(*state))
    check_geometry(measured)
    maximum = 0.
    for j, key in enumerate(MEASURES):
        target = ids if key == "seed" else trial[prefix+"_"+key]
        need(np.array_equal(target, packet["records"][:, j]), "Target MAT metric "+key)
        error = np.max(abs(measured[key]-target)/np.maximum(1., abs(target)))
        need(error <= 2.e-7, "Target physical metric "+key)
        maximum = max(maximum, float(error))
    return state, maximum


def collect(out, primary, exchanges, parts):
    """Only the already solved transfer calls are replaced by fresh-state readers."""
    import numpy as np
    import run_refinement as r
    from improve import inherit, layout, need
    from rescan import load_signals
    from transfer_audit import read_trials, source_sample
    from transfer_charts import verify
    from regeneration.rebuild import previous_bank

    old, new = (packet_files(parts, tag) for tag in ("before", "after"))
    trials, examples, signals, assigned = {}, {}, {}, set()
    for folder in parts:
        policy = json.loads((folder/"policy.json").read_bytes())
        ids = policy["settings"]
        need(policy["joint"] == asdict(r.JOINT) and ids and
             list(r.ORDER[r.ORDER.index(ids[0]):][:len(ids)]) == ids and
             not assigned.intersection(ids), "Transfer interval policy")
        assigned.update(ids)
        values = read_if(read_trials, folder, "scores")
        subset = read_if(source_sample, folder, "examples")
        powers = read_if(load_signals, folder, "signals")
        need(set(values) == set(subset) and set(powers) <= set(values) <= set(ids),
             "Transfer scores and witnesses")
        trials.update(values)
        examples.update(subset)
        signals.update(powers)
    need(assigned == set(r.ORDER) and set(old) == set(new) == set(trials),
         "All target intervals and exchanges")
    seen, errors = [], []

    def recover(i, raw, pool, bank):
        seen.append(i)
        starting = inherit(i, bank, pool)
        if starting is None:
            need(i not in trials, "Unchanged setting has a trial")
            return None
        trial = trials[i]
        pos, src, _, _, expected = starting
        need(np.array_equal(src, trial["source"]) and
             np.array_equal(pos+1, trial["seed"]), "Source and draw")
        p = layout()[0][i]
        prior, a = verify_state(p, old[i], trial, "before")
        _, b = verify_state(p, new[i], trial, "after")
        errors.extend((a, b))
        need(all(np.array_equal(u, v) for u, v in zip(prior, expected, strict=True)),
             "Destination state must start at the exact rescaled primary winner")
        sample = dict(examples[i])
        change = trial["after_utility"]-trial["before_utility"]
        note = dict(n=len(pos), gain=float(change.mean()),
                    safeguards=sample.pop("safeguards"), sample=sample)
        return trial, old[i], new[i], note

    with patch.object(r, "one", recover):
        r.rebuild(Primary(primary, exchanges), out, r.ORDER, False)
    need(tuple(seen) == r.ORDER, "Target pass order")
    rebuilt, powers = read_trials(out), load_signals(out)
    need(set(rebuilt) == set(trials) and set(powers) == set(signals), "Transfer join keys")
    for i, rows in trials.items():
        need(all(np.array_equal(rebuilt[i][k], v) for k, v in rows.items()), "Transfer join")
    for i, values in signals.items():
        need(np.array_equal(powers[i], values), "Transfer power round trip")
    incoming = previous_bank(primary, out)
    return dict(settings=len(incoming), changed_settings=len(trials),
                channels=sum(len(v["seed"]) for v in trials.values()),
                max_scaled_error=max(errors), plots=verify(out))
