"""Resolve the sparse update sequence to actual controls, then rescore all draws."""
from collections import Counter
import numpy as np

import exchange_loop as cycle
import grazing
from channels import NOISE
from model import TINY
from gather import prep
from report_receive import passes, residue
from review_reception import csv_text
from scope import load, near
from fresh_inputs import (candidates, changes, count, data, initial, key, need,
                          overlay, read, rows, save)

def trace(prior, base):
    """Identify the last control, its own origin and a single power ratio."""
    layouts = grazing.layout()[0]
    selected = {}

    def update(grid, family, records, bank):
        for r in records:
            i, j = key(r)
            label = int(r["label"])
            need(0 <= label < len(bank), "proposal ID")
            kind, control = bank[label]
            origin = int(r["origin"])
            need(kind == r["kind"] and key(control) == (origin, j)
                 and layouts[i].contains(layouts[origin]), "source and draw")
            factor = layouts[i].power / layouts[origin].power
            near(factor, float(r["scale"]), 1.e-13)
            selected[i, j] = (family, kind, control, factor)
        return overlay(grid, records)

    grid = update(base, "exchange", changes(prior), candidates(prior))
    for family in ("rounds", "merge"):
        path = data(prior, family)
        n = read(path/"assessment.json")["rounds"]
        for k in range(1, n+1):
            root = cycle.folder(path, k)
            bank = [("round", q) for q in cycle.trials(root)]
            grid = update(grid, family, rows(root/"updates.csv"), bank)
    return grid, selected


def controls(i, group, selected, bank):
    ids = np.array([int(q["source"]) for q in group])
    x, batch = grazing.recover(i, bank, ids)
    for j in range(1, len(group)+1):
        if (i, j) in selected:
            _, kind, raw, ratio = selected[i, j]
            _, (w, phase, angles) = prep(raw) if kind == "extra" else load(raw)
            batch[0][j-1] = w*np.sqrt(ratio)
            batch[1][j-1] = phase
            batch[2][j-1] = angles
    return x, batch


def physical(x, batch):
    """Another arithmetic path. Reuse array responses, not precomputed scores."""
    w, phase, angles = batch
    cache = x.channels(angles)
    need(grazing.stable(x, cache).all() and not x.archive, "nominal visibility")
    direct, bridge, panel, _ = cache
    f = direct + bridge @ (phase[:, :, None]*panel) if x.enabled else direct
    power = abs(f.conj().swapaxes(1, 2)@w)**2
    users = power[:, :x.k].copy()
    diag = np.arange(x.k)
    target = users[:, diag, diag]
    users[:, diag, diag] = 0.
    rate = np.log2(1.+target/(users.sum(axis=2)+NOISE)).sum(axis=1)
    sensing = power[:, x.k:].sum(axis=2)
    need(sensing.shape == (100, 66) and x.energy == 2., "target bins")
    overlap = sensing @ x.desired
    squared = np.square(sensing).sum(axis=1)
    need((squared > TINY).all(), "nonzero pattern")
    nmse = 1.-overlap**2/(x.energy*squared)
    control = dict(power_error=float(abs((abs(w)**2).sum(axis=(1, 2))-x.watts).max()),
                   modulus=float(abs(abs(phase)-1.).max()),
                   box=float(np.maximum(abs(angles)-x.limits, 0.).max()))
    need(max(control.values()) < 1.e-9, "power, phase and angle")
    return dict(utility=rate-x.rho*nmse, rate=rate, nmse=nmse), overlap, control


def run(args, out, prior, local):
    base = initial(data(prior, "screen"))
    final, selected = trace(prior, base)
    merge = data(prior, "merge")
    identity = count(final)
    need(identity["tests"] == read(merge/"assessment.json")["combined"], "terminal count")
    sources = Counter(v[0] for v in selected.values())
    sources["screen"] = identity["draws"]-len(selected)
    bank = grazing.complex_bank(sorted(p for name, p in local.items() if name.endswith(".mat")))
    need(len(bank) == len(final) == 390 and NOISE == .001, "joint settings and receiver noise")
    maxima, feasibility, tests = Counter(), Counter(), Counter()
    minima = dict(overlap=float("inf"), projected_overlap=float("inf"), cosine_b0=float("inf"))
    settings, deviations = [], []
    for i, (group, row) in enumerate(zip(final, rows(merge/"summary.csv"), strict=True)):
        x, batch = controls(i, base[i], selected, bank)
        actual, overlap, control = physical(x, batch)
        for k, v in control.items():
            feasibility[k] = max(feasibility[k], v)

        # Evaluate once more on whole batches, including changed draws that the
        # search originally rescored one at a time. Never use these to choose.
        reconstructed = {i: list(zip(*batch, strict=True))}
        d, _ = grazing.audit(i, reconstructed, np.full(100, i, int))
        minima["overlap"] = min(minima["overlap"], float(min(d["overlap"])))
        minima["projected_overlap"] = min(minima["projected_overlap"], float(min(overlap)))
        if x.b == 0:
            minima["cosine_b0"] = min(minima["cosine_b0"], float(min(d["cosine"])))
        need(min(d["overlap"]) > grazing.FLOOR, "sensing floor")

        metrics = dict(id=i)
        need(i == int(row["id"]) and x.rho == float(row["rho"]), "setting and weight")
        for quantity, observed in actual.items():
            expected = np.array([float(q[quantity]) for q in group])
            gap = float(abs(observed-expected).max())
            delta = float(abs(d[quantity]-expected).max())
            maxima[quantity] = max(maxima[quantity], gap)
            maxima["batch_"+quantity] = max(maxima["batch_"+quantity], delta)
            need(np.isfinite(gap+delta) and max(gap, delta) < 1.e-8, "physical "+quantity)
            metrics[quantity] = float(observed.mean())
            metrics[quantity+"_se"] = float(observed.std(ddof=1)/np.sqrt(x.size))
        for k, v in metrics.items():
            if k == "id":
                continue
            gap = abs(float(row["final_"+k])-v)
            need(gap < 1.e-8, "independent mean and standard error")
            maxima["summary"] = max(maxima["summary"], gap)
        settings.append(metrics)
        for j, expected in enumerate(group):
            observed = {k: v[j] for k, v in d.items()}
            now = passes(observed)
            tests.update(now)
            before, after = residue(expected), residue(observed)
            for k, a, b in zip(("ordinary", "side", "probe"), before, after, strict=True):
                maxima[k] = max(maxima[k], abs(a-b))
            if now != passes(expected):
                deviations.append(dict(id=i, seed=j+1, saved=before, batch=after))
    save(out, "physics.csv", csv_text(settings))
    save(out, "classification.json", deviations)
    return dict(settings=len(settings), draws=identity["draws"], origins=dict(sources),
                tests=dict(tests), classification_changes=len(deviations), minimum=minima,
                feasibility=dict(feasibility), maximum=dict(maxima))
