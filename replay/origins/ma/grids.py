"""Grid extension on recovered layouts, separate from the full earlier searches.

Exhaust all unordered sets at D=3,4. At larger D the deployable search
uses best feasible one-element moves and never scores a fading sample.
"""
from __future__ import annotations
from itertools import combinations, permutations

import numpy as np

from channels import load_bank, population, require, steering, lattice
from archive import inspect_feasible, score, bm
from accelerate import Geometry, Criterion, refine
from metrics import interval

TIE = 1e-11
MAX_PASSES = 80


def bounds(n):
    require(n in (4, 6), "grid panel")
    return (np.array([1.6, 1.6]), np.zeros(2)) if n == 4 else (
            np.array([1.6, 2.0]), np.array([0., .4]))


def sites(n, D):
    extent, center = bounds(n)
    x = np.linspace(-1., 1., D)
    ij = np.array(np.meshgrid(x, x, indexing="ij")).reshape(2, -1).T
    return center + ij*extent


def objectives(t, u, b, mode):
    """t has shape layouts × candidates × antennas × 2."""
    g, size, n, _ = t.shape
    m = n-1
    length = 100.
    h = np.exp(2j*np.pi*(t@u[:, None].swapaxes(-1, -2)))
    gram = h.conj().swapaxes(-1, -2)@h
    if mode == "MRT":
        coeff = (2*length+1)/(1+length)**2
        top = b**2*(n*n+n*coeff)
        products = b[:, :, None]*b[:, None]
        k = np.arange(m)
        products[:, k, k] = 0.
        terms = (length/(1+length))**2*abs(gram)**2+n*coeff
        bottom = n*b.sum(axis=1)[:, None, None] + (products[:, None]*terms).sum(axis=3)
        return np.log2(1+top[:, None]/bottom).sum(axis=2)
    require(mode == "ZF", "mode")
    A = np.linalg.inv((np.eye(m)+(length/n)*gram)/(1+length))
    diag = np.diagonal(A, axis1=2, axis2=3).real
    return np.log2(1+(b[:, None]/m)/diag).sum(axis=2)


def continuous(n, u, b, mode):
    box, center = bounds(n)
    geo = Geometry(n, box)
    positions, logs = [], []
    for users, gain in zip(u, b):
        f = Criterion(mode, n, users, gain, 100., 1.)
        options = [refine(f, geo, lattice(n, a)) for a in (.5, 1.6)]
        evaluations = [f(x.ravel())[0] for x, _ in options]
        chosen = int(np.argmax(evaluations))
        result, note = options[chosen]
        positions.append(result+center)
        logs.append(dict(chosen=chosen, objective=evaluations[chosen],
                         trials=[v for x, v in options]))
    t = np.asarray(positions)
    inspect_feasible(t-center, box, .5, 1e-8)
    d = objectives(t[:, None], u, b, mode)[:, 0]
    require(np.max(abs(d-[r["objective"] for r in logs])) < 1e-8, "center translation")
    return t, logs


def exact(n, D, u, b, mode):
    require(D in (3, 4), "coarse grid")
    grid = sites(n, D)
    sets = np.array(list(combinations(range(len(grid)), n)))
    i, j = np.triu_indices(n, 1)
    sep = np.linalg.norm(grid[sets[:, i]]-grid[sets[:, j]], axis=-1)
    choices = sets[np.min(sep, axis=1) >= .5-1e-12]
    values = []
    for a in range(0, len(choices), 128):
        x = grid[choices[a:a+128]]
        t = np.broadcast_to(x, (len(u), *x.shape))
        values.append(objectives(t, u, b, mode))
    scores = np.concatenate(values, axis=1)
    threshold = scores.max(axis=1)-TIE
    tied = scores >= threshold[:, None]
    idx = tied.argmax(axis=1)
    selected = choices[idx]
    return selected, dict(tested=len(choices), multiplicity=tied.sum(axis=1).tolist(),
                          discrepancy=float(np.max(scores.max(axis=1)-scores[np.arange(len(u)), idx])))


def rounded(grid, positions):
    distance = np.sum((grid[None, None]-positions[:, :, None])**2, axis=-1)
    spacing = np.sum((grid[:, None]-grid[None])**2, axis=-1)
    idx = []
    for j in range(positions.shape[1]):
        eligible = np.ones_like(distance[:, 0], bool)
        for used in idx:
            eligible &= spacing[used] >= .25-1e-12
        require(eligible.any(axis=1).all(), "nearest feasible assignment")
        idx.append(np.where(eligible, distance[:, j], np.inf).argmin(axis=1))
    return np.stack(idx, axis=1)


def local_search(grid, seed, u, b, mode):
    idx = seed.copy()
    n = idx.shape[1]
    g = len(idx)
    score_now = objectives(grid[idx][:, None], u, b, mode)[:, 0]
    initial = score_now.copy()
    distance = np.sum((grid[:, None]-grid[None])**2, axis=-1)
    passes = np.zeros(g, int)
    total = np.zeros(g, int)
    waiting = np.ones(g, bool)
    for sweep in range(1, MAX_PASSES+1):
        rows = np.flatnonzero(waiting)
        passes[rows] = sweep
        waiting[:] = False
        for j in range(n):
            old = idx[rows]
            candidates = np.tile(grid[old][:, None], (1, len(grid), 1, 1))
            candidates[:, :, j] = grid
            feasible = distance[old[:, np.arange(n) != j]].min(axis=1) >= .25-1e-12
            scores = objectives(candidates, u[rows], b[rows], mode)
            scores[~feasible] = -np.inf
            best = scores.max(axis=1)
            arg = (scores >= best[:, None]-TIE).argmax(axis=1)
            value = scores[np.arange(len(rows)), arg]
            improve = value > score_now[rows]+TIE
            targets = rows[improve]
            idx[targets, j] = arg[improve]
            score_now[targets] = value[improve]
            total[targets] += 1
            waiting[targets] = True
        if not waiting.any():
            break
    require(np.min(score_now-initial) >= -1e-9, "grid move ascent")
    return idx, dict(max_passes=int(passes.max()), moves=int(total.sum()),
                     cap=int(waiting.sum()), initial=initial.tolist())


def compute(n, bank):
    u, b, z = population(bank, n, n-1, range(50))
    result = dict(n=n)
    box, center = bounds(n)
    for mode in ("MRT", "ZF"):
        anchor, records = continuous(n, u, b, mode)
        base = score(anchor, u, b, z, 100., 1., mode)[0].mean(axis=1)
        designs = {}
        rows = []
        for D in range(3, 19 if n == 4 else 13):
            grid = sites(n, D)
            if D <= 4:
                idx, checks = exact(n, D, u, b, mode)
            else:
                seed = rounded(grid, anchor)
                candidates = [seed]
                for prev, y in designs.items():
                    if (D-1)%(prev-1) == 0:
                        ratio = (D-1)//(prev-1)
                        mapped = (y//prev*D+y%prev)*ratio
                        require(abs(grid[mapped]-sites(n, prev)[y]).max() < 1e-12,
                                "nested grid mapping")
                        candidates.append(mapped)
                ids = np.stack(candidates, axis=1)
                values = objectives(grid[ids], u, b, mode)
                start = ids[np.arange(len(u)), values.argmax(axis=1)]
                idx, checks = local_search(grid, start, u, b, mode)
            designs[D] = idx
            deployed = grid[idx]
            inspect_feasible(deployed-center, box)
            design = objectives(deployed[:, None], u, b, mode)[:, 0]
            rates = score(deployed, u, b, z, 100., 1., mode)[0].mean(axis=1)
            rows.append(dict(D=D, exact=D<=4, objective=design.tolist(), mean=rates.tolist(),
                             index=idx.tolist(), checks=checks, gain=interval(rates-base)))
        result[mode] = dict(continuous=anchor.tolist(), trials=records, mean=base.tolist(), rows=rows)
    return result


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, choices=[4, 6])
    a = parser.parse_args()
    q = compute(a.n, load_bank())
    for mode in ("MRT", "ZF"):
        print(mode, np.mean(q[mode]["mean"]))
        for row in q[mode]["rows"]:
            print(row["D"], np.mean(row["mean"]), "exact" if row["exact"] else "local")
