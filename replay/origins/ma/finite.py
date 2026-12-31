"""Check finite-sample selection bias on the complete 3 by 3 grid."""
from __future__ import annotations
from itertools import permutations
from math import factorial

import numpy as np

from channels import load_bank, population, require, steering
from grids import sites
from metrics import interval
from archive import score


def rates(field):
    gram = field.conj().swapaxes(-1, -2)@field
    h2 = np.diagonal(gram, axis1=-1, axis2=-2).real
    cross = abs(gram)**2
    m = h2.shape[-1]
    j = np.arange(m)
    cross[..., j, j] = 0.
    mrt = np.log2(1+h2**2/(h2.sum(axis=-1, keepdims=True)+cross.sum(axis=-1))).sum(axis=-1)
    cost = np.diagonal(np.linalg.inv(gram), axis1=-1, axis2=-2).real
    require(cost.min() > 0, "full-rank realization")
    zf = np.log2(1.+1/(m*cost)).sum(axis=-1)
    return np.stack([mrt, zf], axis=2).mean(axis=1)


def ordered(case, bank, layouts, validation=1000):
    n = case["n"]
    m = n-1
    grid = sites(n, 3)
    all_ids = np.asarray(list(permutations(range(9), n)))
    sets = np.sort(all_ids, axis=1)
    require(len(all_ids) == (3024 if n == 4 else 60480), "ordered population")
    records = []
    for index in layouts:
        u, b, z = population(bank, n, m, [index])
        z2 = population(bank, n, m, [index], fresh=validation)[2]
        h = steering(grid, u[0])*np.sqrt(100*b[0])
        scores = []
        for j in range(0, len(all_ids), 500):
            arrays = all_ids[j:j+500]
            field = (h[arrays][:, None]+z)/np.sqrt(101)
            scores.append(rates(field))
        table = np.concatenate(scores)
        require(np.isfinite(table).all(), "ordered sample means")
        row = dict(layout=index)
        for j, mode in enumerate(("MRT", "ZF")):
            criterion = np.array(case[mode]["rows"][0]["index"][index])
            same = np.flatnonzero(np.all(sets == criterion, axis=1))
            count = factorial(n)
            require(len(same) == count, "all permutations of the chosen set")
            positions = [int(same[0]), int(same[table[same, j].argmax()]), int(table[:, j].argmax())]
            ids = all_ids[positions]
            require(np.array_equal(ids[0], criterion), "lexicographic order")
            def check(field):
                expanded = [np.repeat(v, 3, axis=0) for v in (u, b, field)]
                return score(grid[ids], *expanded, 100., 1., mode)[0].mean(axis=1)
            train = check(z)
            test = check(z2)
            error = float(abs(train-table[positions, j]).max())
            require(error <= 1e-7 and np.diff(train).min() >= -1e-7, "selected beam check")
            row[mode] = dict(index=ids.tolist(), train=train.tolist(), validation=test.tolist(),
                             agreement=error)
        records.append(row)
    return dict(n=n, layouts=records, count=len(all_ids), validation=validation)


if __name__ == "__main__":
    from channels import HERE
    import argparse
    import json
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("n", type=int, choices=[4, 6])
    p.add_argument("layout", type=int, choices=range(50))
    a = p.parse_args()
    case = json.loads((HERE/"grid"/f"n{a.n}.json").read_bytes())
    print(ordered(case, load_bank(), [a.layout]))
