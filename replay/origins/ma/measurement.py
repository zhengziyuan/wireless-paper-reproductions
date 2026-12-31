"""Re-estimate a slow array when the observed user locations contain errors.

Use the same displacements as the motion experiment, with reversed timing.
The old channel supplies the unperturbed scoring data. The noisy observation
enters the statistical design only. No fading samples enter its objective.
"""
from __future__ import annotations

import json
import numpy as np

from channels import HERE, load_bank, require, population
from archive import historical, score, region
from sensitivity import moved_users, displacement, violations, settings
from metrics import interval


def experiment(record, bank, indices):
    n, m, k, p, a = settings(record)
    require((n, m, k, p, a) in [(6, 5, 100., 1., 2.), (4, 3, 100., 1., 2.)],
            "location panel")
    scales = np.asarray(indices)
    require(scales.ndim == 1 and len(set(indices)) == len(indices) and
            scales.dtype.kind in "iu" and scales.min() >= 1 and scales.max() <= 50,
            "distinct nonzero error indices")
    u,b,z = population(bank, n, m, range(50))
    unit,delta = displacement(n, 50)
    observed = [moved_users(u,b,z,unit,i/50.) for i in scales]
    directions = np.concatenate([v[0] for v in observed])
    gains = np.concatenate([v[1] for v in observed])
    rows = [dict(index=int(i), user=float(i/50.), antenna=float(i/1000.)) for i in scales]
    for mode in ("MRT","ZF"):
        fixed = np.asarray(record[mode]["positions"])
        nominal = np.asarray(record[mode]["mean"])
        design = historical(mode, n, directions, gains, k, p, a)
        for j, row in enumerate(rows):
            ids = slice(50*j, 50*(j+1))
            x = design["t"][ids]
            R = score(x,u,b,z,k,p,mode)[0].mean(axis=1)
            actual = fixed + row["antenna"]*delta
            A = score(actual,u,b,z,k,p,mode)[0].mean(axis=1)
            diagnostics = design["diagnostics"][ids]
            row[mode] = dict(commands=x.tolist(), first=design["s"][ids].tolist(),
                             objective=design["value"][ids].tolist(),
                             final=design["relative"][ids].tolist(),
                             moves=int(diagnostics[:,4].sum()),
                             support=float(diagnostics[:,0].max()),
                             primal=float(diagnostics[:,1].max()),
                             minimum_step=float(diagnostics[:,5].min()),
                             user=interval(R), antenna=interval(A),
                             user_gain=interval(R-nominal), antenna_gain=interval(A-nominal),
                             violation=violations(actual,region(n,a)))
    return rows


def read_rows(root, n):
    source = "p-100-30" if n == 6 else "k-4-40"
    data = json.loads((root/"results"/(source+".json")).read_bytes())
    zero = dict(index=0, user=0., antenna=0.)
    for mode in ("MRT","ZF"):
        s = interval(data[mode]["mean"])
        z = dict(mean=0., se=0.)
        t = np.asarray(data[mode]["positions"])
        zero[mode] = dict(user=s, antenna=s, user_gain=z, antenna_gain=z,
                          violation=violations(t,region(n,2.)))
    rows = [zero]
    for path in sorted((root/"errors").glob(f"n{n}-*.json")):
        rows.extend(json.loads(path.read_bytes()))
    require([r["index"] for r in rows] == list(range(51)), "complete position scan")
    return rows


if __name__ == "__main__":
    import argparse
    from recheck import read_key
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("n", type=int, choices=[4, 6])
    p.add_argument("index", type=int, choices=range(1,51))
    args = p.parse_args()
    key = "p-100-30" if args.n == 6 else "k-4-40"
    sample = experiment(read_key(key), load_bank(), [args.index])[0]
    saved = read_rows(HERE,args.n)[args.index]
    for name in ("MRT","ZF"):
        for mode in ("user","antenna"):
            print(name, mode, sample[name][mode])
            require(abs(saved[name][mode]["mean"]-sample[name][mode]["mean"]) < 1e-6,
                    "recomputed mean")
