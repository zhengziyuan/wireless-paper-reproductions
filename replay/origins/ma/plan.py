"""Design settings and duplicate figure slots pinned before evaluation."""
from __future__ import annotations

from channels import require


def plan():
    profiles = {}
    def add(name, n, m, k, power=1., aperture=2., pitch=None, trace=0, spatial=False,
            fixed=False):
        require(name not in profiles, "slot ID")
        profiles[name] = dict(n=n, m=m, kappa=k, power=power, aperture=aperture,
                              pitch=aperture if pitch is None else pitch, trace=trace,
                              spatial=spatial, fixed=fixed)

    for k in (6, 100):
        for dbm in range(9, 34, 3):
            add(f"p-{k}-{dbm}", 6, 5, k, 10**((dbm-30)/10), trace=600 if dbm == 30 else 0,
                fixed=True)
        for n in (4, 6):
            for j in range(5, 14):
                add(f"a-{n}-{k}-{j}", n, n-1, k, aperture=j/10)
        for n in (6, 8):
            for m in range(1, n):
                if (n, m) != (6, 5):
                    add(f"m-{n}-{k}-{m}", n, m, k, fixed=True)
    for n in (4, 6):
        for db in range(-20, 31, 5):
            if (n, db) == (6, 20):
                continue
            spatial = n == 6 and db in (5, 10, 15)
            add(f"k-{n}-{db+20}", n, n-1, 10**(db/10), trace=600 if spatial else 0,
                spatial=spatial, fixed=True)
    for db in (5, 10, 15):
        add(f"s-8-{db}", 8, 5, 10**(db/10), trace=600, spatial=True)
    # Matched control for the alternative ZF area convention.
    for n in (4, 6):
        for k in (6, 100):
            for j in range(5, 14):
                add(f"pitch-{n}-{k}-{j}", n, n-1, k, aperture=2., pitch=j/10)
    return profiles


def axes(f):
    if f in (3, 4):
        return {k: [(i, f"p-{k}-30") for i in range(1, 601)] for k in (6, 100)}
    if f in (5, 6):
        k = 100 if f == 5 else 6
        return {6: [(j, f"p-{k}-{j}") for j in range(9, 34, 3)]}
    if f in (7, 8):
        n = 6 if f == 7 else 4
        return {n: [(j, "p-100-30" if (n, j) == (6, 20) else f"k-{n}-{j+20}")
                    for j in range(-20, 31, 5)]}
    if f in (9, 10):
        n = 6 if f == 9 else 4
        return {k: [(j/10, f"a-{n}-{k}-{j}") for j in range(5, 14)] for k in (6, 100)}
    if f in (11, 12):
        k = 100 if f == 11 else 6
        return {n: [(m, f"p-{k}-30" if (n, m) == (6, 5) else f"m-{n}-{k}-{m}")
                    for m in range(1, n)] for n in (6, 8)}
    if f in (13, 14, 15, 16):
        return {db: [(j, f"s-8-{db}" if f <= 14 else f"k-6-{db+20}")
                     for j in range(1, 601)] for db in (5, 10, 15)}
    raise ValueError(f)
