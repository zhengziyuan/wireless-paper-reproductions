"""Numerically test the derivative before changing any search policy."""
from __future__ import annotations
import numpy as np

from accelerate import Criterion, Geometry, refine, LN2
from channels import load_bank, population, lattice, require
from archive import bm, region


def compare_gradient(bank):
    out = []
    for n, m in ((4, 3), (6, 5), (8, 7), (6, 1)):
        for kappa, power in ((.01, 1.), (6., 1.), (100., 1.), (1000., 10**(-2.1))):
            u, b, _ = population(bank, n, m, [0, 6, 39])
            t = np.tile(lattice(n, 1.5), (len(u), 1, 1))
            t += np.random.default_rng([20261231, n, m]).uniform(-.13, .13, t.shape)
            for method in ("MRT", "ZF"):
                calc = bm.stats_mrt if method == "MRT" else bm.stats_zf
                expected = calc(t, None, u, b*power, kappa)
                local = np.zeros_like(t)
                if m > 1:
                    for i in range(n):
                        f, g, _, a = calc(t, i, u, b*power, kappa)
                        require(abs(f-expected).max() <= 1e-9, "touching minorant")
                        local[:, i] = g if a is None else (g/a[:, :, None]).sum(axis=1)/LN2
                value = slope = fd = translation = 0.
                for j in range(len(u)):
                    test = Criterion(method, n, u[j], b[j], kappa, power)
                    x = t[j].ravel()
                    v, w = test(x)
                    value = max(value, abs(v-expected[j]))
                    slope = max(slope, np.max(abs(w - local[j].ravel())))
                    translation = max(translation, np.max(abs(w.reshape(n, 2).sum(axis=0))))
                    for direction, exact in zip(np.eye(2*n), w):
                        def sample(a):
                            return test(x + a*direction)[0]
                        step = 1e-5
                        est = ((sample(-2*step)-sample(2*step))
                               +8*(sample(step)-sample(-step)))/(12*step)
                        fd = max(fd, abs(exact-est))
                require(value < 2e-10 and slope < 5e-8 and translation < 1e-8
                        and fd < 2e-5, f"derivative check {value} {slope} {translation} {fd}")
                out.append(dict(n=n, m=m, kappa=kappa, power=power, method=method,
                                entries=len(u)*n*2, difference=float(fd), value=float(value),
                                minorant=float(slope), translation=float(translation)))
    return out


if __name__ == "__main__":
    rows = compare_gradient(load_bank())
    print(sum(x["entries"] for x in rows), "directional derivatives")
    print({k: max(x[k] for x in rows) for k in ("difference", "value", "minorant", "translation")})
