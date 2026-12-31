"""Paired scientific summaries without reference values in the solver."""
from __future__ import annotations

import numpy as np
from scipy.special import j0

from channels import require, lattice
from archive import score


def spatial(t, kernel):
    delta = t[:, None, :, :] - t[:, :, None, :]
    r = np.linalg.norm(delta, axis=-1)
    s = j0(2*np.pi*r) if kernel == "bessel" else np.sinc(2*r)
    w, v = np.linalg.eigh(s)
    require(kernel in ("bessel", "sinc") and w.min() > 0, "covariance PSD")
    root = (v*np.sqrt(w[:, None, :]))@v.swapaxes(1, 2)
    e = float(abs(root@root - s).max())
    require(e <= 2e-12, "square root")
    return root, e, float(w.min())


def converge(res, u, b, z, k, power, mode, correlated=False):
    """All genuinely executed positions. The initialization is entry zero."""
    t = np.array(res["trace"]["positions"])
    steps, g, n, _ = t.shape
    m = b.shape[1]
    l = z.shape[1]
    sets = ["iid", "bessel", "sinc"] if correlated else ["iid"]
    result = dict(actual=np.array(res["trace"]["actual"]).mean(axis=1).tolist(),
                  lower=np.array(res["trace"]["lower"]).mean(axis=1).tolist())
    err = leak = root_error = 0.
    minimum = 1.
    for kernel in sets:
        mean = []
        se = []
        one = []
        subset = []
        for start in range(0, steps, 8):
            ts = t[start:start+8].reshape(-1, n, 2)
            index = np.arange(len(ts)) % g
            s = None
            if kernel != "iid":
                s, e, d = spatial(ts, kernel)
                root_error = max(e, root_error)
                minimum = min(minimum, d)
            r, a, h = score(ts, u[index], b[index], z[index], k, power, mode, s)
            err = max(err, a)
            leak = max(leak, h)
            values = r.reshape(-1, g, l)
            mcs = values.mean(axis=2)
            mean.extend(mcs.mean(axis=1).tolist())
            se.extend((mcs.std(axis=1, ddof=1)/np.sqrt(g)).tolist())
            one.extend(values[:, :, -1].mean(axis=1).tolist())
            if correlated:
                subset.extend(mcs[:, g//2:].mean(axis=1).tolist())
        result[kernel] = dict(mean=mean, se=se, last=one, second_half=subset)
    return dict(curves=result, power_error=err, leak=leak, root_error=root_error,
                smallest_eigenvalue=minimum, samples=len(sets)*steps*g*l,
                terminal=t[-1].tolist())


def interval(x):
    a = np.asarray(x)
    require(a.ndim == 1 and len(a) >= 2, "clustered standard error")
    return dict(mean=float(a.mean()), se=float(a.std(ddof=1)/np.sqrt(len(a))))
