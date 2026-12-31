"""Conditional ZF rate with an antenna-side spatial covariance.

Interfering columns are held fixed. We integrate over the remaining
independent desired column in its residual subspace. No user-space
Wishart substitution is made for a correlated row model.
"""
from __future__ import annotations
from functools import lru_cache

import numpy as np

from channels import require, channel, steering
from metrics import spatial


@lru_cache(maxsize=4)
def nodes(order):
    return np.polynomial.legendre.leggauss(order)


def transform(a, d, order=40):
    """X = sum |mu_i + sqrt(a_i) z_i|², d_i = |mu_i|², unit CN z_i.

    Return E log2(1+X), E(1/X) and the analytic omitted-tail bounds.
    Breaks keep the origin and the remote tail out of the finite rule.
    """
    require(a.shape == d.shape and a.ndim == 2 and a.shape[1] >= 2 and
            a.min() > 0 and d.min() >= 0 and np.isfinite(a+d).all(), "projected law")
    x, w = nodes(order)
    rate = np.zeros(len(a))
    inverse = np.zeros(len(a))
    breaks = [-42., -20., -12., -6., -3., 0., 3., 6., 12., 20., 30., 42., 60.]
    for lo, hi in zip(breaks, breaks[1:]):
        t = np.exp(.5*((hi-lo)*x+hi+lo))
        v = .5*(hi-lo)*w
        scale = t[None, :, None]
        field = scale*a[:, None, :]
        log_laplace = -np.sum(np.log1p(field) +
                              scale*d[:, None, :]/(1.+field), axis=2)
        rate += (-np.expm1(log_laplace))@(v*np.exp(-t))
        inverse += np.exp(log_laplace)@(v*t)
    rank = a.shape[1]
    small = np.exp(breaks[0])
    inv_tail = small + np.exp(-(rank-1)*breaks[-1])/((rank-1)*a.prod(axis=1))
    rate_tail = small*(a+d).sum(axis=1) + np.exp(-np.exp(6.))
    return rate/np.log(2.), inverse, rate_tail/np.log(2.), inv_tail


def projected(data, t, u, b, k, power, S, user):
    """QR null basis of H_-i and eigenmodes of Q^H S Q, one row per draw."""
    groups, draws, n, m = data.shape
    target = np.sqrt(k*b[:, user]/(1+k))*np.sqrt(power/m)
    mean = steering(t, u)[:, :, user]*target[:, None]
    diffuse = (power/m)*b[:, user]/(1+k)
    other = data[:, :, :, np.arange(m) != user]
    q = np.linalg.qr(other, mode="complete")[0][:, :, :, m-1:]
    adj = q.conj().swapaxes(-1, -2)
    evals, evecs = np.linalg.eigh(adj@S[:, None]@q)
    A = (q@evecs).conj().swapaxes(-1, -2)
    projected_mu = (A@mean[:, None, :, None])[..., 0]
    a = evals*diffuse[:, None, None]
    d = abs(projected_mu)**2
    check = float(np.max(abs(adj@other)))
    require(check <= 1e-9, "ZF subspace orthogonality")
    return a.reshape(groups*draws, -1), d.reshape(groups*draws, -1), check


def condition(t, u, b, z, kappa, power, kernel):
    """Averages of conditional rates and bounds for the observed interferer draws."""
    g, draws, n, m = z.shape
    if kernel == "iid":
        root = np.tile(np.eye(n), (g, 1, 1))
    else:
        root = spatial(t, kernel)[0]
    S = root@root
    data = channel(t, u, b, z, kappa, root)
    score = np.zeros((g, draws, 3))
    max_error = tail = orth = 0.
    witnesses = []
    for user in range(m):
        a, d, error = projected(data, t, u, b, kappa, power, S, user)
        r1, i1, _, _ = transform(a, d, 24)
        r2, i2, rt, it = transform(a, d, 48)
        delta = max(np.max(abs(r1-r2)), np.max(abs(i1/i2-1)))
        max_error = max(max_error, float(delta))
        orth = max(orth, error)
        tail = max(tail, float(np.max(rt)), float(np.max(it)))
        lower = np.log2(1.+1./i2)
        upper = np.log2(1.+np.sum(a+d, axis=1))
        require(np.all(lower <= r2+1e-10) and np.all(r2 <= upper+1e-10), "Jensen bounds")
        score += np.stack([lower, r2, upper], axis=-1).reshape(g, draws, 3)
        if user == 0:
            witnesses.append(dict(a=a[0].tolist(), d=d[0].tolist(),
                                  rate=float(r2[0]), inverse=float(i2[0])))
    require(max_error < 5e-9 and tail < 1e-10, "quadrature resolution")
    return dict(means=score.mean(axis=1).tolist(), abscissas=g*draws*m,
                quadrature=max_error, truncation=tail, nullspace=orth, examples=witnesses)


def mrt_moments(t, u, b, kappa, power, kernel):
    """Proper Gaussian fourth moments for the common MRT normalization.

    This approximates a log rate by a ratio of expectations. Distinct user
    columns are independent even when scatter within each column is correlated.
    """
    n = t.shape[1]
    m = b.shape[1]
    S = np.tile(np.eye(n), (len(t), 1, 1))
    if kernel != "iid":
        root = spatial(t, kernel)[0]
        S = root@root
    c = b/(1+kappa)
    mean = steering(t, u)*np.sqrt(kappa*c[:, None])
    Q = (mean.conj()*(S@mean)).sum(axis=1).real
    total = (abs(mean)**2).sum(axis=1)+n*c
    T = np.sum(S*S, axis=(1, 2))
    desired = total**2 + 2*Q*c + T[:, None]*c*c
    pair = Q[:, :, None]*c[:, None, :]
    inter = abs(mean.conj().swapaxes(1, 2)@mean)**2 + pair + pair.swapaxes(1, 2)
    inter += T[:, None, None]*c[:, :, None]*c[:, None, :]
    i = np.arange(m)
    inter[:, i, i] = 0.
    return np.log2(1+desired/(inter.sum(axis=2)+total.sum(axis=1)[:, None]/power)).sum(axis=1)
