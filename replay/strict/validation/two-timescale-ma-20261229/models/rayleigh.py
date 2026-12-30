"""Same-geometry Monte Carlo rates for independent and J0-correlated scattering."""
import numpy as np
from scipy.special import j0

from physics import channel, herm, mobile, scenario, diag, LN2


def spatial(x):
    """Principal covariance root for the row dimension of each channel."""
    x = np.asarray(x, float)
    delta = x[..., :, None, :] - x[..., None, :, :]
    cov = j0((2*np.pi)*np.linalg.norm(delta, axis=-1))
    val, vec = np.linalg.eigh(cov)
    if val.min() <= 0:
        raise ValueError('Nonpositive spatial eigenvalue, no spectral clipping applied')
    root = (vec*np.sqrt(val)[..., None, :]) @ vec.swapaxes(-1, -2)
    assert np.max(abs(root @ root - cov)) < 1e-11
    return cov, root, val


def moments(t, sc):
    """Ratio of expected received powers for MRT, separately from E[sum rate].

    H has already been divided by the receiver noise standard deviation.
    For u != v, the cross term contains both mean / covariance terms and
    tr(C_u C_v). For u == v, add the remaining self-channel fourth moment.
    """
    direction, gain, k, _ = sc
    t = np.asarray(t, float)
    cov, _, _ = spatial(t)
    n = t.shape[-2]
    scatter = gain / (1 + k)
    mean = np.exp(2j*np.pi*(t @ direction.T))*np.sqrt(k*scatter)
    gram = herm(mean) @ mean
    terms = np.real(diag(herm(mean) @ (cov @ mean)))
    trace = (cov**2).sum(axis=(-1, -2))
    cross = abs(gram)**2 + (terms[..., :, None]*scatter + scatter[:, None]*terms[..., None, :])
    cross += trace[..., None, None]*np.outer(scatter, scatter)
    signal = (n*gain)**2 + 2*terms*scatter + trace[..., None]*scatter**2
    ix = np.arange(len(gain))
    cross[..., ix, ix] = 0
    noise_and_interference = n*gain.sum() + cross.sum(axis=-1)
    return np.log1p(signal/noise_and_interference).sum(axis=-1) / LN2


def fast_rate(h, mode):
    """Unit transmit power and receiver noise variance, with no power reallocation."""
    if mode == 'MRT':
        gram = herm(h) @ h
        main = np.real(diag(gram)).copy()
        denominator = main.sum(axis=-1, keepdims=True)
        ix = np.arange(h.shape[-1])
        gram[..., ix, ix] = 0
        snr = main**2/(denominator + (abs(gram)**2).sum(axis=-1))
    elif mode == 'ZF':
        # |H^H V|_uu = 1 and ||v_u||^2 = ||row_u(R^{-1})||^2, H = QR.
        m = h.shape[-1]
        r = np.linalg.qr(h, mode='r')
        upper = np.zeros_like(r)
        for i in range(m-1, -1, -1):
            upper[..., i, i] = 1 / r[..., i, i]
            if i+1 < m:
                v = r[..., i:i+1, i+1:] @ upper[..., i+1:, i+1:]
                upper[..., i, i+1:] = -v[..., 0, :] / r[..., i, i, None]
        snr = 1/(m*(abs(upper)**2).sum(axis=-1))
    else:
        raise ValueError(mode)
    return np.log1p(snr).sum(axis=-1)/LN2


def series(t, sc, mode, block=6):
    """One row per initial or accepted geometry. Use all 1,000 draws in every row."""
    t = np.asarray(t, float)
    direction, gain, kappa, z = sc
    assert t.ndim == 3 and z.shape == (1000, t.shape[1], len(gain))
    assert t.shape[2] == 2 and len(t) > 0
    values = np.empty((len(t), 2))
    root_min = np.inf
    scale = np.sqrt(gain/(1+kappa))
    for i in range(0, len(t), block):
        group = t[i:i+block]
        cov, root, eig = spatial(group)
        root_min = min(float(eig.min()), root_min)
        mean = np.sqrt(kappa)*np.exp(2j*np.pi*(group @ direction.T))
        for j in range(2):
            random = z if j == 0 else root[:, None] @ z
            h = (mean[:, None] + random) * scale
            row = fast_rate(h, mode)
            assert np.isfinite(row).all() and row.shape == (len(group), 1000)
            values[i:i+len(group), j] = row.mean(axis=1)
            if i+len(group) == len(t):
                full = mobile(h[-1], 1., mode)[0]
                assert abs(row[-1] - full).max() < 1e-8
    return values, root_min
