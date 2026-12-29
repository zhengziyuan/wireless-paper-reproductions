"""Independent angular-coordinate replay for the MIS communications panels.

All SNRs are linear. Phases are represented by [real, imaginary] pairs.
Azimuth is measured in degrees. No figure data are used to select phases.
"""
from pathlib import Path
import json
import math
import numpy as np

HERE = Path(__file__).resolve().parent
GATE = 1e-6
RHO = .01


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read(p):
    def unique(pairs):
        data = dict(pairs)
        require(len(data) == len(pairs), 'duplicate field')
        return data

    def reject(token):
        raise ValueError('nonfinite ' + token)
    return json.loads(Path(p).read_text(encoding='utf8'), object_pairs_hook=unique, parse_constant=reject)


def schedule(start):
    require(type(start) is int and 1 <= start <= 6000, 'invalid start')
    value = (100, 325, 550, 775, 1000)[(start - 1) % 5]
    seq = []
    while value >= 1e-3:
        seq.append(value)
        value *= .5
    return seq


def complex_column(pairs):
    xy = np.asarray(pairs, float).reshape((-1, 2))
    z = xy[:, 0] + 1j * xy[:, 1]
    require(np.all(np.abs(np.abs(z) - 1) <= 1e-11), 'phase domain')
    return z


def positions(first, second):
    rows, cols = first
    h, w = second
    require(0 < rows and 0 < cols and 0 <= h <= rows and 0 <= w <= cols, 'aperture size')
    if h == 0 or w == 0:
        return np.empty((1, 0), dtype=int)
    # Columns of each row follow one another in the flattened element list.
    indices = np.arange(rows * cols).reshape(rows, cols)
    windows = np.lib.stride_tricks.sliding_window_view(indices, (h, w))
    return windows.reshape(-1, h * w)


def response(first, azimuth):
    rr, cc = np.indices(first)
    a = np.radians(np.asarray(azimuth, float)).reshape(-1, 1)
    distance = (np.cos(a) * rr.ravel() + np.sin(a) * cc.ravel()) * np.sin(np.pi / 4)
    return np.exp(1j * np.pi * distance)


def aperture(state):
    first, second = state['ms1'], state['ms2']
    phi, theta = map(complex_column, (state['phi'], state['theta']))
    require(len(phi) == math.prod(first) and len(theta) == math.prod(second), 'element count')
    ix = positions(first, second)
    weight = np.tile(phi, (len(ix), 1))
    weight[np.arange(len(ix))[:, None], ix] *= theta
    return weight, ix


def patterns(state, azimuth):
    weight, _ = aperture(state)
    return RHO * np.abs(response(state['ms1'], azimuth) @ weight.T)**2


def simplex(z):
    """Solve the sum-one scalar equation independently by bisection."""
    lo = np.min(z, axis=1, keepdims=True) - 1
    hi = np.max(z, axis=1, keepdims=True)
    for _ in range(65):
        midpoint = (lo + hi) / 2
        high_mass = np.maximum(z - midpoint, 0).sum(axis=1, keepdims=True) > 1
        lo, hi = np.where(high_mass, midpoint, lo), np.where(high_mass, hi, midpoint)
    return np.maximum(z - (lo + hi) / 2, 0)


def recompute(state):
    users = state['users']
    angles = np.linspace(-60, 60, users) if users > 1 else [0.]
    mu = state['mu']
    require(mu == schedule(state['start'])[-1], 'terminal smoothing parameter')
    weight, ix = aperture(state)
    x = np.asarray(state['X'], float)
    require(x.shape == (users, len(ix)), 'schedule shape')
    require(np.all(np.isfinite(x)) and x.min() >= -1e-12 and
            np.max(np.abs(x.sum(axis=1) - 1)) <= 1e-11, 'simplex')
    contributions = response(state['ms1'], angles)[:, None, :] * weight[None, :, :]
    field = contributions.sum(axis=2)
    snr = RHO * np.abs(field)**2
    user = np.sum(snr * x, axis=1)
    aim = np.argmax(x, axis=1)
    binary = snr[np.arange(users), aim]
    smooth = np.exp((user.min() - user) / mu)
    probability = smooth / smooth.sum()
    # Negative soft minimum. Differentiate with respect to the angles directly.
    dx = -probability[:, None] * snr
    projected = x - simplex(x - dx)
    rowmean = dx - dx.mean(axis=1, keepdims=True)
    dsnr = -2 * RHO * np.imag(np.conj(field)[:, :, None] * contributions)
    by_element = -np.einsum('k,ku,kum->um', probability, x, dsnr)
    dphi = by_element.sum(axis=0)
    dtheta = by_element[np.arange(len(ix))[:, None], ix].sum(axis=0)
    phases = float(dphi @ dphi + dtheta @ dtheta)
    return dict(binary_min=float(binary.min()), relaxed_min=float(user.min()),
                positions=len(ix), chosen_zero_based=aim.tolist(), user_snr=binary.tolist(),
                projected=math.sqrt(phases + float(np.sum(projected**2))),
                printed=math.sqrt(phases + float(np.sum(rowmean**2))),
                phase_norm=math.sqrt(phases), zero_weights=int(np.sum(x == 0)),
                normalized_objective=float(mu * np.log(smooth.sum()) - user.min()))


def replay(state):
    v = recompute(state)
    require(abs(v['binary_min'] - state['saved_binary']) <= 5e-12, 'binary SNR')
    # In the 64-element panel mu is small relative to the four-decade SNR range.
    # Keep the numerically recomputed status apart from the recorded one.
    discrepancy = abs(v['projected'] - state['saved_kkt'])
    require(discrepancy <= (1e-8 if state['figure'] == 11 else 1e-12), 'terminal KKT')
    return dict(v, saved_kkt_delta=discrepancy, projected_pass=v['projected'] <= GATE,
                printed_pass=v['printed'] <= GATE, open_simplex=v['zero_weights'] == 0)
