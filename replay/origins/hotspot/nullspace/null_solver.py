"""Two-stage surface policies with original and exact null-space weights.

The satellite beams are always optimized using the original physical channels.
Only the geometry criterion of the first stage changes.
"""
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT.parent) not in sys.path:
    sys.path.insert(0, str(ROOT.parent))

from channel import combine, need
from instant_solver import adj, norm2, run, scale
from phase_design import penalty, two_eval
from trust_phase import derivatives, move, solve

METRICS = ("Original", "Null", "Trace")
SCALES = {"Trust": 1.0, "Normalized": 2.0}
PHASE_LIMIT, ACTIVE_LIMIT = 240, 600
PHASE_TOL, ACTIVE_TOL = 1.e-6, 1.e-5


def peak(x):
    return float(np.max(abs(x)))


def spaces(H, k):
    """Form the complement via a full right singular basis and check via QR."""
    D = H[:, :k]
    D = D / np.linalg.norm(D, axis=-1, keepdims=True)
    n = H.shape[2]
    _, s, Vh = np.linalg.svd(D, full_matrices=True)
    # This grid is full row rank. Fail explicitly if that assumption changes.
    need(np.all(s[:, -1] > s[:, 0] * n * np.finfo(float).eps), "rank of protected rows")
    Q = adj(Vh[:, k:]) @ Vh[:, k:]
    U, _ = np.linalg.qr(adj(D), mode="reduced")
    B = adj(D) @ D
    O = penalty(H, k)
    eig = s[:, 0] ** 2
    tr = np.trace(O, axis1=1, axis2=2).real
    gain = tr / (n-k)
    T = gain[:, None, None] * Q
    errors = dict(null=peak(D @ Q), hermitian=peak(Q-adj(Q)), idempotent=peak(Q @ Q-Q),
                  qr=peak(Q + U @ adj(U) - np.eye(n)), live_rank=peak(
                      np.trace(Q, axis1=1, axis2=2)-(n-k)),
                  old=peak(O - (np.eye(n)-B) @ (np.eye(n)-B)),
                  trace=peak(np.trace(T, axis1=1, axis2=2)-tr))
    need(max(errors.values()) < 2.e-10 and min(gain) >= 1.-1.e-10, "subspace tests")
    summary = dict(errors=errors, min_singular=float(s.min()), lambda_mean=float(eig.mean()),
                   lambda_min=float(eig.min()), lambda_max=float(eig.max()),
                   above_two=int(sum(eig > 2.)), trace_factor_mean=float(gain.mean()),
                   trace_factor_min=float(gain.min()), trace_factor_max=float(gain.max()))
    return {"Original": O, "Null": Q, "Trace": T}, summary


def phase_for_metric(H, G, R, t0, Q):
    """Use the trust solver's model, hard-case step and unchanged stop tests."""
    direct = H[:, -R.shape[1]:]
    n = len(H)
    t = t0.copy()
    steps = np.zeros(n, int)
    radius = np.ones(n)
    stuck = np.zeros(n, bool)
    pending = np.arange(n)
    start = two_eval(H, G, R, t, Q)[0]
    for _ in range(PHASE_LIMIT):
        a = R[pending] * np.exp(1j*t[pending, None, :])
        C = direct[pending] + a @ G[pending]
        f, g, h = derivatives(C, G[pending], a, Q[pending])
        d, predicted, top = move(g, h, radius[pending])
        go = (norm2(g) > PHASE_TOL**2) | (top > PHASE_TOL)
        pending = pending[go]
        if not len(pending):
            break
        trial = t[pending] + d[go]
        val, grad, _ = two_eval(H[pending], G[pending], R[pending], trial, Q[pending])
        inc = val - f[go]
        ratio = inc / np.maximum(1.e-25, predicted[go])
        rounding = 128*np.finfo(float).eps*np.maximum(1., abs(f[go]))
        ok = (ratio >= .01) | ((abs(inc) <= rounding) & (norm2(grad) < .5*norm2(g[go])))
        t[pending[ok]] = trial[ok]
        steps[pending] += 1
        r = radius[pending]
        grow = (ratio > .75) & (norm2(d[go]) > .81*r*r)
        radius[pending] = np.where(grow, np.minimum(5., 2.*r),
                                   np.where((ratio < .25) & ~ok, .25*r, r))
        failed = radius[pending] < 1.e-12
        stuck[pending[failed]] = True
        pending = pending[~failed]
        if not len(pending):
            break
    a = R*np.exp(1j*t[:, None, :])
    f, g, h = derivatives(direct + a @ G, G, a, Q)
    value, grad, _ = two_eval(H, G, R, t, Q)
    need(peak(g-grad) < 1.e-6 and peak(f-value) < 1.e-6, "two-stage terminal derivative")
    need(np.all(f >= start - 1.e-6), "terminal objective")
    size = np.linalg.norm(g, axis=1)
    top = np.linalg.eigvalsh(h)[:, -1]
    stopped = (size <= PHASE_TOL) & (top <= PHASE_TOL) & ~stuck
    return t, dict(stopped=stopped, blocked=stuck, steps=steps, raw=size, curvature=top)


def probe(H, G, R, t, Q):
    """Compare independent scalar, vector and directional formulas at initialization."""
    n = len(H)
    a = R*np.exp(1j*t[:, None, :])
    C = H[:, -R.shape[1]:] + a @ G
    f, g, h = derivatives(C, G, a, Q)
    independent = np.einsum("bij,bjk,bik->b", C, Q, C.conj()).real
    for i in range(R.shape[1]):
        for j in range(i):
            independent -= abs(np.sum(C[:, i]*C[:, j].conj(), axis=-1))**2
    rng = np.random.default_rng(7621)
    v = rng.normal(size=t.shape)
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    eps = 2.e-5
    f0, g0, _ = two_eval(H, G, R, t-eps*v, Q)
    f1, g1, _ = two_eval(H, G, R, t+eps*v, Q)
    hv = (h @ v[..., None]).reshape(n, -1)
    err = dict(
        value=peak((f-independent)/np.maximum(1., abs(f))),
        grad=peak(((f1-f0)/(2.*eps)-(g*v).sum(axis=1)) /
                  np.maximum(1., np.linalg.norm(g, axis=1))),
        hessian=float(np.max(np.linalg.norm((g1-g0)/(2.*eps)-hv, axis=1) /
                             np.maximum(1., np.linalg.norm(hv, axis=1)))))
    need(max(err.values()) < 2.e-6, "directional derivatives")
    return err


def policy(H, G, R, t0, base, Q, category, coefficient):
    """All cases start with the same channel, angles and uniform power shares."""
    h, g = H*coefficient, G*coefficient
    if category == "Original":
        t, phase = solve(h, g, R, t0, cap=PHASE_LIMIT, tol=PHASE_TOL)
    else:
        t, phase = phase_for_metric(h, g, R, t0, Q[category])
    # The existing Random mode is an active solve at the supplied fixed angles.
    z = run(H, G, R, t, base, "Random", iterations=ACTIVE_LIMIT, tolerance=ACTIVE_TOL)
    k = 16-R.shape[1]
    C = combine(H, G, R, t)[:, k:]
    W = z["W"]
    hot = W[:, :, k:]
    null = Q["Null"]
    overlap = 1.-scale(C @ null).sum(axis=(1, 2))/scale(C).sum(axis=(1, 2))
    leak = scale(H[:, :k] @ hot).sum(axis=2)
    spill = leak.mean(axis=1)
    need(overlap.min() >= -1.e-9 and overlap.max() <= 1.+1.e-9, "normalized overlap")
    # Full downlink using physical units and unit noise, including all beams.
    gain = scale(combine(H, G, R, t) @ W)
    signal = np.diagonal(gain, axis1=1, axis2=2)
    ratio = signal/(1.+(gain*(1.-np.eye(16))).sum(axis=2))
    rate = np.log2(1.+ratio[:, k:]).sum(axis=1)
    err = dict(power=peak(z["power"]-100.), angle=peak(abs(np.exp(1j*t))-1.),
               protected=peak(ratio[:, :k]-10.**.3), leakage=peak(leak-gain[:, :k, k:].sum(axis=2)),
               rate=peak(rate-z["path"][:, -1]))
    need(max(err.values()) < 1.e-7, "physical checks")
    return z, phase, dict(rate=rate, overlap=overlap, spill=spill), err
