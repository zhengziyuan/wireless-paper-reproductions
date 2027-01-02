"""Statistical first-stage metrics for the shared 100 W receiver.

The auxiliary draws use neither the validation bank nor any instantaneous
user measurement. Only the protected users' direct channel law is sampled.
"""
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
sys.path.insert(0, str(PARENT))
from shared_model import adj, squared, fields, projector, need

BLOCK = 512
BLOCKS = 16
N = 16


def hermitian(x):
    return .5*(x + adj(x))


def unpack(q):
    return np.asarray(q["real"]) + 1j*np.asarray(q["imag"])


def complement(h):
    """Orthogonal projector onto null(H) by a complete Householder QR."""
    k, n = h.shape[-2:]
    need(1 <= k < n, "wide protected matrix")
    q, r = np.linalg.qr(adj(h), mode="complete")
    diag = np.abs(np.diagonal(r[..., :k, :], axis1=-2, axis2=-1))
    need(np.all(diag.min(axis=-1) > 1e-12*diag.max(axis=-1)), "protected rank")
    v = q[..., :, k:]
    return v @ adj(v)


def svd_complement(h):
    """Independent singular vectors, including the right null modes."""
    _, s, vh = np.linalg.svd(h, full_matrices=True)
    need(np.all(s[..., -1] > 1e-12*s[..., 0]), "SVD rank")
    n = vh[..., h.shape[-2]:, :]
    return adj(n) @ n


def old_square(h):
    a = h / np.sqrt(squared(h).sum(axis=-1, keepdims=True))
    total = adj(a) @ a
    residual = np.eye(h.shape[-1]) - total
    return residual @ adj(residual), total


def seed(db, u):
    return 7403201 + 100*int(db) + int(u)


def training(z, db, u, blocks=BLOCKS):
    """Complex normal blocks in the same order as the native replay."""
    mean, var = z["nhu_mean"], z["nhu_variance"]
    k, n = mean.shape
    need(n == N and k == N-u and np.all(var > 0.), "full Rician scatter")
    rng = np.random.RandomState(seed(db, u))
    for _ in range(blocks):
        a = rng.rand(BLOCK, n, k)
        b = rng.rand(BLOCK, n, k)
        need(np.min(a)>0., "log input")
        x = (np.sqrt(-np.log(a))*np.exp(2j*np.pi*b)).transpose(0, 2, 1)
        yield mean + np.sqrt(var)*x

def fit(z, db, u, blocks=BLOCKS):
    """Average true per-draw projectors. Also audit the legacy metric."""
    need(blocks>=2 and blocks%2==0, "balanced halves")
    matrices, standard, peak = [], [], []
    svd_error = null_error = identity_error = 0.
    for h in training(z, db, u, blocks):
        q = complement(h)
        svd_error = max(svd_error, float(np.max(abs(q[:4]-svd_complement(h[:4])))))
        null_error = max(null_error, float(np.max(abs(h@q))/np.max(abs(h))))
        identity_error = max(identity_error, float(np.max(abs(q@q-q))))
        matrices.append(q.mean(axis=0))
        m, t = old_square(h)
        standard.append(m.mean(axis=0))
        peak.extend(np.linalg.eigvalsh(t)[:, -1].tolist())
    need(max(svd_error, null_error, identity_error)<1e-10, "orthogonal projection")
    q = hermitian(np.mean(matrices, axis=0))
    base = hermitian(np.mean(standard, axis=0))
    first, last = [a.mean(axis=0) for a in np.array_split(matrices, 2)]
    peak = np.array(peak)
    need(abs(q.trace().real-u)<1e-9, "projector trace")
    # Every orthogonal projector of rank u has squared Frobenius norm u.
    # This gives an unbiased estimate of squared error of the sample mean.
    size = blocks*BLOCK
    se = np.sqrt(max(0., u-np.linalg.norm(q)**2)/(size-1))
    diagnostics = dict(draws=size, auxiliary_seed=seed(db,u), lowest=float(peak.min()),
        highest=float(peak.max()), mean_peak=float(peak.mean()),
        amplified=int(np.sum(peak>2.)), peak_weight_mean=float(np.mean((1.-peak)**2)),
        svd_error=svd_error, null_error=null_error, idempotence_error=identity_error,
        halves=float(np.linalg.norm(first-last, ord=2)), frobenius_se=float(se))
    return q, base, diagnostics


def characterization(t, nuisance):
    value = np.linalg.eigvalsh(t)
    trace = float(value.sum())
    need(np.max(abs(t-adj(t)))<1e-10 and value.min()>-1e-11 and trace>0., "metric PSD")
    # Compare against an isotropic metric of equal trace.
    directional = N*np.vdot(t, nuisance).real / (trace*nuisance.trace().real)
    return dict(trace=trace, minimum=float(value[0]), maximum=float(value[-1]),
                exposure=float(directional))


def catalogue(z, gate, db, u, blocks=BLOCKS):
    k = N-u
    base = projector(z)
    need(np.linalg.norm(base-projector(z, 160))<1e-9, "legacy quadrature")
    null, sampled, info = fit(z, db, u, blocks)
    info["old_training_difference"] = float(np.linalg.norm(sampled-base, ord=2))
    # Protected-only virtual uplink powers precede any surface design.
    # Identity is the noise covariance in these units.
    cov = fields(z, np.ones(25))[:k]
    prices = np.asarray(gate["powers"])
    need(prices.shape==(k,) and np.all(prices>0.), "protected powers")
    b = np.eye(N) + np.einsum("i,ijk->jk", prices, cov)
    chol = np.linalg.cholesky(b)
    whitening = np.linalg.solve(chol, np.eye(N))
    white = adj(whitening) @ whitening
    need(np.max(abs(b@white-np.eye(N)))<1e-9, "noise and interference whitening")
    target = base.trace().real
    table = dict(legacy=base, orthogonal=null, balanced=null*(target/u), whitened=white)
    v = np.trace(cov, axis1=1, axis2=2).real
    nuisance = np.einsum("i,ijk->jk", 1./v, cov)
    probes = {name:characterization(t, nuisance) for name,t in table.items()}
    for name in ("orthogonal", "whitened"):
        need(probes[name]["maximum"]<=1+1e-10, "contraction")
    need(abs(probes["balanced"]["trace"]-target)<1e-9, "matched strength")
    return table, dict(training=info, spectra=probes)
