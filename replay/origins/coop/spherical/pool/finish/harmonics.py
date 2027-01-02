"""Coordinate-wise angular derivative tests, independent of the optimizer.

The prices, SINR target and AP beams or MR coefficients are frozen.  Each
coordinate has harmonics of order at most one (AP) or two (MR).  Use exact
shift identities instead of differencing two optimized, nearly equal values.
"""
import numpy as np


def quad(matrix, h):
    """h has one column per command."""
    return (h.conj() * (matrix @ h)).sum(axis=0).real


def series(p, i, z):
    """Lagrangian values modulo constants independent of the varied row z.

    Assemble trace products explicitly. For i != k the variable part of
    tr(Q_i R_k) is h_i^H R_k h_i. For tr(Q_k R_i) it is h_i^H Q_k h_i.
    R denotes the unscaled transmit covariance. Q denotes E[h h^H].
    """
    ch = p.x.ch
    v = p.sol['v']
    a = p.lam
    t = p.g
    geo = ch.gd[i] + ch.g[i] @ z
    result = -t * a[i] * abs(geo)**2
    for j in range(ch.j):
        h = ch.d[j, i, :, None] + ch.J[j, i] @ z
        if p.ap:
            outputs = abs(v[j].conj() @ h)**2
            result += a[i] * ((1.+t)*outputs[i] - t*outputs.sum(axis=0))
            continue
        # MR.  Keep the coefficients of the unnormalized precoder fixed.
        power = (abs(h)**2).sum(axis=0)
        norm = power.copy()
        if p.fast:
            # E||h||^4 from the conditional complex-Gaussian location
            # and variance.  Terms independent of the varying row may stay.
            b = ch.rv * ch.U[j, i] @ ch.U[j, i].conj().T
            tr = np.trace(b).real
            mean = norm+tr
            av = ch.av[j, i]
            ru = float(np.vdot(ch.r[i], ch.r[i]).real)
            f = ch.dv[j, i] + av*(ru+ch.m*ch.rv)
            f2 = f*f + av**2*ch.rv*(2*ru+ch.m*ch.rv)
            power = mean+ch.n*f
            path = h-ch.d[j, i, :, None]
            mixed = mean*f + av*ch.rv*(tr+2*(path.conj()*h).sum(axis=0).real)
            fourth = (mean**2 + np.trace(b @ b).real + 2*quad(b, h)
                      + 2*(ch.n+1)*mixed + ch.n*(ch.n+1)*f2)
        else:
            fourth = norm**2 + quad(ch.cov[j, i], h)
        result += a[i]*v[j, i]*((1.+t)*power**2 - t*fourth)
        penalty = v[j, i]*(p.price[0]*ch.psi[j] + p.price[j+1]*ch.identity)
        for k in range(ch.u):
            if k == i:
                continue
            mu = p.x.h[j, k]
            fixed = np.outer(mu, mu.conj())
            qk = fixed + ch.cov[j, k]
            rk = qk if p.fast else fixed
            penalty += a[i]*v[j, k]*rk + a[k]*v[j, i]*qk
        result -= t * quad(penalty, h)
    return result / p.scale


def shifts(p):
    """Evaluate all partials by exact angular shifts, with a fixed price vector."""
    data = []
    for i, phase in enumerate(p.x.phase):
        # One diagonal replacement per column. No small differencing step.
        def delta(angle):
            z = np.tile(phase[:, None], (1, len(phase)))
            np.fill_diagonal(z, phase*np.exp(1j*angle))
            return series(p, i, z)
        odd = .5*(delta(np.pi/2)-delta(-np.pi/2))
        if not p.ap:
            odd = (1.-np.sqrt(2.))*odd + delta(np.pi/4)-delta(-np.pi/4)
        data.append(odd)
    return np.stack(data)
