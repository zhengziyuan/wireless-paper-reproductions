"""Dense MR-TTS coefficients, real angular derivatives and a power-basis test.

Inputs are deterministic full-distance link matrices, not contractions from the
optimizer. Columns of D, B and R are ordered (satellite, intended user).
"""
import numpy as np

RESERVE = 1.0 - 1.e-7
THRESHOLD = 5.e-8
FACE_EPS = 1.e-8


def need(ok, what):
    if not ok:
        raise ValueError(what)


def maxabs(x):
    return float(np.max(np.abs(x)))


def tangent(v, dm):
    """d ||m||^2 columns for v=m. The variable is a real angle in radians."""
    return 2. * np.einsum('in,inl->il', v.conj(), dm).real


def mv(a, v):
    return (a @ v[..., None])[..., 0]


class Fields:
    """Build phase-invariant covariances directly from the full LoS matrices."""
    def __init__(self, ch):
        self.ch = ch
        self.U = ch.U * ch.r[None, :, None, :]
        self.g = ch.gr * ch.r
        spec = (abs(ch.r)**2).sum(axis=1)
        self.diff = ch.rv * (ch.U @ ch.U.conj().swapaxes(-1, -2))
        white = ch.dv + ch.av * (spec + ch.m * ch.rv)
        self.C = self.diff + white[..., None, None] * np.eye(ch.n)
        self.Psi = (ch.t[:, :, None] * ch.t[:, None, :].conj()
                    + ch.tv[:, None, None] * np.eye(ch.n))
        var = ch.av**2 * ch.rv * (2 * spec + ch.m * ch.rv)
        self.factor = 2 * (ch.n + 1) * ch.av * ch.rv
        self.self_const = ((abs(self.C)**2).sum(axis=(-2, -1)) +
                           self.factor * np.trace(self.diff, axis1=-2, axis2=-1).real +
                           ch.n * (ch.n + 1) * var)

    def at(self, theta):
        return Columns(self, theta)


class Columns:
    """Use traces of E[hh^H] and forward differentials of every terminal."""
    def __init__(self, fields, theta):
        self.f = fields
        ch = fields.ch
        z = np.exp(1j * np.asarray(theta).reshape(ch.u, ch.m))
        self.geo = ch.gd + (fields.g * z).sum(axis=1)
        self.z = z
        self.eta = 1. + ch.gv + abs(self.geo)**2
        self.via = mv(fields.U, z)
        m = self.m = ch.d + self.via
        self.Cm = mv(fields.C, m)
        T = self.T = m[..., :, None] * m[..., None, :].conj() + fields.C
        q = self.q = np.trace(T, axis1=-2, axis2=-1).real
        leak = np.einsum('jab,jiab->ji', fields.Psi.conj(), T).real
        cross = np.einsum('jiab,jkab->jik', T.conj(), T).real
        var = (fields.self_const +
               2. * (m.conj() * (self.Cm + fields.factor[..., None] * self.via)).sum(axis=-1).real)
        k = np.arange(ch.u)
        cross[:, k, k] = var
        self.D = np.tile(np.eye(ch.u), ch.j) * q.ravel()**2
        self.B = cross.transpose(1, 0, 2).reshape(ch.u, -1)
        self.R = np.vstack((leak.ravel() / ch.cfg.limit,
                            np.repeat(np.eye(ch.j), ch.u, axis=1) * q.ravel() / ch.cfg.power))
        need(min(q.min(), self.eta.min(), self.B.min(), leak.min()) > 0., 'positive moments')

    def physical(self, coeff):
        """Recover service and strict resource margins with the published reserve."""
        p = np.asarray(coeff).ravel()
        ch = self.f.ch
        need(p.size == ch.j * ch.u and p.min() >= 0., 'MR coefficient matrix')
        useful, other, load = self.D @ p, self.B @ p, self.R @ p
        nominal = useful / (self.eta + other)
        s = RESERVE * useful / (self.eta + RESERVE * other)
        gt = float(RESERVE * load[0] * ch.cfg.limit)
        watts = RESERVE * load[1:] * ch.cfg.power
        lim = float(ch.cfg.power - max(watts))
        slack = float(ch.cfg.limit - gt)
        need(min(lim, slack, min(s)) > 0., 'backed-off physical feasibility')
        # Additional numerical check at an almost tight power scale. Keep
        # this estimate entirely separate from the common-reserve comparison.
        scale = (1. - 1.e-11) / max(1., max(load))
        near = scale * useful / (self.eta + scale * other)
        return dict(nominal=float(min(nominal)), spread=float(np.ptp(nominal)),
                    lower=float(min(s)), near=float(min(near)), sinr=s.tolist(),
                    weakest=int(np.argmin(s)) + 1, tie1e9=int(sum(s <= min(s) + 1.e-9)),
                    rate=float(np.log2(1. + s).sum()), watts=watts.tolist(),
                    gt=gt, margin_W=lim, margin_GT=slack,
                    load=float(max(load)))

    def sensitivity(self, coeff, beta, a, b):
        """Gradient from differentiated trace terms with fixed KKT multipliers."""
        ch = self.f.ch
        p = np.asarray(coeff).reshape(ch.j, ch.u)
        ds = 2. * (self.geo[:, None].conj() * self.f.g * (1j * self.z)).real
        grad = -beta * a[:, None] * ds
        for j in range(ch.j):
            m = self.m[j]
            dm = self.f.U[j] * (1j * self.z[:, None, :])
            dq = tangent(m, dm)
            dl = tangent(mv(self.f.Psi[j], m), dm)
            dv = tangent(2 * self.Cm[j] + self.f.factor[j, :, None] *
                         (m + self.via[j]), dm)
            # At off-diagonal (i,k), both b_ik and b_ki move with m_i.
            Tm = np.einsum('kab,ib->ika', self.T[j], m)
            pair = 2. * np.einsum('ikn,inl->ikl', Tm.conj(), dm).real
            scale = np.outer(a, p[j])
            weights = scale + scale.T
            np.fill_diagonal(weights, 0.)
            grad += (p[j] * (2 * a * self.q[j] - b[1+j] / ch.cfg.power))[:, None] * dq
            grad -= (b[0] / ch.cfg.limit) * p[j, :, None] * dl
            grad -= beta * ((a * p[j])[:, None] * dv +
                            np.einsum('ik,ikl->il', weights, pair))
        return grad.ravel()

    def branch(self, coeff, beta, rho):
        """Check a power support by solving the transpose of its bordered system."""
        p = np.asarray(coeff).ravel()
        streams = p * self.q.ravel() > FACE_EPS
        load = self.R @ p
        rows = load >= 1. - FACE_EPS
        G = self.D - beta * self.B
        den = self.B @ p + self.eta
        # Unknowns on this face are the used MR coefficients and beta.
        J = np.vstack((np.column_stack((G[:, streams], -den)),
                       np.column_stack((self.R[rows][:, streams], np.zeros(rows.sum())))))
        need(J.shape[0] == J.shape[1], 'non-square price basis, inspect degeneracy')
        rhs = np.zeros(J.shape[0])
        rhs[-1] = 1.
        adj = np.linalg.solve(J.T, rhs)
        a = -adj[:len(den)]
        b = np.zeros(len(rows))
        b[rows] = adj[len(den):]
        need(min(a.min(), b[rows].min()) > 0., 'nonpositive prices on selected face')
        # The normalization below supplies a price upper bound without relying
        # on exact ulp equality of sum(b) and beta * a^T eta.
        r = b / sum(b)
        t = a / (a @ self.eta)
        ratios = (self.D.T @ t) / (self.B.T @ t + self.R.T @ r)
        upper = float(max(ratios))
        inactive = beta - max(ratios[~streams], default=0.)
        condition = float(np.linalg.cond(J))
        angle = self.sensitivity(coeff, beta, a, b)
        rdiff = maxabs(r - np.asarray(rho))
        residual = max(maxabs(G @ p - beta * self.eta), maxabs(load[rows] - 1.),
                       abs(sum(b) / (beta * (a @ self.eta)) - 1.),
                       maxabs(ratios[streams] - beta), max(0., -inactive))
        # Margins in different units are tested separately. These are numerical
        # stability diagnostics and do not certify an exact active set.
        regular = (condition < 1.e10 and residual <= 5.e-8 and rdiff <= 5.e-7 and
                   inactive > 1.e-8 and min(r[rows]) > 1.e-8 and
                   np.array_equal(rows, np.asarray(rho) > FACE_EPS) and
                   np.array_equal(streams, p > 0.))
        return angle, dict(streams=int(streams.sum()), active=int(rows.sum()),
                           condition=condition, regular=bool(regular),
                           inactive_gap=None if streams.all() else float(inactive),
                           face_error=float(residual), grad=maxabs(angle),
                           price_error=rdiff, price=r.tolist(), dual=upper,
                           a=a.tolist(), b=b.tolist())
