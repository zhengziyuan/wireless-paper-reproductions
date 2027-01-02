"""Unit-ball quadratic bounds and a diagonal refinement on the phase torus."""
import numpy as np


def sym(a):
    return .5*(a+a.conj().T)


def apply(h, x):
    return float(np.vdot(x, h @ x).real)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


class Audit:
    """Record an independent Cholesky test of each shifted support matrix."""
    def reset(self):
        self.count = 0
        self.unit = 0

    def check(self, h, value, mu, pad):
        slack = -h
        ids = np.arange(len(h))
        slack[ids, ids] += mu
        slack[0, 0] = value - mu - h[0, 0]
        require(mu >= 0. and np.isfinite(slack).all(), 'finite matrix price')
        # The returned support includes an extra 4*pad over this LMI.
        slack[ids, ids] += pad
        np.linalg.cholesky(slack)
        self.count += 1


audit = Audit()
audit.reset()


def edge(h):
    """Upper bound on [1,v]^H h [1,v] over ||v||_2 <= 1.

    The nonnegative multiplier is returned for the matrix certificate.
    The vector is only an optimization hint. The upper bound remains valid
    if the secular iteration stops before the maximizing vector is found.
    """
    a, b = h[0, 0].real, h[1:, 0]
    d, w = np.linalg.eigh(h[1:, 1:])
    c = w.conj().T @ b
    weights = c.real*c.real+c.imag*c.imag
    top = max(float(d[-1]), 0.)
    scale = max(abs(a), abs(d[0]), abs(d[-1]), float(np.sqrt(weights.sum())), 1.e-24)
    pad = scale*2.e-12
    delta = top-d
    t = pad
    # Newton on 1/||(mu I - H)^(-1)b|| - 1, starting near the pole.
    for _ in range(12):
        den = delta+t
        mass = weights/(den*den)
        s = float(mass.sum())
        if s <= 1.+1.e-13:
            break
        t += (np.sqrt(s)-1.)*s/float(np.sum(mass/den))
    mu = top+t
    den = mu-d
    coeff = c/den
    length = float(np.linalg.norm(coeff))
    if length > 1.:
        coeff /= length
    elif top > 0. and length < 1.-1.e-9:
        # At a hard case complete the vector in the top eigenspace.
        u = coeff[-1]
        phase = u/abs(u) if u else 1.
        coeff[-1] = phase*np.sqrt(max(0., 1.-length*length+abs(u)**2))
    x = np.empty(len(h), complex)
    x[0] = 1.
    x[1:] = w @ coeff
    value = float(a+mu+weights@np.reciprocal(den)+pad)
    audit.check(h, value, mu, pad)
    return value+4.*pad, float(mu), x


def quotient(a, b, floor, sense=1):
    """sense=+1 returns an upper bound, -1 a lower bound for x'Ax/x'Bx.

    The residual is divided by a known positive lower bound for x'Bx.
    Dinkelbach's step only selects the next test level. Every iterate
    already certifies the requested inequality on the target set.
    """
    require(floor > 0., 'positive denominator floor')
    n = sense*a
    guess = float(n[0, 0].real/b[0, 0].real)
    result = np.inf
    for _ in range(10):
        val, _, x = edge(n-guess*b)
        result = min(result, guess+max(0., val)/floor)
        denom = apply(b, x)
        require(denom > 0., 'positive trial denominator')
        new = apply(n, x)/denom
        if result-new < 1.e-9*max(1.e-6, abs(new)):
            break
        guess = new
    return float(sense*result)


def direction(a, b, floor, sense=1):
    """One signed support for normalized gains with a shared denominator.

    Round to unit entries for a candidate level. The real diagonal shift
    cancels identically for EVERY valid command, independent of convergence.
    Compare this upper bound to the unshifted unit-ball relaxation.
    """
    m = len(a)-1
    n = sense*a
    base = float(n[0, 0].real/b[0, 0].real)
    z = np.exp(1j*np.angle((n-base*b)[1:, 0]))
    x = np.empty(m+1, complex)
    x[0] = 1.
    for _ in range(9):
        x[1:] = z/np.sqrt(m)
        value = apply(n, x)/apply(b, x)
        f = n-value*b
        y = (f@x)[1:]
        z = np.exp(1j*np.angle(y-np.diag(f)[1:]*x[1:]))
    w = np.real(y*x[1:].conj())*m
    i = np.arange(1, m+1)
    f[0, 0] += w.mean()
    f[i, i] -= w
    shifted = value+max(0., edge(f)[0])/floor
    regular = quotient(n, b, 1.)
    audit.unit += int(shifted < regular)
    return float(sense*min(shifted, regular))
