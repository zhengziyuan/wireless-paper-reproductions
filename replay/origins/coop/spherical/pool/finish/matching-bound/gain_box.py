"""Outer gain polygon and coupled source/receiver relaxations for matched beams."""
import numpy as np
from quadratic import sym, apply, edge, quotient, direction, require
from mr_models import sandwich, vector, covtrace

ANGLES = 16
EXTRA = (-.8, -.15, .08, .33)


def outer(state):
    """Enclose each user's normalized gains. The commands are shared across j."""
    ch = state.ch
    high = np.empty((ch.j, ch.u))
    low = np.empty_like(high)
    for t in state.terms:
        args = (t.q, state.geo[t.k], state.eta[t.k])
        low[t.j, t.k] = direction(*args, -1)
        high[t.j, t.k] = direction(*args)
    require(np.all(high > low) and low.min() > 0., 'gain range')
    pts = []
    if ch.j == 1:
        return np.stack((low.T, high.T), axis=1), high
    require(ch.j == 3, 'three spacecraft')
    for k in range(ch.u):
        normals = np.array([[np.cos(2*np.pi*r/ANGLES), np.sin(2*np.pi*r/ANGLES)]
                            for r in range(ANGLES)])
        normals[abs(normals) < 1.e-13] = 0.
        normals /= high[[0, 2], k]
        prices = []
        for a, b in normals:
            f = a*state.terms[k].q+b*state.terms[k+2*ch.u].q
            prices.append(direction(f, state.geo[k], state.eta[k]))
        vertices = []
        for r in range(ANGLES):
            d = [r-1, r]
            u, v = np.linalg.solve(normals[d], np.array([prices[t] for t in d]))
            vertices.extend([(u, y, v) for y in (low[1, k], high[1, k])])
        pts.append(vertices)
    require(np.min(pts) > 0., 'positive outer gains')
    return np.array(pts), high


def reciprocal(t, high, eta0, geo):
    """For y=1/q, minorize eta/q by a convex piecewise linear function.

    Each line is individually valid. Every crossing on the upper envelope
    is retained. Duplicate final knots allow a rectangular table.
    """
    left, right = t.span
    lines = [(0., 1./high), (eta0, 0.)]
    for u in EXTRA:
        d = u/high
        lines.append((-edge(d*t.q-geo)[0], d))
    active = []
    for a, b in sorted(lines):
        if active and a == active[-1][0]:
            active.pop()
        while active:
            y = (active[-1][1]-b)/(a-active[-1][0])
            if y > active[-1][2]:
                break
            active.pop()
        active.append((a, b, y if active else -np.inf))
    pts = [x[2] for x in active if 1./right < x[2] < 1./left]
    y = np.array([1./right]+pts+[1./left]*(len(lines)-len(pts)))
    floor = np.max([a*y+b for a, b in lines], axis=0)
    # At both endpoints of every segment at least one common supporting
    # line must coincide with the envelope.
    dist = np.array([floor-(a*y+b) for a, b in lines])
    require(np.max(np.min(np.maximum(dist[:, 1:], dist[:, :-1]), axis=0)) <
            2.e-12*max(floor), 'missing reciprocal breakpoint')
    return y, floor


def affine(t, form, direction_cost, y, fast, sense=-1):
    """Price tr(A T)/q or V/q. For statistical MR only a single mode is needed."""
    if fast:
        diff = edge(sense*(form-direction_cost*t.q))[0]
        values = direction_cost+sense*diff*y
        if min(values) >= 0. or sense == 1:
            # An upper bound can be enlarged endpoint by endpoint.
            return np.maximum(0., values)
    constant = quotient(form, t.q, t.span[0], sense)
    return np.full(len(y), max(0., constant))


def row(state, t, y, low, eta1):
    """For one transmitting matched stream, evaluate all recipient coefficients."""
    ch, j, k = state.ch, t.j, t.k
    axis = t.h[:, 0]/np.linalg.norm(t.h[:, 0])
    sig = int(state.fast)

    def cost(matrix, sense=-1):
        f = sandwich(t.h, matrix)+sig*covtrace(ch.cov[j, k], matrix)*state.e
        return affine(t, f, apply(matrix, axis), y, state.fast, sense)

    vslope = 2.*apply(ch.cov[j, k], axis)+4.*(ch.n+1)*ch.rv*ch.av[j, k]
    own = affine(t, t.variance, vslope, y, state.fast)/eta1[k]
    protected = cost(ch.psi[j])/ch.cfg.limit
    c = np.zeros((ch.u, len(y)))
    d = np.zeros_like(c)
    d[k] = own
    for i in range(ch.u):
        if i == k:
            continue
        H = state.all_h[j, i]
        proj = vector(H[:, 0]/np.linalg.norm(H[:, 0]))
        residual = H[:, 1:]-proj @ H[:, 1:]
        E = sym(residual @ residual.conj().T)
        lost = sig*ch.trc[j, i]+float(np.trace(E).real)
        body = cost(proj)
        scatter = cost(ch.cov[j, i])
        error = cost(E, 1)
        # Any 0 < theta <= 1 gives a minorant. Fix it for the whole row.
        high = state.terms[j*ch.u+i].span[1]
        theta = np.sqrt(max(error)/max(1.e-30, min(body)*(high-lost)))
        theta = float(np.clip(theta, .00001, 1.))
        slope = (1.-theta)*body
        bias = scatter-slope*lost-(1./theta-1.)*error
        bias = np.minimum(bias/state.eta[i], bias/eta1[i])
        # A common convex combination with the diffuse-only bound
        # preserves endpoint interpolation and nonnegative branch costs.
        base = scatter/eta1[i]
        small = slope*low[j, i]+bias
        neg = small < 0.
        if neg.any():
            mix = .999*min(base[neg]/(base-small)[neg])
            slope, bias = mix*slope, mix*bias+(1.-mix)*base
        c[i], d[i] = slope, bias
    return c, d, protected

class GainBox:
    """A finite union of power-control relaxations indexed by gain vertices."""
    def __init__(self, state):
        ch = state.ch
        self.points, high = outer(state)
        self.k, nv, self.j = self.points.shape
        self.every = tuple(np.arange(nv) for _ in range(self.k))
        self.m = 3+len(EXTRA) if state.fast else 1
        shape = (self.j, self.k, self.m)
        self.coeff = np.ones(shape)
        self.add = np.zeros(shape)
        self.c = np.zeros(shape+(self.k,))
        self.d = np.zeros_like(self.c)
        self.rows = np.prod(shape)
        self.R = np.zeros((self.rows, self.j+1))
        r = self.R.reshape(shape+(self.j+1,))
        low = self.points.min(axis=1).T
        eta1 = 1.+ch.gv+(abs(ch.gd)+abs(ch.g).sum(axis=1))**2
        for t in state.terms:
            j, k = t.j, t.k
            y = np.zeros(1)
            if state.fast:
                y, lower = reciprocal(t, high[j, k], state.eta[k], state.geo[k])
                shift = min(1./max(lower), 3.*ch.trc[j, k]/state.eta[k])
                self.coeff[j, k] = np.maximum(0., 1.-shift*lower)
                self.add[j, k] = shift
            c, d, gt = row(state, t, y, low, eta1)
            self.c[j, k], self.d[j, k] = c.T, d.T
            r[j, k, :, 0] = gt
            r[j, k, :, j+1] = 1./ch.cfg.power
        self.basis = np.eye(self.k)
        self.simplexes = np.zeros((2, self.k+self.j+2))
        self.simplexes[0, :self.k] = self.simplexes[1, self.k:-1] = 1.
        self.solved = 0

    def extrema(self, assigned):
        v = [a[b] for a, b in zip(self.points, assigned)]
        return np.array([x.min(axis=0) for x in v]).T, np.array([x.max(axis=0) for x in v]).T

    def linear(self, assign):
        low, high = self.extrema(assign)
        gain = high[:, :, None]*self.coeff+self.add
        signal = gain[:, :, :, None]*self.basis[:, None, :]
        den = self.c*low[:, None, None, :]+self.d
        require(den.min() >= -1.e-10, 'nonnegative user cost')
        return signal.reshape(-1, self.k), den.reshape(-1, self.k)
