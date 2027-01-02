"""Conditional upper bounds after discretising only the output reference phases."""
from echo_cells import np, need, WINDOW, MASK, math


def phase_blocks(k, order, chunk=2048):
    base = order ** np.arange(k - 1)
    roots = np.exp(2j * np.pi * np.arange(order) / order)
    count = order ** (k - 1)
    for begin in range(0, count, chunk):
        ids = np.arange(begin, min(begin + chunk, count))
        phase = np.ones((len(ids), k), complex)
        phase[:, 1:] = roots[ids[:, None] // base % order]
        yield phase


class Layer:
    """Rows correspond to targets. No primal controls are required."""

    def __init__(self, stops, a):
        self.k = len(a)
        self.sites = WINDOW[stops]
        self.outside = MASK[stops]
        self.anchor = a * self.outside
        self.c = a[np.arange(len(a))[:, None], self.sites]
        self.n = (abs(a) * (~self.outside)).sum(axis=0)
        self.mixed = self.outside.any(axis=0) & ~self.outside.all(axis=0)

    def __call__(self, b, loss=0.):
        """Eliminate uncovered terms and all one-covered-edge terms exactly."""
        A = b @ self.anchor
        q = abs(A) + self.n
        both = self.mixed
        p = np.zeros_like(A)
        p[:, both] = A[:, both] / q[:, both]
        h = np.zeros((len(b), 64), complex)
        for i, t in enumerate(self.sites):
            h += p[:, t] * (b[:, i, None] * self.c[i]).conj()
        cost = abs(p) @ self.n - abs(h).sum(axis=1)
        z = q[:, both].sum(axis=1)
        tighter = np.sqrt(np.maximum(0., z * (z - 2 * cost)))
        return q.sum(axis=1) + tighter - z - loss

    def dual(self, b, steps=10):
        """Disk support bound by linearising nonnegative pair-energy forms."""
        A = b @ self.anchor
        d = abs(A) + self.n
        live = self.n > 0
        e = np.zeros_like(d)
        e[:, live] = 1 / d[:, live]
        price = np.zeros((len(b), 64))
        for i, t in enumerate(self.sites):
            price += e[:, t] * (abs(self.c[i]) * self.n[t])
        initial = d[:, ~live].sum(axis=1)
        initial += .5 * (d[:, live].sum(axis=1) +
                          (abs(A)**2 * e).sum(axis=1) + price.sum(axis=1))
        v = np.zeros_like(price, complex)
        best = np.full(len(v), np.inf)
        for step in range(steps + 1):
            z = np.zeros_like(A)
            for i, t in enumerate(self.sites):
                z[:, t] += v * (b[:, i, None] * self.c[i])
            tmp = (A + z) * e
            w = np.zeros_like(v)
            for i, t in enumerate(self.sites):
                w += tmp[:, t] * (b[:, i, None] * self.c[i]).conj()
            sacrifice = (price * abs(v)**2).sum(axis=1) - (abs(z)**2 * e).sum(axis=1)
            value = initial + .5 * sacrifice + abs(w - price*v).sum(axis=1)
            best = np.minimum(best, value)
            v = w / np.maximum(price, abs(w))
        return best


def select(layer, goal, order, loss=0., steps=0):
    """A complete grid at one resolution, with optional early rejection."""
    need(order > 2, "positive angular support")
    k = layer.k
    factor = np.sinc(1 / order)
    limit = k * factor * goal
    stats = [0, -math.inf, 0, -math.inf]
    for b in phase_blocks(k, order):
        cap = layer(b, loss)
        stats[0] += len(b)
        stats[1] = max(stats[1], float(np.max(cap)))
        ok = cap >= limit
        stats[2] += int(ok.sum())
        if steps and np.any(ok):
            cap[ok] = np.minimum(cap[ok], layer.dual(b[ok], steps))
        stats[3] = max(stats[3], float(np.max(cap)))
    return stats[0], stats[1] / (k * factor), stats[2], stats[3] / (k * factor)
