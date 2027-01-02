"""Integer reference-phase sieve. Only K-1 relative phases are discretised."""
from functools import lru_cache
from exact_geometry import np, D, PI, ONE, phasor, aperture, inner, need
from integer_screen import ceil_root, cosine_loss, screen_data
from echo_cells import WINDOW, MASK, OUTER, AXES


@lru_cache(None)
def roots(angles, order):
    need(3 <= order <= 512, "output grid size")
    rows = aperture(angles, 0)
    z = [phasor(-ONE*j/order) for j in range(order)]
    # Multiplication by exp(+2 pi i j/order).
    values = np.array([[[[v.center() for v in inner(h, u)] for h in row]
                        for u in z] for row in rows], np.int64)
    need(np.max(abs(values)) <= D, "grid magnitude")
    return values


@lru_cache(None)
def retention(k, order):
    # Compared with the average sinc bound, this uses the fact that there
    # are at most K intervals on which the nearest roots are constant.
    a = phasor(ONE/(2*order))[1]
    b = phasor(ONE/(2*k*order))[1]
    f = (a/(b*k)).lower()
    need(D//2 <= f <= D, "grid loss")
    return f


def blocks(k, order, batch):
    base = np.array([order**(k-1)] + [order**i for i in range(k-1)], np.int64)
    total = order**(k-1)
    for i in range(0, total, batch):
        j = np.arange(i, min(i + batch, total), dtype=np.int64)
        yield j[:, None]//base % order


class Star:
    def __init__(self, angles, order, stops):
        """Stops in target order, for an arbitrary injection."""
        self.k = k = len(angles)
        outside = MASK[stops]
        m = outside.sum(axis=0)
        cells = (m > 0)
        part = m[cells] < k
        self.m = m[cells]
        self.live = part
        self.n = k-self.m
        raw = roots(angles, order)
        self.edge = raw[:, :, cells] * outside[:, None, cells, None]
        self.arms = []
        self.pad = 0
        for i, pos in enumerate(stops):
            sites = WINDOW[pos]
            active = np.flatnonzero(m[sites] > 0)
            ids = sites[active]
            rows = np.searchsorted(np.flatnonzero(cells), ids)
            self.arms.append((active, rows, raw[i][:, ids]))
            self.pad += int((4*m[ids]+5).sum())

    def caps(self, b):
        # ext/D approximates the exterior sum A to 2m/D in modulus.
        ext = self.edge[np.arange(self.k), b].sum(axis=1)
        a, c = ext[..., 0], ext[..., 1]
        m, n = self.m, self.n
        r = ceil_root(a*a + c*c)
        q = r + D*n
        peak = 64*self.k*D + (r + 2*m).sum(axis=1)
        active = self.live
        low = np.maximum(0, r[:, active] - 1 - 2*m[active])
        rows = D*n[active]
        charge = (rows*low//(rows+low)).sum(axis=1)
        real = np.zeros((len(b), 64), np.int64)
        imag = np.zeros_like(real)
        for i, (sites, idx, table) in enumerate(self.arms):
            h = table[b[:, i]]
            x, y = h[..., 0], h[..., 1]
            u, v, t = a[:, idx], c[:, idx], q[:, idx]
            real[:, sites] += (2*(u*x+v*y)+t)//(2*t)
            imag[:, sites] += (2*(v*x-u*y)+t)//(2*t)
        credit = ceil_root(real*real+imag*imag).sum(axis=1) + self.pad
        loss = np.maximum(0, charge-credit)
        mass = (q[:, active]+2*m[active]).sum(axis=1)
        reduced = ceil_root(mass*(mass-2*loss))
        return peak + reduced - mass


def grid(angles, order, stops, penalty, batch=1024):
    k = len(stops)
    star = Star(angles, order, stops)
    top = max(int(star.caps(b).max()) for b in blocks(k, order, batch))
    return -((int(penalty)-top*k)*D//(k*k*retention(k, order)))


def chains(angles, stops, order=256):
    """Exact per-chain support for two targets, gridding only the output ratio."""
    need(len(angles) == 2 and 3 <= order <= 512, "two-target chain size")
    i, j = stops
    step = np.subtract(AXES[i], AXES[j]) @ [10, 1]
    items = []
    visited = []
    for start in np.flatnonzero(MASK[i]):
        r = start
        path = [r]
        while not MASK[j, r]:
            r += step
            path.append(r)
        visited.extend(path)
        items.append((len(path), *OUTER[path].sum(axis=0)))
    need(sorted(visited) == list(range(100)) and len(items) == 36, "chain partition")
    lengths, rows, cols = np.array(items, np.int64).T
    need(lengths.max() <= 9, "chain length")
    u, v = screen_data(angles)[0]
    a, c = u-v
    h = np.arange(order, dtype=np.int64)[:, None]
    z = order*(a*rows + c*cols) - 3*D*h*lengths
    period = 3*D*order
    r = abs((z + period//2) % period - period//2)
    error = (rows + cols) * (2*order)
    x = np.maximum(0, r-error)*3141592//(3000000*order*lengths)
    total = int(((D-cosine_loss(x))*lengths).sum(axis=1).max())
    return -((-total)*D//retention(2, order))
