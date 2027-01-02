"""Directed integer implementation of the unpriced, angle-free schedule cap."""
from functools import lru_cache
from echo_cells import np, need, AXES, MASK, WINDOW, batches
from loop_screen import triangles, gather
from exact_geometry import D, ONE, rays, aperture, inner


def ceil_root(x):
    """Binary64 proposes an integer. Only checked integer inequalities matter."""
    need(x.dtype == np.int64 and np.min(x) >= 0 and np.max(x) < 2**62,
         "root domain")
    a = np.sqrt(x).astype(np.int64)
    need(np.min(a) >= 0 and np.max(a) <= 2**31, "root size")
    y = a + (a*a < x)
    need(np.all(y*y >= x) and np.all((y == 0) | ((y-1)**2 < x)), "root bracket")
    return y


def size(a, b):
    """Integer upper bound on |a+ib|/D, with safe argument scaling."""
    top = max(int(np.max(abs(a))), int(np.max(abs(b))))
    extra = max(1, (top//D >> 30)+1)
    scale = D*extra
    x = (abs(a)+scale-1)//scale
    y = (abs(b)+scale-1)//scale
    need(np.max(x) <= 2**30+1 and np.max(y) <= 2**30+1, "norm size")
    return ceil_root(x*x+y*y)*extra


def complex_gram(g, h):
    a = g[..., 0]
    b = g[..., 1]
    x = h[..., 0].swapaxes(-1, -2)
    y = h[..., 1].swapaxes(-1, -2)
    return a @ x + b @ y, b @ x - a @ y


@lru_cache(None)
def screen_data(angles):
    k = len(angles)
    need(2 <= k <= 6 and D == 2**20, "screen size")
    directions = np.array([[x.center() for x in row] for row in rays(angles)], np.int64)
    need(np.max(abs(directions)) <= D, "direction range")
    radial = np.array([(ONE*m).root().upper() for m in range(k+1)], np.int64)
    weights = [ONE/(k-m+(ONE*m).root()) for m in range(k+1)]
    inv = np.array([a.upper() for a in weights], np.int64)
    lines = aperture(angles, 0)
    raw = [[[inner(x, y) for x, y in zip(a, b)] for b in lines] for a in lines]
    table = np.array([[[[[(x*w).center(), (y*w).center()] for x, y in z]
                         for z in v] for v in raw] for w in weights], np.int64)
    need(np.max(abs(table)) <= D, "unit-size table")
    # Normalised inner products of any two pair frequencies on a rectangle.
    plain = np.array([[[[x.center(), y.center()] for x, y in z]
                       for z in v] for v in raw], np.int64).reshape(k*k, 10, 10, 2)
    need(np.max(abs(plain)) <= D, "unit-size product")
    archive = {}
    for dr in range(3):
        for dc in range(3):
            h, w = 8-dr, 8-dc
            g = plain[:, :h, :w, :].reshape(k*k, h*w, 2)
            a, b = complex_gram(g, g)
            # At most 2/D per complex entry, so < 5/D per product.
            archive[dr, dc] = np.minimum(D, -(-size(a, b)//(h*w))+5)
    return directions, radial, inv, table, archive


def curl_penalty(z):
    """Lower enclosure of 1-cos(wrap(2 pi z/(3D))/3), allowing +/-16/D."""
    radius = np.maximum(0, abs((z + 3*D//2) % (3*D) - 3*D//2)-16)
    x = (radius * 6283184)//9000000
    return cosine_loss(x)


def cosine_loss(x):
    """Lower 1-cos via an increasing minorant in t=x²."""
    t = x*x//D
    need(np.max(t)*10 < 25*D, "Taylor radius")
    a = -(-D//40320)
    b = D//720 - (t*a+D-1)//D
    c = -(-D//24) - t*b//D
    d = D//2 - (t*c+D-1)//D
    return t*d//D


def cycle_cost(stops, perms, angles):
    k = len(stops)
    if k == 2:
        return np.zeros(len(perms), np.int64)
    rays_int, _, _, _, archive = screen_data(angles)
    directions = rays_int[perms]
    sites = np.array(AXES, np.int64)[stops]
    edges, triples, packs, left = triangles(k)
    i, j, l = triples.T
    temp = (directions[:, l] - directions[:, j])*(sites[i] - sites[j])
    temp -= (directions[:, i] - directions[:, j])*(sites[l] - sites[j])
    counts = np.prod(8 - np.ptp(sites[triples], axis=1), axis=1)
    cost = 3 * counts * curl_penalty(temp.sum(axis=2))
    values = cost @ packs.astype(np.int64).T
    i, j = edges.T
    edges_id = perms[:, i]*k + perms[:, j]
    deltas = sites[j] - sites[i]
    for d in np.unique(deltas, axis=0):
        ids = np.flatnonzero((deltas == d).all(axis=1))
        if len(ids) < 2:
            continue
        blocks = left[:, ids]
        count = blocks.sum(axis=1)
        a, b = np.triu_indices(len(ids), 1)
        rho = archive[tuple(abs(d))][edges_id[:, ids[a]], edges_id[:, ids[b]]]
        square = count*D + 2 * (rho @ (blocks[:, a] & blocks[:, b]).T)
        values += np.prod(8-abs(d)) * (count*D-ceil_root(square*D))
    return np.maximum(cost.sum(axis=1)//(k-2), values.max(axis=1))


def exterior(stops, perms, angles, fraction=(4, 5)):
    """Upper bound on the sum before covered-pair penalties, scaled by 2D."""
    k = len(stops)
    num, den = fraction
    need(1 <= num <= den <= 32 and 2*num >= den, "mixed tangent")
    _, radial, inv, table, _ = screen_data(angles)
    p, q, order, starts = gather(k)
    outside = MASK[stops]
    m = outside.sum(axis=0)
    core = ((k-m)*D + m*inv[m]).sum()
    pair = (outside[p] & outside[q])
    both = np.einsum("pr,rijc->pijc", pair.astype(np.int64), table[m, :, :, np.arange(100)])
    linear = both[np.arange(len(p)), perms[:, p], perms[:, q]]
    sites = WINDOW[stops[p]]
    free = outside[q[:, None], sites]
    g = table[m[sites], perms[:, p, None], perms[:, q, None], sites] * free[..., None]
    z = ((inv[m[sites]] * free).sum(axis=0)*num + den-1)//den
    w = np.maximum(1, z)
    y = (2*D*g + w[:, None]) // (2*w[:, None])
    need(np.max(abs(g))*2 <= D and np.max(abs(y)) <= 2*D, "mixed product range")
    a, b = complex_gram(g, y)
    # All coefficients are in units 1/D^2. Sum equal Fourier powers
    # before taking absolute values.
    def collect(s, v):
        h = np.column_stack((s*D, v.reshape(len(perms), -1)))
        return np.add.reduceat(h[:, order], starts, axis=1)
    terms = size(collect(linear[..., 0], a), collect(linear[..., 1], b))
    activity = free.sum(axis=0)
    error = 2*pair.sum() + 4*free.sum() + (activity**2).sum()
    return 2*core + z.sum() + terms.sum(axis=1) + error


def screen(angles):
    """Enumerate every class, yielding per-assignment upper bounds in 1/D."""
    k = len(angles)
    for stops, perms in batches(k):
        penalty = cycle_cost(stops, perms, angles)
        base = exterior(stops, perms, angles)
        limit = -((2*penalty - base*k)//(2*k*k))
        yield stops, perms, limit, penalty
