"""Angle-free screening via exterior fields and non-overlapping translation loops."""
from functools import lru_cache
from itertools import combinations
from echo_cells import np, AXES, MASK, WINDOW, need


@lru_cache(None)
def triangles(k):
    edges = list(combinations(range(k), 2))
    triples = list(combinations(range(k), 3))
    touch = np.zeros((len(triples), len(edges)), bool)
    for m, ids in enumerate(triples):
        for pair in combinations(ids, 2):
            touch[m, edges.index(pair)] = True
    sets = []

    def extend(start, chosen, taken):
        sets.append((chosen.copy(), taken))
        for i in range(start, len(triples)):
            if not np.any(taken & touch[i]):
                chosen[i] = True
                extend(i + 1, chosen, taken | touch[i])
                chosen[i] = False
    extend(0, np.zeros(len(triples), bool), np.zeros(len(edges), bool))
    used = np.array([s for s, t in sets], float)
    free = np.logical_not([t for s, t in sets])
    return np.array(edges), np.array(triples), used, free


def loops(stops, directions):
    """Lower bound on the total pair disagreement on covered rows."""
    k = len(stops)
    if k < 3:
        return np.zeros(len(directions))
    offsets = np.array(AXES)[stops]
    edges, triples, packs, leftover = triangles(k)
    i, j, m = triples.T
    dr = offsets[i] - offsets[j]
    dc = offsets[m] - offsets[j]
    q = np.prod(8 - np.ptp(offsets[triples], axis=1), axis=1)
    curl = (directions[:, m] - directions[:, j]) * dr
    curl -= (directions[:, i] - directions[:, j]) * dc
    turns = (curl.sum(axis=2) / 3 + 0.5) % 1 - 0.5
    cost = 3 * q * (1 - np.cos(turns * (2 * np.pi / 3)))
    values = cost @ packs.T
    i, j = edges.T
    diffs = (directions[:, i] - directions[:, j]) / 3
    deltas = offsets[j] - offsets[i]
    for d in np.unique(deltas, axis=0):
        match = np.flatnonzero((deltas == d).all(axis=1))
        if len(match) < 2:
            continue
        size = 8 - abs(d)
        blocks = leftover[:, match]
        count = blocks.sum(axis=1)
        a, b = np.triu_indices(len(match), 1)
        freq = diffs[:, match[a]] - diffs[:, match[b]]
        # Each frequency coordinate has absolute value < 1. The normalized
        # Fourier sum on the overlap rectangle is a product of sinc ratios.
        need(np.max(abs(freq)) < .99, "frequency alias")
        corr = np.prod(abs(np.sinc(freq * size) / np.sinc(freq)), axis=2)
        square = count + 2 * (corr @ (blocks[:, a] & blocks[:, b]).T)
        values += np.prod(size) * (count - np.sqrt(square))
    return np.maximum(cost.sum(axis=1) / (k - 2), np.max(values, axis=1))


@lru_cache(None)
def gather(k):
    p, q = np.where(~np.eye(k, dtype=bool))
    # On the unit torus collect equal Fourier monomials before using
    # triangle inequalities. Digits are in [-2,2], so base five is enough.
    power = 5 ** p - 5 ** q
    codes = np.r_[power, (power[:, None] - power[None]).ravel()]
    order = np.argsort(codes, kind="stable")
    starts = np.r_[0, np.flatnonzero(np.diff(codes[order])) + 1]
    return p, q, order, starts


def outer(stops, fields, loss, mode=0):
    """Fields has shape (schedules, targets, cells) in stop order."""
    h, k = fields.shape[:2]
    p, q, order, starts = gather(k)
    outside = MASK[stops]
    m = outside.sum(axis=0)
    n = k - m
    # The reference near the exterior is a free tangent parameter.
    ref = np.sqrt(m) if mode == 0 else np.minimum(m, np.sqrt(m) + mode)
    w = n + ref
    inv = 1 / w
    core = np.sum(n + (m + ref ** 2) * .5 * inv)
    corners = inv * (outside[p] & outside[q])
    sites = WINDOW[stops[p]]
    mixed = inv[sites] * outside[q[:, None], sites]
    rows = fields[:, p] * fields[:, q].conj()
    linear = .5 * np.sum(rows * corners, axis=2)
    g = rows[:, np.arange(len(p))[:, None], sites] * mixed
    weights = mixed.sum(axis=0)
    good = weights > 0
    folded = g[:, :, good] / np.sqrt(weights[good])
    sq = (folded @ folded.conj().swapaxes(1, 2)).reshape(h, -1)
    # One global rescaling of all positive weights, chosen from a
    # preliminary majorant of the weighted mixed square.
    gram = np.column_stack((np.zeros_like(linear), sq))
    power = abs(np.add.reduceat(gram[:, order], starts, axis=1)).sum(axis=1)
    total = weights.sum()
    scale = np.sqrt(power / total)
    terms = np.column_stack((linear, sq / (2 * scale[:, None])))
    mixed_bound = scale * total / 2 + abs(
        np.add.reduceat(terms[:, order], starts, axis=1)).sum(axis=1)
    cap = core + mixed_bound - loss / np.max(w)
    perimeter = 64 * k + np.sum(np.sqrt(m))
    corners = (outside[p] & outside[q]) / np.sqrt(np.maximum(m, 1))
    separate = perimeter + .5 * abs(np.sum(rows * corners, axis=2)).sum(axis=1)
    return np.column_stack((separate, separate - loss / k, cap)) / k
