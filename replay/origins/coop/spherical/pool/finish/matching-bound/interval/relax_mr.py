"""All-command MR relaxation, with vertex-dependent prices and no search tree."""
from exact_mr import (S, I, M, ZERO, ONE, USERS, Setting, array, require, number,
                      times, plus, links, external)
from matrix_bound import Ledger


def normals():
    # A full revolution. Each turn is strictly smaller than a right angle.
    quadrant = [(5, 0), (5, 2), (5, 5), (2, 5)]
    for _ in range(4):
        yield from quadrant
        quadrant = [(-y, x) for x, y in quadrant]


def vertices(sats, book, k):
    """Enclose all possible receive gains of user k under one phase command."""
    eta, low, _ = external(k)
    q = [users[k].q for _, users in sats]
    hi = [book.ratio(v, eta, low) for v in q]
    lo = [book.ratio(v, eta, low, -1) for v in q]
    require(all(0 < a.lo < b.lo for a, b in zip(lo, hi, strict=True)), 'gain range')
    if len(sats) == 1:
        return [(lo[0],), (hi[0],)]
    require(len(sats) == 3, 'triple')
    edges = []
    for a, b in normals():
        if a*b:
            target = plus(times(q[0], a/hi[0]), times(q[2], b/hi[2]))
            bound = book.ratio(target, eta, low)
        else:
            j, s = (0, a) if a else (2, b)
            bound = number(s) if s > 0 else (s*lo[j]/hi[j]).upper()
        edges.append((a, b, bound))
    v = []
    for (a, b, c), (x, y, z) in zip(edges, edges[1:]+edges[:1]):
        det = a*y-b*x
        require(det > 0, 'normal order')
        left = hi[0]*(y*c-b*z)/det
        right = hi[2]*(a*z-x*c)/det
        require(min(left.lo, right.lo) > 0, 'positive outer gains')
        v.extend([(left, mid, right) for mid in (lo[1], hi[1])])
    return v


def scene(setting):
    return Setting(setting.db, 1, setting.latitude, setting.rows).name()


def lower(a):
    return I(a, a)


def cross(user, gains, body, diffuse, error, top, eta0, eta1):
    """Transmission cost lower bounds at two modes and each recipient vertex."""
    lost = (user.cov.trace+user.error.trace).upper()
    floor = (top-lost)*lower(min(z.lo for z in body))
    if floor.lo <= 0:
        theta = ONE
    else:
        hint = lower(max(z.hi for z in error))/floor
        theta = lower(min(S, max(number(1, 100000).hi, hint.root().hi)))
    require(0 < theta.lo <= theta.hi <= S, 'Young parameter')
    # Keep a common mixing weight across the two transmitter endpoints.
    active, plain, mix = [], [], ONE
    for b, v, e in zip(body, diffuse, error, strict=True):
        c = (ONE-theta)*b
        d = v-c*lost-(ONE/theta-1)*e
        offset = lower(min((d/eta0).lo, (d/eta1).lo))
        row = [c*u+offset for u in gains]
        base = (v/eta1).lower()
        worst = min(t.lo for t in row)
        if worst < 0:
            w = (base/(base-lower(worst))).lo
            mix = lower(min(mix.lo, w*999//1000))
        active.append(row)
        plain.append(base)
    require(0 <= mix.lo <= S, 'diffuse mixture')
    return [[(mix*x+(ONE-mix)*p).lo for x in row]
            for row, p in zip(active, plain, strict=True)]


def relax(setting, book):
    """Build the signal ceilings and cost floors once for twelve GT limits.

    All integer entries in a mode are in units of 1/S. No objective value,
    original phase or power state enters the construction.
    """
    sats = links(setting)
    points = [vertices(sats, book, k) for k in USERS]
    modes = []
    for j, (psi, users) in enumerate(sats):
        span = [book.span(t.q) for t in users]
        for k, t in enumerate(users):
            gain = [[v[j] for v in vertices_i] for vertices_i in points]
            direct = t.direct.norm2()
            def charge(a, sign=-1):
                hint = a.evaluate(t.direct)/direct
                return book.affine(a.lift(t), t, hint, span[k], sign)
            gt = charge(psi)
            if min(v.lo for v in gt) <= 0:
                gt = [psi.white, psi.white]
            require(min(v.lo for v in gt) > 0, 'positive GT cost')
            slope = 2*t.cov.evaluate(t.direct)/direct+2*t.correction
            own = book.affine(t.variance, t, slope, span[k])
            cost = []
            for i, u in enumerate(users):
                _, eta0, eta1 = external(i)
                if i == k:
                    cost.append([[(v/eta1).lo]*len(points[i]) for v in own])
                else:
                    body = charge(u.projector)
                    diffuse = charge(u.cov)
                    error = charge(u.error, 1)
                    cost.append(cross(u, gain[i], body, diffuse, error, span[i][1], eta0, eta1))
            # u=q/eta = (1-l/q)u + l/eta <= (1-l/q)u + l/eta_min.
            # The exact coefficient is affine in y=1/q, as are the costs.
            first = span[k][0]
            intercept = first/external(k)[1]
            for m, q in enumerate(span[k]):
                signal = [((ONE-first/q)*u+intercept).hi for u in gain[k]]
                require(min(signal) > 0, 'positive relaxed signals')
                modes.append((k, signal, [cost[i][m] for i in USERS], gt[m].lo))
    book.finish()
    return modes


def ceiling(modes, cents, prices):
    """Price every one of the 2^6 or 32^6 possible vertex tuples at once."""
    require(type(cents) is int and 1 <= cents <= 12, 'normalized GT limit')
    n = len(modes[0][1])
    require(n in (2, 32) and len(modes) == (12 if n == 2 else 36), 'mode count')
    for row in array(prices, 6):
        require(all(type(p) is int and 0 < p <= 1 << 100 for p in array(row, n)),
                'positive vertex prices')
    largest = 0
    smallest = None
    for k, a, cost, gt in modes:
        charge = (100*gt)//cents
        others = sum(min(v*(b+charge) for v, b in zip(prices[i], cost[i], strict=True))
                     for i in USERS if i != k)
        for lam, x, y in zip(prices[k], a, cost[k], strict=True):
            d = others+lam*(y+charge)
            require(d > 0, 'positive price after GT folding')
            smallest = d if smallest is None else min(smallest, d)
            largest = max(largest, (S*lam*x+d-1)//d)
    return largest, len(modes)*n, smallest


def certified_modes(setting, records):
    book = Ledger(records)
    modes = relax(setting, book)
    return modes, book
