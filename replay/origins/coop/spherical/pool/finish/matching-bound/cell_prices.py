"""An independent reciprocal-power upper relaxation for instantaneous single LEO."""
import numpy as np
from quadratic import direction, require, apply, sym
from gain_box import affine
from mr_models import sandwich, covtrace, vector

CELLS = 128
CAP = 256


def costs(state, term):
    """Known lower bounds on eta/q as a piecewise affine function of y=1/q."""
    k = term.k
    geo, q, e = state.geo[k], term.q, state.e
    limit = direction(q, geo, state.eta[k])
    lo, hi = 1./direction(q, e, 1.), 1./direction(q, e, 1., -1)
    require(0. < lo < hi, 'reciprocal endpoints')
    y = lo+(hi-lo)*(.5-.5*np.cos(np.pi*np.arange(CELLS+1)/CELLS))
    lines = [state.eta[k]*y, np.full_like(y, 1./limit)]
    slopes = np.r_[-np.geomspace(.0125, 5., 12), np.geomspace(.006, .95, 12)]
    for slope in slopes/limit:
        lines.append(slope-y*direction(slope*q-geo, e, 1.))
    # A single minorant guards each segment. At a shared knot, use the
    # lesser of the two incident values. No interpolated chord can exceed
    # the minorant for its cell, including interior line crossings.
    w = np.array(lines)
    chosen = (w[:, 1:]+w[:, :-1]).argmax(axis=0)
    z = np.arange(len(y))
    f = np.minimum(w[np.r_[chosen[0], chosen], z], w[np.r_[chosen, chosen[-1]], z])
    require(f.min() > 0., 'noise floor')
    return y, f


def matrix(state):
    """W[k][i] contains the transmitter k cost to recipient i after GT folding."""
    ch = state.ch
    require(ch.j == 1 and state.fast, 'single instantaneous')
    axis = [costs(state, t) for t in state.terms]
    W = []
    for k, t in enumerate(state.terms):
        y, f = axis[k]
        unit = t.h[:, 0]/np.linalg.norm(t.h[:, 0])
        C = ch.cov[0, k]
        def coefficient(a, sign=-1):
            form = sandwich(t.h, a)+covtrace(a, C)*state.e
            return affine(t, form, apply(a, unit), y, True, sign)

        gt = coefficient(ch.psi[0])/ch.cfg.limit
        require(min(gt) > 0., 'positive GT price')
        slope = 2.*apply(C, unit)+4.*(ch.n+1)*ch.rv*ch.av[0, k]
        own = affine(t, t.variance, slope, y, True)
        err = .25*np.maximum(0., np.diff(gt)*np.diff(f)+np.diff(own)*np.diff(y))
        diagonal = own*y+gt*f-np.maximum(np.r_[err, 0.], np.r_[0., err])
        row = []
        for i in range(6):
            if k == i:
                row.append(diagonal)
                continue
            H = state.all_h[0, i]
            P = vector(H[:, 0]/np.linalg.norm(H[:, 0]))
            F = H[:, 1:]-P@H[:, 1:]
            E = sym(F@F.conj().T)
            lost = ch.trc[0, i]+float(np.trace(E).real)
            body = coefficient(P)
            scatter = coefficient(ch.cov[0, i])
            error = coefficient(E, 1)
            high = state.terms[i].span[1]
            theta = np.sqrt(max(error)/max(1.e-30, min(body)*(high-lost)))
            theta = float(np.clip(theta, .00001, 1.))
            c = (1.-theta)*body
            d = scatter-c*lost-(1./theta-1.)*error
            z, lower = axis[i]
            row.append(c[:, None]+d[:, None]*z+gt[:, None]*lower)
        W.append(row)
    return W


def costs_at(W, region):
    """Fix the source knot. The other five receiver minimizations then separate."""
    output = []
    for k, (a, b) in enumerate(region):
        cols = []
        for i, (left, right) in enumerate(region):
            if k == i:
                cols.append(W[k][k][a:b+1])
            else:
                cols.append(W[k][i][a:b+1, left:right+1].min(axis=1))
        output.append(np.column_stack(cols))
    return output


def price(A, lam):
    cost = np.array([np.min(row@lam) for row in A])
    require(min(cost) > 0. and min(lam) > 0., 'positive prices')
    return float(max(lam/cost)), cost


def choose(W, region):
    A = costs_at(W, region)
    lam = np.ones(6)/6.
    best = np.inf
    selected = None
    for _ in range(80):
        val, cost = price(A, lam)
        if val < best:
            best, selected = val, lam
        if val <= (1.+1.e-8)*min(lam/cost):
            break
        lam = .2*lam+.8*cost/cost.sum()
    saved = [float(format(v, '.12g')) for v in selected]
    bound, _ = price(A, np.array(saved))
    return dict(val=bound, lam=saved, region=region, A=A)


def split(W, leaf):
    region, A = leaf['region'], leaf['A']
    lam = np.array(leaf['lam'])
    col = [a@lam for a in A]
    idx = np.array([int(p.argmin()) for p in col])
    B = np.stack([a[v] for a, v in zip(A, idx)])
    # Approximate left Perron weights affect only the choice of a split.
    x = np.ones(6)/6.
    for _ in range(20):
        h = x@np.maximum(0., B)
        x = .3*x+.7*h/h.sum()
    choice, prev = None, 0.
    for i, (a, b) in enumerate(region):
        if b-a <= 1:
            continue
        costs = []
        for k in range(6):
            if k == i:
                costs.append(x[k]*col[k])
            else:
                r = idx[k]+region[k][0]
                costs.append(x[k]*lam[i]*W[k][i][r, a:b+1])
        d = np.array(costs)
        low = np.minimum.accumulate(d, axis=1).sum(axis=0)[1:-1]
        high = np.minimum.accumulate(d[:, ::-1], axis=1).sum(axis=0)[::-1][1:-1]
        score = np.minimum(low, high)+.025*np.maximum(low, high)-1.025*d.min(axis=1).sum()
        span = np.arange(1, b-a)
        score *= np.minimum(span, b-a-span)/(b-a)+.2
        k = int(score.argmax())
        if score[k] > prev+1.e-14:
            prev = float(score[k])
            choice = (i, a+k+1)
    return choice


def search(state):
    W = matrix(state)
    nodes = [choose(W, ((0, CELLS),)*6)]
    while len(nodes) < CAP:
        idx = int(np.argmax([x['val'] for x in nodes]))
        node = nodes[idx]
        pos = split(W, node)
        if pos is None:
            break
        nodes.pop(idx)
        k, m = pos
        a, b = node['region'][k]
        for pair in ((a, m), (m, b)):
            sub = list(node['region'])
            sub[k] = pair
            nodes.append(choose(W, tuple(sub)))
    packet = [[v for z in n['region'] for v in z]+n['lam'] for n in nodes]
    return dict(price_regions=packet, upper=max(n['val'] for n in nodes)*1.00000002)
