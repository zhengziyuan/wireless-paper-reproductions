"""A second finite-grid certificate for Figure 19, N=4, M=3.

The ranking uses the statistical equations. Its winner is then evaluated
on all 1000 realizations. A different ordering by finite-sample rate could
give a different winner.

All tests after primitive generation use integers and rational arithmetic.
"""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
import hashlib
import json
import math
import numpy as np

MODES = ('MRT', 'ZF')
PAIRS = ((0, 1), (0, 2), (1, 2))
Q = 1 << 27
B = 1 << 12


def need(ok, why):
    if not ok:
        raise ValueError(why)


def frac(x):
    return F.from_float(float(x))


def xy(z):
    return frac(z.real), frac(z.imag)


def times(u, v):
    return u[0]*v[0]-u[1]*v[1], u[0]*v[1]+u[1]*v[0]


def conj(u):
    return u[0], -u[1]


def square(u):
    return u[0]**2+u[1]**2


def primitives(job, mode):
    """Use the actual order of operations of the frozen binary64 model."""
    g = job['geometry']
    d = job['brute_force_D']
    need(mode in MODES and (job['N'], job['M'], job['power'], job['kappa']) ==
         (4, 3, 1, 100) and 3 <= d <= 18, 'parameter set')
    need(job['region_lower'] == [-1.6, -1.6] and job['region_upper'] == [1.6, 1.6], 'box')
    axis = np.linspace(-1.6, 1.6, d)
    grid = np.asarray([[x, y] for x in axis for y in axis])
    theta, phi = map(np.asarray, (g['elevation'], g['azimuth']))
    dirs = np.c_[np.cos(theta)*np.sin(phi), np.sin(theta)]
    beta = 1e-4*np.asarray(g['distances_m'])**-2.8
    need(np.isfinite(beta).all() and beta.shape == (3,) and beta.min() > 0, 'gain')
    out = {'D': d, 'grid': grid, 'beta': beta, 'mode': mode}
    if mode == 'MRT':
        out['waves'] = np.stack([np.exp(2j*np.pi*(grid @ (dirs[u]-dirs[v])))
                                 for u in range(3) for v in range(3) if u != v])
    else:
        kappa = np.asarray([job['kappa']]*3)
        out['waves'] = np.exp(2j*np.pi*(grid @ dirs.T))
        out['scale'] = np.sqrt(kappa/(kappa+1))
    return out


def graph(grid):
    points = [tuple(map(frac, r)) for r in grid]
    return [[(x-a)**2 + (y-b)**2 >= F(1, 4) for a, b in points] for x, y in points]


def operands(source, compatible):
    beta = list(map(frac, source['beta']))
    k, n, m = F(100), 4, 3
    noise = frac(1e-11)
    waves = source['waves']
    d = source['D']
    terms = {}
    result = dict(grid=source['grid'], compatible=compatible, terms=terms, diagonal=None)
    if source['mode'] == 'MRT':
        need(waves.shape == (6, d*d), 'MRT waves')
        pairs = [(u, v) for u in range(m) for v in range(m) if u != v]
        for pair, phase in zip(pairs, waves, strict=True):
            terms[pair] = [xy(z) for z in phase]
        offset = [noise*n*sum(beta) + sum(beta[u]*beta[v]*n*(2*k+1)/(k+1)**2
                  for v in range(m) if v != u) for u in range(m)]
        result.update(base=offset,
                      numerator=[x*x*(n*n+n*(2*k+1)/(k+1)**2) for x in beta],
                      coefficient={(u, v): beta[u]*beta[v]*k**2/(k+1)**2 for u, v in pairs})
    else:
        need(waves.shape == (d*d, 3), 'ZF waves')
        scale = list(map(frac, source['scale']))
        phasors = [[(frac(z.real)*w, frac(z.imag)*w)
                    for w, z in zip(scale, row, strict=True)] for row in waves]
        diag = [[square(z)/n for z in row] for row in phasors]
        for u, v in PAIRS:
            z = [times(conj(row[u]), row[v]) for row in phasors]
            terms[u, v] = [(r/n, i/n) for r, i in z]
        result.update(diagonal=diag, base=[1/(k+1) for _ in range(m)],
                      eta=[x*(n-m)/(m*noise) for x in beta])
    return result


def product(o, ix, mode):
    """Exact objective product before applying monotone log2."""
    def entry(i, j):
        return tuple(sum(o['terms'][i, j][k][a] for k in ix) for a in range(2))
    need(len(ix) == 4 and all(i < j and o['compatible'][i][j]
         for i, j in combinations(ix, 2)), 'infeasible quadruple')
    if mode == 'MRT':
        den = [o['base'][u]+sum(o['coefficient'][u, v]*square(entry(u, v))
               for v in range(3) if v != u) for u in range(3)]
        need(min(den) > 0, 'MRT denominator')
        return math.prod(1+x/y for x, y in zip(o['numerator'], den, strict=True))
    need(mode == 'ZF', 'method')
    a, b, c = [o['base'][u]+sum(o['diagonal'][i][u] for i in ix) for u in range(3)]
    x, y, z = (entry(i, j) for i, j in PAIRS)
    u, v, w = square(x), square(y), square(z)
    minors = b*c-w, a*c-v, a*b-u
    determinant = a*b*c+2*times(times(x, z), conj(y))[0]-a*w-b*v-c*u
    need(min(a, *minors, determinant) > 0, 'ZF positive definite')
    return math.prod(1+t*determinant/h for t, h in zip(o['eta'], minors, strict=True))


@lru_cache(maxsize=2)
def partitions(packed):
    """Partition every increasing four-set uniquely at its middle gap."""
    legal = np.asarray(packed, dtype=bool)
    n = len(legal)
    need(legal.shape == (n, n) and 9 <= n <= 81 and not legal.diagonal().any()
         and np.array_equal(legal, legal.T), 'compatibility')
    i, j = np.where(np.triu(legal, k=1))
    pp, rr = [], []
    for pair, (a, b) in enumerate(zip(i, j, strict=True)):
        ok = legal[a] & legal[b]
        partners = np.where((i > b) & ok[i] & ok[j])[0]
        pp.append(np.full(len(partners), pair, dtype=np.int32))
        rr.append(partners.astype(np.int32))
    # Second count, this time splitting at the first and second vertex.
    neighbors = [sum(1 << v for v in range(u+1,n) if legal[u,v]) for u in range(n)]
    total = 0
    for a, b in zip(i, j, strict=True):
        mask = neighbors[a] & neighbors[b]
        rest = mask
        while rest:
            bit = rest & -rest
            total += (mask & neighbors[bit.bit_length()-1]).bit_count()
            rest ^= bit
    left, right = np.concatenate(pp), np.concatenate(rr)
    need(total == len(left) == len(right) and 0 < total <= math.comb(n,4), 'four-set counts')
    return i, j, left, right


def qfloor(v):
    return math.floor(v*Q)


def screen(o, mode, i, j):
    """Return a function giving rigorous upper products in units of B^-3."""
    def two(values, bound):
        values = list(values)
        need(len(values) == len(o['grid']) and all(abs(z) <= bound for z in values), 'entry bound')
        f = np.asarray([qfloor(z) for z in values], dtype=np.int64)
        return f[i] + f[j]

    if mode == 'MRT':
        # Conjugate pairs have exactly the same squared norm.
        for u, v in PAIRS:
            need(o['terms'][u,v] == [conj(z) for z in o['terms'][v,u]], 'MRT conjugacy')
        coeff = {(u,v): qfloor(z/o['numerator'][u]) for (u,v), z in o['coefficient'].items()}
        base = [qfloor(z/t) for z,t in zip(o['base'],o['numerator'],strict=True)]
        need(0 < min(base) <= max(base) <= Q and 0 <= min(coeff.values()) <= max(coeff.values()) <= Q, 'MRT scale')
        terms = [[two([z[k] for z in o['terms'][u,v]], 1) for k in range(2)] for u,v in PAIRS]

        def upper(l, r):
            norms = []
            for parts in terms:
                # Each true component times Q is in [sum_floor, sum_floor+4].
                x, y = (p[l] + p[r] for p in parts)
                x = np.maximum(x, np.maximum(-x-4,0))
                y = np.maximum(y, np.maximum(-y-4,0))
                norms.append((x*x+y*y) >> 27)
            den = list(base)
            for (u,v), z in zip(PAIRS, norms, strict=True):
                den[u] = den[u] + ((coeff[u,v]*z) >> 27)
                den[v] = den[v] + ((coeff[v,u]*z) >> 27)
            return scaled_product(B + (B*Q + d - 1)//d for d in den)
        return upper

    need(mode == 'ZF', 'method')
    diag = [two([row[k] for row in o['diagonal']], F(1,3)) for k in range(3)]
    base = [qfloor(z) for z in o['base']]
    need(0 < min(base) <= max(base) <= Q//4, 'ZF diagonal')
    eta = [math.ceil(t*B) for t in o['eta']]
    need(0 < min(eta) <= max(eta) < (1<<24), 'ZF scale')
    parts = [two([z[k] for z in o['terms'][u,v]], F(1,3)) for u,v in PAIRS for k in range(2)]

    def upper(l, r):
        a, b, c = (v[l]+v[r]+t for v, t in zip(diag, base, strict=True))
        x, h, y, k, z, s = (v[l]+v[r] for v in parts)
        u, v, w = x*x+h*h, y*y+k*k, z*z+s*s
        # The true cofactor in units Q^-2 is at least the computed one
        # minus 60 Q. See the entrywise error calculation in README.md.
        low = [(m-64*Q) >> 27 for m in (b*c-w, a*c-v, a*b-u)]
        need(all(t.min() > 0 for t in low), 'cofactor resolution')
        cross = ((x*z-h*s) >> 27)*y + ((x*s+h*z) >> 27)*k
        det = ((a*b) >> 27)*c + 2*cross - a*(w >> 27) - b*(v >> 27) - c*(u >> 27)
        high = (det + 1024*Q + Q-1) >> 27
        need(high.min() > 0 and high.max() <= 128*Q, 'determinant resolution')
        return scaled_product(B + (t*high+d-1)//d for t,d in zip(eta,low,strict=True))
    return upper


def scaled_product(values):
    a, b, c = values
    need(all(x.min() >= B and x.max() < (1<<21) for x in (a,b,c)), 'int64 rate bounds')
    return a*b*c



def certify(o, mode, proposed=None, chunk=65536):
    """Check all feasible four-sets, using exact products for every challenger.

    An optional externally supplied winner speeds up the screen. It must
    survive comparison with every challenger, including the canonical tie rule.
    """
    i, j, left, right = partitions(tuple(map(tuple, o['compatible'])))
    def index(k):
        p, r = int(left[k]), int(right[k])
        return tuple(map(int, (i[p], j[p], i[r], j[r])))
    op = screen(o, mode, i, j)
    engine = hashlib.sha256()
    bound = np.empty(len(left), np.int64)
    for start in range(0, len(left), chunk):
        span = slice(start, start+chunk)
        bound[span] = op(left[span], right[span])
    engine.update(bound.astype('<i8', copy=False).tobytes())
    first = index(np.argmax(bound)) if proposed is None else tuple(proposed)
    target = product(o, first, mode)
    limit = math.ceil(target*B**3)
    candidates = np.flatnonzero(bound >= limit)
    need(len(candidates), 'screen excludes every set')
    value = target
    winners = []
    found = False
    for pos in candidates:
        ix = index(pos)
        z = product(o, ix, mode)
        need(z*B**3 <= int(bound[pos]), 'invalid upper')
        found |= ix == first
        if z > value:
            winners, value = [], z
        if z == value:
            winners.append(ix)
    need(found and winners, 'seed screened out')
    winner = min(winners)
    if proposed is not None:
        need(first == winner and value == target, 'wrong winner or tie rule')
    record = [str(value.numerator),str(value.denominator)]
    return dict(winner=list(winner), exact_product=record,
                product_sha256=hashlib.sha256(json.dumps(record,separators=(',',':')).encode()).hexdigest(),
                feasible=len(left), below=len(left)-len(candidates), exact=len(candidates),
                ties=len(winners), upper_sha256=engine.hexdigest(), integer_threshold=limit)

