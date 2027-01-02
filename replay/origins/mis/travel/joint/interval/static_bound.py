"""Integer enclosures for rectangular array responses and stationary controls.

The decimal prices are proposals. No floating-point eigenvalue, optimizer
objective or figure data enter the spectral certificate.
"""
from decimal import Decimal
from functools import lru_cache
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path

HERE = Path(__file__).resolve().parent
MIS = HERE.parents[2]
core = MIS.parent / 'coop/spherical/pool/finish/global/interval/dyadic.py'
spec = spec_from_file_location('array_dyadic', core)
dy = module_from_spec(spec)
spec.loader.exec_module(dy)
I, S, PI = dy.I, dy.S, dy.PI
need, number, turn = dy.require, dy.number, dy.unit_turn
DIGITS = 12
T = 10**DIGITS                      # ticks per linear SNR unit
EPS = T // 10**6
ROOT2 = number(2).root()


def decimal(z):
    need(type(z) in (Decimal, int), 'exact decimal required')
    return number(*z.as_integer_ratio())


def up(x):
    return -((-x.hi*T)//S)


def mid(x):
    return (x.lo+x.hi)//2


def display(ticks):
    a, b = divmod(abs(ticks), T)
    return ('-' if ticks < 0 else '') + f'{a}.{b:0{DIGITS}d}'


@lru_cache(None)
def axes(k, j):
    """Rows use sin(azimuth), columns use cos(azimuth). Output in turns."""
    need(k > 1 and 0 <= j < k, 'azimuth sample')
    c, s = turn(number(2*j-(k-1), 6*(k-1)))
    return s/(2*ROOT2), c/(2*ROOT2)


@lru_cache(None)
def entry(k, j, r, c):
    u, v = axes(k, j)
    return turn(u*r + v*c)


@lru_cache(None)
def pattern(m, k):
    rows, cols = m
    return tuple(tuple(entry(k, j, r, c) for r in range(rows) for c in range(cols))
                 for j in range(k))


def half_angle(m, k):
    """Upper bound from all sign changes of the support of two rays."""
    if (m, k) == ((1, 64), 4):
        # +/-20 and +/-60. Opposite azimuths agree on a single row.
        delta = axes(k, 1)[1] - axes(k, 0)[1]
        steps, copies = 64, 1
    else:
        need((m, k) == ((8, 8), 2), 'two-direction shape')
        # +/-60. Column direction is identical.
        delta = axes(k, 1)[0] - axes(k, 0)[0]
        steps, copies = 8, 8
    # Only the differences modulo one turn matter. Shift the phase
    # origin to avoid a zero on the boundary of a reduction interval.
    q = []
    for i in range(steps):
        x = i*delta + number(1, 17)
        x = x - x.lo//S
        need(0 < x.lo <= x.hi < S, 'relative phase well inside the unit interval')
        q.append(x)
    q.sort(key=lambda x: -x.lo)
    need(all(x.lo > y.hi for x,y in zip(q,q[1:])), 'strict ordering')
    vectors = [dy.scale(turn(x/2), copies) for x in q]
    total = tuple(sum(z) for z in zip(*vectors))
    best = dy.energy(total).hi
    for z in vectors:
        total = dy.sub(total, dy.scale(z, 2))
        best = max(best, dy.energy(total).hi)
    return up(I(best, best)/100)


def gram(m, k, prices):
    """Check positivity via G = A diag(1/d) A^H and k diagonal terms."""
    A = pattern(m, k)
    d = list(map(decimal, prices['price']))
    w = list(map(decimal, prices['user_weights']))
    need((len(d), len(w)) == (len(A[0]), k) and min(x.lo for x in d+w) > 0,
         'positive prices of the required sizes')
    slope = 100*sum(w)/sum(d)
    b = [slope/x for x in w]
    plain = [dy.Column(r) for r in A]
    paid = [dy.Column(dy.scale(z, 1/p) for z,p in zip(r,d,strict=True)) for r in A]
    G = [[plain[j].inner(paid[i]) for j in range(i+1)] for i in range(k)]
    need(all(t[-1][1].lo <= 0 <= t[-1][1].hi for t in G), 'Hermitian diagonal')
    return b, G


def propose(b, G):
    """Integer midpoint bisection for hints only. Does not certify a sign."""
    k = len(b)
    slopes = [mid(z) for z in b]
    diag = [mid(z[-1][0]) for z in G]
    below = [[(-mid(a), -mid(b)) for a,b in row[:-1]] for row in G]

    def guess(t):
        D = [a*t//T - v for a,v in zip(slopes,diag)]
        M = [row.copy() for row in below]
        for j in range(k):
            p = D[j]
            if p <= 0:
                return False
            for i in range(j+1,k):
                u,v = M[i][j]
                D[i] -= (u*u+v*v)//p
                for h in range(j+1,i):
                    x,y = M[h][j]
                    a,c = M[i][h]
                    M[i][h] = a-(u*x+v*y)//p, c-(v*x-u*y)//p
        return True

    lo, hi = 0, T
    while not guess(hi):
        hi *= 2
        need(hi < 10**6*T, 'spectral proposal bounded')
    while hi-lo > 1:
        t = (lo+hi)//2
        if guess(t):
            hi = t
        else:
            lo = t
    return hi


def sign(b, G, ticks):
    """1 proves strict positivity. -1 proves a negative quadratic form.

    Every Schur step is outward rounded. A pivot interval covering zero
    yields no conclusion and is never used as a denominator.
    """
    k = len(b)
    t = number(ticks,T)
    D = [t*slope-row[-1][0] for slope,row in zip(b,G,strict=True)]
    M = [[(-x,-y) for x,y in row[:-1]] for row in G]
    for j in range(k):
        if D[j].hi < 0:
            return -1
        if D[j].lo <= 0:
            return 0
        for i in range(j+1,k):
            a = M[i][j]
            D[i] -= dy.energy(a)/D[j]
            for h in range(j+1,i):
                x,y = dy.mul(a, dy.conj(M[h][j]))
                M[i][h] = dy.sub(M[i][h], (x/D[j], y/D[j]))
    return 1


def spectral(m, k, prices):
    b, G = gram(m,k,prices)
    t = propose(b,G)
    for pad in (1, 10, 100, 1000):
        low, high = t-1-pad, t+pad
        if low > 0 and sign(b,G,high) == 1 and sign(b,G,low) == -1:
            return low, high
    raise ValueError('weighted eigenvalue undecided')


def certify(m, k, prices):
    """Two endpoints for the weighted relaxation, one upper for the array."""
    rows, cols = m
    lo, hi = spectral(m,k,prices)
    choices = [(hi, 'prices'), ((rows*cols)**2*(T//100), 'coherent')]
    if (m,k) in (((1,64),4), ((8,8),2)):
        choices.append((half_angle(m,k), 'two_rays'))
    best, how = min(choices)
    return lo, hi, best, how
