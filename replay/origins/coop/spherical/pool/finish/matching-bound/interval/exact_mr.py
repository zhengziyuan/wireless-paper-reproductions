"""Independent MR-TTS moments and actual transmissions using dyadic intervals."""
from functools import lru_cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/'global'/'interval'))
from dyadic import (I, S, ZERO, ONE, Column, require, number, energy, sub, scale,
                    conj, mul, linear, conjugate_product)
from physical import TERMINALS, M, RV, C, spacecraft
from grid import Q, Setting, pairs

USERS = range(6)
SIZE = M+1
TRI = tuple((i, j) for i in range(SIZE) for j in range(i+1))


def array(a, n):
    require(type(a) is list and len(a) == n, 'array size')
    return a


def entries(column):
    """Recover the interval rectangles enclosing a cached complex vector."""
    r = column.radius
    return [(I(a-r, a+r), I(b-r, b+r)) for a, b in zip(column.real, column.imag, strict=True)]


def command(row):
    sign, u = array(row, 2)
    require(type(sign) is int and sign in (-1, 1) and type(u) is int and abs(u) <= Q,
            'unit-circle coordinate')
    den = Q*Q + u*u
    return number(sign*(Q*Q-u*u), den), number(2*sign*Q*u, den)


def scalar(a, c):
    """A + c e_0 e_0^H. Store only the lower triangle of Hermitian matrices."""
    return [(a[0][0]+c, a[0][1])]+a[1:]


def times(a, c):
    return [scale(x, c) for x in a]


def plus(a, b):
    return [(u+r, v+s) for (u, v), (r, s) in zip(a, b, strict=True)]


def gram(cols):
    require(len(cols) == SIZE, 'lift size')
    return [cols[i].inner(cols[j]) for i, j in TRI]


@lru_cache(maxsize=6)
def external(k):
    _, _, _, _, g, noise, low, high = TERMINALS[k]
    a = [conjugate_product(g[i], g[j]) for i, j in TRI]
    return scalar(a, noise), low, high


class Gram:
    """A = white*I + weight * sum_j u_j u_j^H."""
    def __init__(self, cols, weight, white=ZERO):
        self.cols = cols
        self.n = cols[0].size
        self.weight = weight
        self.white = white
        self.part = weight*sum(v.norm2() for v in cols)
        self.trace = self.n*white+self.part

    def evaluate(self, x):
        return self.white*x.norm2()+self.weight*sum(energy(v.inner(x)) for v in self.cols)

    @lru_cache(maxsize=2048)
    def overlap(self, other):
        """tr(A B), retaining the colored-color cross terms."""
        require(self.n == other.n, 'array size')
        part = sum(energy(v.inner(w)) for v in self.cols for w in other.cols)
        return self.white*other.trace+other.white*self.part+self.weight*other.weight*part

    def lift(self, stream):
        """X^H A X + tr(A C) e_0 e_0^H, X=[d,J], C the stream covariance."""
        y = [Column(v.inner(col) for v in self.cols) for col in stream.path.cols]
        a = times(gram(y), self.weight)
        if self.white.hi:
            a = plus(a, times(stream.raw, self.white))
        return scalar(a, self.overlap(stream.cov))


class User:
    def __init__(self, path, db):
        self.path = path
        self.direct = d = path.cols[0]
        self.cov = cov = Gram(path.incoming, RV, path.white)
        n = cov.n
        # Each of the n M entries of U has squared magnitude K*a.
        a = cov.part/(RV*n*M*(1 if db == 0 else 100))
        self.correction = 2*(n+1)*a*RV
        self.fourth = n*(n+1)*a.square()*M*(2*C+1)*RV.square()
        self.tr2 = cov.overlap(cov)
        self.raw = gram(path.cols)
        self.q = scalar(self.raw, cov.trace)
        # V=2 m^H C m + tr(C^2) + correction*(tr(B)+2 Re m^H Jz) + fourth.
        cross = [scale(v, int(i != 0)+int(j != 0)) for v, (i, j) in zip(self.raw, TRI)]
        h = plus(times(cov.lift(self), 2), times(cross, self.correction))
        self.variance = scalar(h, self.fourth+self.correction*cov.part-self.tr2)

        self.projector = Gram([d], ONE/d.norm2())
        # M (I-P) J J^H (I-P), where |r_m|^2 = C*RV.
        residual = []
        base = entries(d)
        for v in path.incoming:
            coeff = scale(d.inner(v), ONE/d.norm2())
            residual.append(Column(sub(y, mul(x, coeff)) for x, y in zip(base, entries(v))))
        self.error = Gram(residual, M*C*RV)

        # Row representation for primal evaluation, independent of the lifts.
        columns = [entries(v) for v in path.cols]
        self.rows = [Column(conj(a) for a in row) for row in zip(*columns, strict=True)]

    def mean(self, z):
        return Column(v.inner(z) for v in self.rows)

    def variance_at(self, m):
        t = self.cov.part+2*(m.norm2()-m.inner(self.direct)[0])
        return 2*self.cov.evaluate(m)+self.tr2+self.correction*t+self.fourth


@lru_cache(maxsize=16)
def link(db, latitude, rows, cols):
    sat = spacecraft(db, latitude, rows, cols)
    return (Gram([sat.protected], ONE, sat.diffuse),
            tuple(User(p, db) for p in sat.users))


def links(setting):
    rows = setting.rows or 4
    return [link(setting.db, sat.latitude, rows, sat.count//rows) for sat in setting.links()]


def feasible(setting, policy):
    """Actual independent stream powers. No relaxed upper terms are used."""
    require(set(policy) == {'commands', 'square'}, 'control fields')
    xs = [[(ONE, ZERO)]+[command(z) for z in array(row, M)]
          for row in array(policy['commands'], 6)]
    z = [Column(v) for v in xs]
    signal = [ZERO]*6
    den = [t[5]+energy(linear(t[4], u)) for t, u in zip(TERMINALS, xs, strict=True)]
    gt = ZERO
    spare = []
    sats = links(setting)
    for (psi, users), row in zip(sats, array(policy['square'], len(sats)), strict=True):
        p = [number(v, Q) for v in array(row, 6)]
        require(min(v.lo for v in p) >= 0, 'nonnegative stream coefficients')
        m = [u.mean(t) for u, t in zip(users, z, strict=True)]
        watts = ZERO
        for k, tx in enumerate(users):
            q = m[k].norm2()+tx.cov.trace
            watts += p[k]*q
            gt += p[k]*(psi.evaluate(m[k])+psi.overlap(tx.cov))
            signal[k] += p[k]*q.square()
            for i, rx in enumerate(users):
                if i == k:
                    cost = tx.variance_at(m[k])
                else:
                    cost = (energy(m[i].inner(m[k]))+rx.cov.evaluate(m[k])+
                            tx.cov.evaluate(m[i])+rx.cov.overlap(tx.cov))
                require(cost.lo > 0, 'strict MR costs')
                den[i] += p[k]*cost
        spare.append((setting.power()-watts).lo)
    guard = (setting.limit()-gt).lo
    require(min(spare) > 0 and guard > 0, ('strict physical margins', setting.name()))
    ratios = [v/d for v, d in zip(signal, den, strict=True)]
    low = min(v.lo for v in ratios)
    require(low > 0, 'achieved SINR')
    return low, min(spare), guard, max(v.hi-v.lo for v in ratios)
