"""Outward fixed-point arithmetic for these rational-angle settings.

All endpoints, including the inputs to the int64 comparisons, are produced
with integer arithmetic. The word decoder can propose any fourth roots.
"""
from math import factorial, isqrt
from fractions import Fraction
from functools import lru_cache
from echo_cells import scene, controls, need, np

S = 1 << 128
D = 1 << 20


class Box:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        need(type(lo) is int and type(hi) is int and lo <= hi, "integer endpoints")
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, b):
        if type(b) is int:
            return Box(self.lo + b*S, self.hi + b*S)
        return Box(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        if type(b) is int:
            a, c = self.lo*b, self.hi*b
            return Box(min(a, c), max(a, c))
        v = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Box(min(v)//S, -(-max(v)//S))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if type(b) is int:
            need(b > 0, "positive denominator")
            return Box(self.lo//b, -(-self.hi//b))
        need(b.lo > 0, "strictly positive lower endpoint")
        p = b.lo if self.lo < 0 else b.hi
        q = b.hi if self.hi < 0 else b.lo
        return Box((self.lo*S)//p, -((-self.hi*S)//q))

    def root(self):
        need(self.lo >= 0, "nonnegative square root")
        return Box(isqrt(self.lo*S), isqrt(self.hi*S)+1)

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Box(low//S, -(-max(self.lo**2, self.hi**2)//S))

    def pad(self, units):
        return Box(self.lo-units, self.hi+units)

    def lower(self, d=D):
        return self.lo*d//S

    def upper(self, d=D):
        return -(-self.hi*d//S)

    def center(self, d=D):
        m = ((self.lo+self.hi)*d + S)//(2*S)
        need((m-1)*S <= self.lo*d <= self.hi*d <= (m+1)*S, "one unit error")
        return m


ONE = Box(S, S)
ZERO = Box(0, 0)


def rat(v):
    q = Fraction(v)
    return (ONE * q.numerator) / q.denominator


def inverse_tangent(n):
    # atan(1/n) with the alternating tail bounded by the next term.
    need(n >= 5 and n**65 >= S, "atan tail")
    z = ZERO
    for i in range(32):
        z += ONE * ((-1)**i) / ((2*i+1)*n**(2*i+1))
    return z.pad(1)


PI = 16*inverse_tangent(5) - 4*inverse_tangent(239)
need(3141592*S <= PI.lo*10**6, "pi lower endpoint")


def phasor(turns):
    """Quarter-turn reduction and Taylor series through degrees 34, 35."""
    j = (2*(turns.lo+turns.hi) + S//2)//S
    a = (turns*4-j)*PI/2
    need(max(-a.lo, a.hi) <= S and factorial(35) > S, "trigonometric remainder")
    v, w = ONE, a
    u, t = ONE, a
    factor = -a.square()
    for k in range(2, 36, 2):
        u = (u*factor)/(k*(k-1))
        t = (t*factor)/(k*(k+1))
        v += u
        w += t
    v, w = v.pad(1), w.pad(1)
    return ((v, w), (-w, v), (-v, -w), (w, -v))[j % 4]


def inner(a, b):
    return a[0]*b[0] + a[1]*b[1], a[1]*b[0] - a[0]*b[1]


def mag2(a):
    return a[0].square() + a[1].square()


def total(values):
    a, b = zip(*values)
    return sum(a), sum(b)


@lru_cache(None)
def rays(angles):
    out = []
    for p, a in angles:
        az = phasor(rat(a)/360)
        polar = phasor(rat(p)/360)[1]
        out.append(tuple(z * polar for z in az))
    return tuple(out)


@lru_cache(None)
def aperture(angles, incidence):
    return tuple(tuple(phasor(((x+incidence)*r+y*c)/3)
                       for r in range(10) for c in range(10))
                 for x, y in rays(angles))


def decimal_gain(run, dbm):
    """Enclose 10**(-a/b), using an integer comparison to S**b."""
    need(run in ("declared", "archived") and dbm <= 30, "gain input")
    if run == "declared":
        a = Fraction(7388 + 100*(30-dbm), 1000)
        multiplier = ONE
    else:
        a = Fraction(30-dbm, 10)
        multiplier = ONE*4096 / 10**9
    scale, target = 10**a.numerator, S**a.denominator
    lo, hi = 0, S+1
    while lo+1 < hi:
        mid = (lo+hi)//2
        if scale * mid**a.denominator <= target:
            lo = mid
        else:
            hi = mid
    need(scale*lo**a.denominator <= target < scale*hi**a.denominator, "gain bracket")
    return Box(lo, hi)*multiplier


def replay_exact(run, figure, point):
    angles, dbm = scene(figure, point)
    a = aperture(angles, -1)
    eta = decimal_gain(run, dbm)
    words = controls(run, figure, point)
    roots = ((ONE,ZERO), (ZERO,-ONE), (-ONE,ZERO), (ZERO,ONE))
    ratios = []
    for i, v in enumerate(words):
        echoes = []
        for j, row in enumerate(a):
            # inner() conjugates the second factor, hence the reversed roots.
            value = total(inner(z, roots[code]) for z, code in zip(row, v, strict=True))
            echoes.append(mag2(value).square()*eta)
        ratios.append(echoes[i]/(ONE + sum(echoes[:i]+echoes[i+1:])))
    gamma = Box(min(x.lo for x in ratios), min(x.hi for x in ratios))
    return eta, gamma


@lru_cache(None)
def same_power(angles):
    rows = aperture(angles, 0)
    result = ZERO
    for i, u in enumerate(rows):
        for v in rows[:i]:
            h = total(inner(x, y) for x, y in zip(u, v, strict=True))
            power = ((100 + mag2(h).root()) * 50).square()
            result = Box(max(result.lo, power.lo), max(result.hi, power.hi))
    return result
