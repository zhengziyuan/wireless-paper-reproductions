"""Closed real intervals with integer endpoints in units of 2**-176.

The verifier does not use platform floating-point arithmetic, BLAS, libm
elementary functions or saved physical channel arrays. A complex scalar
is a tuple of real intervals. All sign and range requirements are checked.
"""
from math import factorial, isqrt

BITS = 176
S = 1 << BITS


def require(ok, label):
    if not ok:
        raise ValueError(label)


class I:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        require(type(lo) is int and type(hi) is int and lo <= hi, 'dyadic endpoints')
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        if type(other) is int:
            return I(self.lo + S*other, self.hi + S*other)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if type(other) is int:
            a, b = self.lo*other, self.hi*other
            return I(min(a,b), max(a,b))
        ends = (self.lo*other.lo, self.hi*other.lo,
                self.lo*other.hi, self.hi*other.hi)
        return I(min(ends) >> BITS, -((-max(ends)) >> BITS))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if type(other) is int:
            require(other > 0, 'positive divisor')
            return I(self.lo//other, -((-self.hi)//other))
        require(other.lo > 0, 'positive interval divisor')
        # For a negative value the smaller denominator is the lower end.
        left = other.hi if self.lo >= 0 else other.lo
        right = other.lo if self.hi >= 0 else other.hi
        return I((self.lo*S)//left, -((-self.hi*S)//right))

    def __rtruediv__(self, other):
        return number(other)/self

    def square(self):
        a, b = self.lo**2, self.hi**2
        low = 0 if self.lo <= 0 <= self.hi else min(a,b)
        return I(low >> BITS, -((-max(a,b)) >> BITS))

    def root(self):
        require(self.lo >= 0, 'nonnegative radicand')
        a, b = isqrt(S*self.lo), isqrt(S*self.hi)
        return I(a, b + int(b*b != S*self.hi))

    def pad(self, units=1):
        return I(self.lo - units, self.hi + units)

    def upper(self):
        return I(self.hi, self.hi)

    def lower(self):
        return I(self.lo, self.lo)


def number(n, d=1):
    require(type(n) is int and type(d) is int and d > 0, 'rational input')
    return I(n*S//d, -((-n*S)//d))


def nth_root(n, k):
    """Positive k-th root of a positive integer, by bisection."""
    require(type(n) is int and type(k) is int and n > 0 and k > 0, 'integer root')
    target = n*S**k
    a, b = 0, 1 << ((target.bit_length()+k-1)//k)
    while b - a > 1:
        m = (a+b)//2
        if m**k <= target:
            a = m
        else:
            b = m
    require(a**k <= target < b**k, 'root bracket')
    return I(a,b)


def arctan_small(x):
    require(max(-x.lo,x.hi)*4 <= S and 4**101 > S, 'arctangent radius')
    # Alternating series through degree 99, remainder <= (1/4)^101.
    q = -x.square()
    p = x
    ans = x
    for m in range(1, 50):
        p = p*q
        ans += p/(2*m+1)
    return ans.pad()


PI = 16*arctan_small(number(1,5)) - 4*arctan_small(number(1,239))
ONE = number(1)
ZERO = number(0)


def angle_degrees(tangent):
    require(tangent.lo > 0, 'positive offset angle')
    x = tangent
    for _ in range(2):
        x = x/(1 + (1+x.square()).root())
    return arctan_small(x)*720/PI


def unit_turn(turns):
    """exp(2 pi i turns) with exact integer quadrant reduction."""
    # Any integer k works if the resulting angular interval lies in [-1,1].
    k = (2*(turns.lo+turns.hi)+S//2)//S
    x = (4*turns-k)*PI/2
    require(max(-x.lo,x.hi) <= S and factorial(48) > S, 'sine/cosine remainder')
    a, b = ONE, x
    u, v = a, b
    q = -x.square()
    for m in range(2, 48, 2):
        a = (a*q)/(m*(m-1))
        b = (b*q)/(m*(m+1))
        u += a
        v += b
    u, v = u.pad(), v.pad()
    return ((u,v),(-v,u),(-u,-v),(v,-u))[k % 4]


def lobe(x):
    """J1(x)/(2x) + 36 J3(x)/x^3, including the boresight limit."""
    require(x.lo >= 0 and x.hi <= 4*S, 'pattern domain')
    # Terms 0..40. Both tails decrease and their combined magnitude
    # is at most 2*4^41/(41!)^2 since x^2/4 <= 4.
    require(2*4**41*S < factorial(41)**2, 'pattern remainder')
    a, b = number(1,4), number(3,4)
    total = a+b
    q = -x.square()/4
    for m in range(1,41):
        a = (a*q)/(m*(m+1))
        b = (b*q)/(m*(m+3))
        total += a+b
    return total.pad()


def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def sub(a,b):
    return a[0]-b[0], a[1]-b[1]


def conj(a):
    return a[0], -a[1]


def scale(a,k):
    return a[0]*k, a[1]*k


def mul(a,b):
    r,s = a
    t,u = b
    return r*t-s*u, r*u+s*t


def energy(a):
    return a[0].square()+a[1].square()


def conjugate_product(a, b):
    return mul(conj(a), b)


def linear(v, q):
    require(len(v) == len(q) and len(v) > 0, 'complex linear form')
    r, i = ZERO, ZERO
    for a,b in zip(v,q):
        x,y = mul(a,b)
        r += x
        i += y
    return r,i


class Column:
    """Complex vector using exact integer centres and one error per component."""
    __slots__ = ('size','real','imag','peak','radius')

    def __init__(self, seq):
        real, imag = zip(*seq)
        self.real = tuple((a.lo+a.hi)//2 for a in real)
        self.imag = tuple((a.lo+a.hi)//2 for a in imag)
        self.peak = max(map(abs, self.real+self.imag))
        self.radius = max(a.hi-b for a,b in zip(real+imag, self.real+self.imag))
        self.size = len(real)

    def inner(self, other):
        """Conjugate dot product. Accumulate before dividing by S."""
        n = self.size
        require(n == other.size, 'inner product shape')
        e = 2*n*(self.peak*other.radius + self.radius*(other.peak+other.radius))
        real = imag = 0
        for a,b,c,d in zip(self.real,self.imag,other.real,other.imag):
            real += a*c + b*d
            imag += a*d - b*c
        return (I((real-e) >> BITS, -((-(real+e)) >> BITS)),
                I((imag-e) >> BITS, -((-(imag+e)) >> BITS)))

    def norm2(self):
        return self.inner(self)[0]
