"""Recheck a tiny utility difference on normalized physical controls.

This is a high-precision evaluation of the *same real-valued problem*,
conditional on the input channel coefficients supplied in binary64.
It is not an interval enclosure. No new channel is drawn here.
"""
from decimal import Decimal as D, localcontext
from math import pi
from gather import need
from channels import NOISE
from model import K0

ZERO = (D(0), D(0))
ONE = D(1)
TAU = D('6.28318530717958647692528676655900576839433879875021')


def number(x):
    return D.from_float(float(x))


def pair(x):
    return number(x.real), number(x.imag)


def power(a):
    return a[0]*a[0] + a[1]*a[1]


def scale(a,t):
    return t*a[0], t*a[1]


def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def prod(a,b):
    return a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0]


def dot(a,b):
    """Hermitian inner product."""
    p = q = D(0)
    for (s,t),(u,v) in zip(a,b,strict=True):
        p += s*u+t*v
        q += s*v-t*u
    return p,q


def cis(x):
    if not x:
        return ONE,D(0)
    x = x.remainder_near(TAU)
    y = -x*x
    c,s = ONE,x
    a,b = c,s
    for j in range(2,90,2):
        a = a*y/(j*(j-1))
        b = b*y/(j*(j+1))
        c += a
        s += b
        if abs(a)+abs(b) < D('1e-41'):
            break
    return c,s


def rays(ap,angles):
    """One list per ray, Cartesian rotations followed by aperture sums."""
    (cx,sx),(cy,sy),(cz,sz) = [cis(number(t)) for t in angles]
    grid = [(number(i),number(j)) for i,j,_ in ap.pos]
    k = number(K0)
    columns = []
    for ray,offset in zip(ap.u[0], ap.offset[0], strict=True):
        a,b,c = map(number,ray)
        b,c = cx*b+sx*c, -sx*b+cx*c
        a,c = cy*a-sy*c, sy*a+cy*c
        a,b = cz*a+sz*b, -sz*a+cz*b
        if c <= 0:
            columns.append([ZERO]*len(grid))
            continue
        amp = number(ap.peak) * (c if ap.b else ONE)
        os = scale(cis(k*number(offset)),amp)
        u = {i:prod(os,cis(k*i*a)) for i in {i for i,j in grid}}
        v = {j:cis(k*j*b) for j in {j for i,j in grid}}
        columns.append([prod(u[i],v[j]) for i,j in grid])
    taps = [pair(t) for t in ap.taps[0,0]]
    users = []
    for j in range(0,len(taps),2):
        users.append([add(prod(taps[j],a),prod(taps[j+1],b))
                      for a,b in zip(columns[j],columns[j+1],strict=True)])
    return users+columns[len(taps):-2],columns[-2:]


def utility(x,state):
    """Reimpose ideal phase modulus and total power before comparing."""
    need(not x.archive, 'masked model only')
    w,p,r = state
    with localcontext() as ctx:
        ctx.prec = 34
        f,b = rays(x.bs,r[:3])
        if x.enabled:
            t = [scale(z,ONE/power(z).sqrt()) for z in map(pair,p)]
            g,d = rays(x.ris,r[3:])
            for j in range(len(f)):
                y = [prod(a,c) for a,c in zip(t,g[j],strict=True)]
                for i in range(2):
                    coeff = prod(pair(x.cross[0,0,i]),dot(d[i],y))
                    f[j] = [add(a,prod(u,coeff)) for a,u in zip(f[j],b[i],strict=True)]
        beams = [list(map(pair,col)) for col in w.T]
        ratio = number(x.watts)/sum(power(a) for col in beams for a in col)
        rate = D(0)
        overlap = square = D(0)
        for i,y in enumerate(f):
            powers = [ratio*power(dot(y,col)) for col in beams]
            if i < x.k:
                signal = powers.pop(i)
                rate += (ONE+signal/(number(NOISE)+sum(powers))).ln()
            else:
                a = sum(powers)
                square += a*a
                overlap += a*number(x.desired[i-x.k])
        need(overlap>0 and square>0, 'positive high-precision profile')
        nmse = ONE-overlap**2/(square*number(x.energy))
        return rate/D(2).ln() - number(x.rho)*nmse
