"""Reconstruct the 96 Figure 11 comparisons from decimal physical inputs.

All geometric path lengths use three-dimensional element-to-element
distances. As in D1-D2 the *amplitude* is fixed at the reference points.
No angle, distance, channel or gain is an input from the plotting layer.
"""
from dataclasses import dataclass
from functools import lru_cache

from dyadic import (I,S,PI,ONE,ZERO,Column,require,number,nth_root,unit_turn,
                    angle_degrees,lobe,energy,scale,mul)

EARTH = 6_378_000
FREE = (ONE/(160*PI)).square()/(number(1_380_649,10**29)*number(2353,10)*10**8)
RU = number(4,1000)
C = 10
RV = RU/(1+C)
METRES = 40       # carrier cycles per metre
M = 25


def diff(x,y):
    return tuple(a-b for a,b in zip(x,y,strict=True))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def norm2(x):
    return sum(a.square() for a in x)


def unit(x):
    q = norm2(x).root()
    return tuple(d/q for d in x)


def cross(a,b):
    x,y,z = a
    u,v,w = b
    return (y*w-z*v,z*u-x*w,x*v-y*u)


def location(lat,lon,height=0):
    """Latitude and longitude in thousandths of a degree."""
    a,b = unit_turn(number(lat,360000))
    c,d = unit_turn(number(lon,360000))
    return tuple((EARTH+height)*p for p in (a*c,a*d,b))


def aperture(origin,normal,initial,rows,cols,pitch):
    a = unit(diff(initial,tuple(dot(initial,normal)*s for s in normal)))
    b = cross(normal,a)
    return [tuple(x+pitch*(r*u+c*v) for x,u,v in zip(origin,a,b,strict=True))
            for r in range(rows) for c in range(cols)]


def phasor(x,y):
    return unit_turn(METRES*norm2(diff(x,y)).root())


USERS = ((-2000,102000),(-2000,100000),(0,100000),
         (0,102000),(2000,102000),(2000,100000))
GT = location(0,100000)
GEO = location(0,100000,36_000_000)
GX = unit(diff(GT,GEO))


def receiver_gain(sat, latitude):
    """Only two branches of the protected terminal gain occur in this grid."""
    ray = diff(sat,GT)
    height = -dot(GX,ray)
    require(height.lo > 0, 'visible spacecraft')
    if latitude == 0:
        # Same meridian and latitude as GT. The zenith angle is exactly zero.
        return 400*nth_root(10**21,25)
    angle = angle_degrees(norm2(cross(GX,ray)).root()/height)
    # sqrt(9.4+5 log10(20)) < sqrt(19.4) < 4.75
    require(angle.lo*4 > 19*S and angle.hi*10 < 331*S, 'off-axis branch')
    return nth_root(10**29,10)/(angle.square()*angle.root())


def high_gain(dst,rx,boresight=False):
    ray = diff(dst,GEO)
    if boresight:
        beam = ONE
    else:
        x = 80*PI*norm2(cross(GX,unit(ray))).root()
        require(x.lo*100000 > S, 'nonzero pattern argument')
        beam = lobe(x)
    require(beam.lo > 0, 'power pattern')
    return (10**6*rx)*beam*FREE/norm2(ray)


def ground(lat,lon):
    dst = location(lat,lon)
    base = location(lat,lon+1)
    panels = aperture(base,unit(diff(dst,base)),(ZERO,ZERO,ONE),5,5,ONE)
    legs = [scale(phasor(p,dst),(C*RV).root()) for p in panels]
    d = high_gain(dst,10,(lat,lon)==(0,100000))
    r = high_gain(base,1)
    a,b = (d*1000/1001).root(),(r*1000/1001).root()
    g = [scale(phasor(GEO,dst),a)] + [
        scale(mul(phasor(GEO,p),z),b) for p,z in zip(panels,legs,strict=True)]
    noise = ONE + d/1001 + r*M*RU/1001 + RV*M*r*1000/1001
    radii = [energy(v).root() for v in g]
    edge = radii[0]-sum(radii[1:])
    margin = I(max(0,edge.lo),max(0,edge.hi))
    return (dst,base,panels,legs,g,noise,
            (noise+margin.square()).lower(), (noise+sum(radii).square()).upper())


TERMINALS = [ground(*u) for u in USERS]


@dataclass
class Path:
    # cols = [direct, incident_1 * terminal_1, ...].  Incident
    # columns are also retained separately for the scattering quadratic.
    cols: list
    incoming: list
    white: I


@dataclass
class Downlink:
    latitude: int
    count: int
    protected: Column
    diffuse: I
    users: list


@lru_cache(maxsize=8)
def bare(latitude,rows,cols):
    sat = location(latitude,100000,550000)
    tx = aperture(sat,unit(tuple(-q for q in sat)),(ONE,ZERO,ZERO),rows,cols,number(1,4))
    t = [phasor(x,GT) for x in tx]
    gain = 100*receiver_gain(sat,latitude)*FREE/norm2(diff(sat,GT))
    paths = []
    for dst,base,panels,legs,*_ in TERMINALS:
        d = [phasor(x,dst) for x in tx]
        u = [[phasor(x,p) for x in tx] for p in panels]
        paths.append((d,u,1000*FREE/norm2(diff(dst,sat)),100*FREE/norm2(diff(base,sat))))
    return t,gain,paths


@lru_cache(maxsize=16)
def spacecraft(db,latitude,rows,cols):
    require(db in (0,20), 'Rician factor')
    k = 1 if db == 0 else 100
    gt,gt_gain,paths = bare(latitude,rows,cols)
    tv = gt_gain/(1+k)
    protected = Column(scale(z,(k*tv).root()) for z in gt)
    users = []
    for (d,u,nn,nr),terms in zip(paths,TERMINALS,strict=True):
        dv,av = nn/(1+k),nr/(1+k)
        sd,su = (k*dv).root(),(k*av).root()
        direct = Column(scale(z,sd) for z in d)
        incoming = []
        joint = [direct]
        for ray,leg in zip(u,terms[3],strict=True):
            col = [scale(z,su) for z in ray]
            incoming.append(Column(col))
            joint.append(Column(mul(z,leg) for z in col))
        users.append(Path(joint,incoming,dv+av*M*RU))
    return Downlink(latitude,rows*cols,protected,tv,users)

