"""Necessary linear residual fields for high-gain six-target sensing."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations
from exact_geometry import (Box, D, ONE, ZERO, inner, total, aperture, rat,
                            mag2, decimal_gain, scene, np, need, phasor)
from reverse import cube

ANGLES = scene(16,5)[0]
ETA = decimal_gain("archived",30)
REFERENCE = 130
# Rounded suggestions from the continuous physical-incidence support prices.
# Use mirror rows on the reversed directions. Any prices are admissible.
SUGGESTIONS = (
    ((-90,-286),(189,54),(-10,-3),(2,5),(3,0)),
    ((-143,451),(325,-492),(-97,146),(39,0),(1,-4)),
    ((196,-56),(310,470),(608,0),(-114,-173),(-56,16)),
)


def floor_for(root, tax):
    gap = root - tax
    need(gap.lo>0, "positive residual floor")
    return (gap.square()*gap/ETA).root().root()


@lru_cache(None)
def issue(scale, shape):
    return adjust(scale,shape,aperture(ANGLES,0))


def adjust(scale,shape,rows):
    result = []
    prices = []
    for i in range(6):
        design = SUGGESTIONS[i] if i<3 else SUGGESTIONS[5-i][::-1]
        weights = [(ONE*(x*scale)/10000, ONE*(y*scale)/10000) for x,y in design]
        tax = sum(cube(mag2(z).square()) for z in weights)
        norm = sum(mag2(z).root() for z in weights)
        mult = 300*ONE*shape[min(i,5-i)]/sum(shape)
        gain = mult/floor_for(cube(rat(REFERENCE)),tax)
        prices.append((gain,tax,1+norm))
        others = rows[:i]+rows[i+1:]
        combined = []
        for r,(a,b) in enumerate(rows[i]):
            p,q=total(inner(z,(v[r][0],-v[r][1])) for z,v in zip(weights,others,strict=True))
            combined.append(((a-p)*gain,(b-q)*gain))
        result.append(combined)
    return result, prices


def centers(data):
    return np.array([[[a.center(), b.center()] for a,b in row] for row in data], np.int64)


def priced_grid(data, order):
    z = [phasor(-ONE*i/order) for i in range(order)]
    return np.array([[[[v.center() for v in inner(x,u)] for x in row]
                     for u in z] for row in data], np.int64)


@lru_cache(None)
def debit(design,mode):
    if mode=="planar":
        return ZERO
    from transport import penalty
    return penalty(design,mode)


def required(design, level, mode="planar"):
    _, prices=issue(*design)
    root=cube(rat(level))
    demand=sum(gain*floor_for(root,tax) for gain,tax,_ in prices)
    return (demand/6-debit(design,mode)).lower()


def result(design, cap, mode="planar"):
    """Smallest tested millesimal with an exclusion; validity needs only hi."""
    lo,hi=70000,300000
    while lo+1<hi:
        x=(lo+hi)//2
        if required(design,Fraction(x,1000),mode)>cap:
            hi=x
        else:
            lo=x
    need(required(design,Fraction(hi,1000),mode)>cap,"upper endpoint")
    return hi


def orbits():
    count=0
    all_perm=np.array(list(permutations(range(6))),np.int64)
    for s in combinations(range(9),6):
        trans=tuple(sorted(3*(a%3)+a//3 for a in s))
        orbit={s, trans, tuple(8-a for a in s[::-1]), tuple(8-a for a in trans[::-1])}
        if s==min(orbit):
            count+=len(orbit)*len(all_perm)
            yield np.array(s,np.int64),all_perm,len(orbit)
    need(count==60480,"all injective assignments")
