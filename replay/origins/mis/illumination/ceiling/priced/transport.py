"""Transfer a priced planar certificate to all four physical orientations."""
from functools import lru_cache
from math import isqrt
from exact_geometry import (Box, ONE, S, aperture, inner, total, mag2, need)
from sphere_transfer import paths
from prices import ANGLES, adjust, issue


def multiply(a,b):
    return inner(a,(b[0],-b[1]))


def minus(a,b):
    return (a[0]-b[0],a[1]-b[1])


def unit(z):
    n=mag2(z).root()
    need(n.lo>0,"directional reference")
    return (z[0]/n,z[1]/n)


def disk(z):
    # Use the midpoint only as a suggestion, then project using a checked
    # rational denominator. Nothing requires the optimal disk vector.
    a,b=((v.lo+v.hi)//2 for v in z)
    den=max(S,isqrt(a*a+b*b)+1)
    need(a*a+b*b<=den*den,"disk factor")
    return (Box(a,a)/Box(den,den),Box(b,b)/Box(den,den))


def cell_error(ideal,actual,rounds=5):
    """Choose one complex disk factor, common to all six residuals here."""
    base=[mag2(t) for t in ideal]
    cross=[inner(b,a) for a,b in zip(ideal,actual,strict=True)]
    weights=[ONE]*len(base)
    best=None
    for _ in range(rounds):
        den=sum(v*w for v,w in zip(base,weights))
        x,y=total((a*w,b*w)for (a,b),w in zip(cross,weights))
        z=disk((x/den,y/den))
        distances=[mag2(minus(b,multiply(a,z))).root() for a,b in zip(ideal,actual)]
        cost=sum(distances)
        if best is None or cost.hi<best[0].hi:
            best=(cost,z)
        # Only an update heuristic. Use a dyadic positive weight at small
        # residual and recheck every candidate against the original rows.
        weights=[(ONE*S)/max(q.hi,S//100000)for q in distances]
    return best


def relabel(transpose,reverse):
    def cell(i):
        j=10*(i%10)+i//10 if transpose else i
        return 99-j if reverse else j
    return [5-i if transpose else i for i in range(6)],[cell(i) for i in range(100)]


def realization(design,mode,transpose,reverse):
    """Map actual channels to canonical offsets before approximating them."""
    ideal=aperture(ANGLES,0)
    data=ideal if mode=="planar" else paths(ANGLES,mode)[0]
    j,indices=relabel(transpose,reverse)
    moved=[[(data[i][r][0],-data[i][r][1] if reverse else data[i][r][1])
            for r in indices] for i in j]
    ratio=[[inner(y,x)for x,y in zip(a,b)]for a,b in zip(ideal,moved)]
    rotation=[unit(total(inner(u,v)for u,v in zip(ratio[0],row))) for row in ratio]
    physical=adjust(*design,[[multiply(x,t)for x in row]for row,t in zip(moved,rotation)])[0]
    baseline=issue(*design)[0]
    costs,factors=zip(*(cell_error(a,b)for a,b in zip(zip(*baseline),zip(*physical),strict=True)))
    need(len(costs)==100 and len(physical)==len(baseline)==6,"physical array")
    return sum(costs)/6,rotation,factors,physical


@lru_cache(None)
def orientation_costs(design,mode):
    return tuple(realization(design,mode,t,r)[0] for t in (False,True)for r in (False,True))


def penalty(design,mode):
    return max(orientation_costs(design,mode),key=lambda c:c.hi)
