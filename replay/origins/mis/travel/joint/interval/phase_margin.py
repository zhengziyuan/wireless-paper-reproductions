"""Robustness of a strict gain to phase error and to fixed finite alphabets.

No angular training, selection by gain, or change of schedule takes place.
"""
from functools import lru_cache
from static_bound import S, PI, T, EPS, ROOT2, display, need, number, turn
from strict_motion import manifold, Q, overlap, complex_center

BITS = (2,3,4)


def sufficient(m,n,lower,upper):
    """Strictly safe per-element angular perturbation in nanoradians."""
    if lower <= upper+EPS:
        return '', ''
    first,second = m[0]*m[1], n[0]*n[1]
    rho = (number(100*lower,T).root()-number(100*(upper+EPS),T).root())/(first+second)
    need(rho.lo > 0, 'positive robust margin')
    ticks = (rho.lo*10**9-1)//S
    bits = next(b for b in range(1,64) if PI.hi < (1<<b)*rho.lo)
    return ticks,bits


@lru_cache(None)
def angular_factor(m):
    """Bound the change of field magnitude under an azimuth error."""
    a,b = m
    radii = sum(number((2*r-a+1)**2+(2*c-b+1)**2).root()
                for r in range(a) for c in range(b))
    return PI*radii/(2*ROOT2)


def azimuth(m,stationary,k,lower,upper):
    # Both the witness and all possible stationary phases see the changed
    # directions. The angle cap also preserves the specified user order.
    if lower <= upper+EPS:
        return ''
    headroom = number(100*lower,T).root()-number(100*(upper+EPS),T).root()
    gain = headroom/(angular_factor(m)+angular_factor(stationary))
    ordering = PI/(3*(k-1))
    need(gain.lo>0, 'positive angular radius')
    return (min(gain.lo,ordering.lo)*10**9-1)//S


@lru_cache(None)
def roots(b):
    need(b in BITS, 'word precision')
    return tuple(complex_center(turn(number(j,1<<b))) for j in range(1<<b))


def words(phases):
    result = []
    for b in BITS:
        alphabet = roots(b)
        # Use only the centre coordinates to choose the symbol. On an
        # exact tie keep the smallest index. The chosen root, not the
        # centre, is the applied unit-modulus command.
        result.append(tuple(max(alphabet,key=lambda v:x*v[0]+y*v[1]) for x,y in phases))
    return result


def route_floor(m,n,k,x,y,path):
    """Direct integer products on a selected list of stops, rounded down."""
    windows = overlap(m,n)
    first = [(u*Q,v*Q) for u,v in x]
    known = {}
    bottom = None
    for row,where in zip(manifold(m,k),path,strict=True):
        if where not in known:
            field = first.copy()
            for j,(c,d) in zip(windows[where],y,strict=True):
                u,v = x[j]
                field[j] = (u*c-v*d,u*d+v*c)
            known[where] = field
        r = i = 0
        for (a,b),(u,v) in zip(row,known[where],strict=True):
            r += a*u-b*v
            i += b*u+a*v
        p = r*r+i*i
        if bottom is None or p < bottom:
            bottom = p
    need(len(first)==m[0]*m[1] and 15*len(first)**2*T < 100*Q, 'power enclosure')
    return max(0,(bottom*(T//100))//(Q**6)-1)


def evidence(m,n,k,bank,path,lower,upper,stationary):
    nrad,b = sufficient(m,n,lower,upper)
    values = [route_floor(m,n,k,x,y,path) for x,y in zip(*bank,strict=True)]
    return dict(safe_nrad=nrad,azimuth_nrad=azimuth(m,stationary,k,lower,upper),sufficient_bits=b,
                **{f'word_{i}_lo':display(v) for i,v in zip(BITS,values,strict=True)})


def stats(rows,summary):
    def ticks(s):
        return int(s.replace('.',''))
    values = []
    for r in summary:
        group = [x for x in rows if x['figure']==r['figure'] and x['mode']==r['mode']]
        sure = [x['sufficient_bits'] for x in group if x['verdict']=='separated']
        need(len(sure)==r['separated'] and all(type(b) is int for b in sure), 'positive margins')
        q = dict(figure=r['figure'],mode=r['mode'],entries=len(group),continuous=len(sure))
        for b in BITS:
            hits = [x for x in group if ticks(x[f'word_{b}_lo']) > ticks(x['static_hi'])+EPS]
            q[f'word_{b}'] = len(hits)
            q[f'retained_{b}'] = sum(x['verdict']=='separated' for x in hits)
        for b in (4,6,8):
            q[f'uniform_{b}'] = sum(v<=b for v in sure)
        q['sufficient_bits_all'] = max(sure,default='')
        radii = [x['azimuth_nrad'] for x in group if x['verdict']=='separated']
        for c in (1,10,100):
            q[f'azimuth_{c}_centideg'] = sum(a*18000*S >= c*PI.hi*10**9 for a in radii)
        values.append(q)
    return values
