"""Integer witnesses for one common phase pair and a closed ordered visit."""
from functools import lru_cache
from static_bound import S, T, PI, turn, number, need, decimal, pattern

Q = 1 << 96


def center(x):
    """Return one integer within a unit of the exact value, at scale Q."""
    v = ((x.lo+x.hi)*Q+S)//(2*S)
    need((v-1)*S <= x.lo*Q <= x.hi*Q <= (v+1)*S, 'phase enclosure')
    return v


def complex_center(z):
    return center(z[0]), center(z[1])


def unit_pair(z):
    """Map a rounded pair onto the exact rational unit circle.

    For (a,b), choose the chart with slope b/(1+|a|). Flip the
    horizontal coordinate back when a is negative.
    """
    a,b = z
    decimal(a)
    decimal(b)
    ar,ad = a.as_integer_ratio()
    br,bd = b.as_integer_ratio()
    p,q = br*ad, bd*(ad+abs(ar))
    x = (q*q-p*p)*(-1 if ar < 0 else 1)
    y = 2*p*q
    den = p*p+q*q
    need(x*x+y*y == den*den and den > 0, 'rational unit phase')
    for v,r,d in ((x,ar,ad),(y,br,bd)):
        need(abs(v*d-r*den)*10**10 <= den*d, 'phase reconstruction changed the command')
    return number(x,den), number(y,den)


@lru_cache(1600)
def angle(x):
    # A saved decimal angle specifies an exact real command in radians.
    return complex_center(turn(decimal(x)/(2*PI)))


def pairs(z):
    # A single MATLAB entry can be serialized as [real,imag].
    if len(z)==2 and not isinstance(z[0],(list,tuple)):
        z = (z,)
    return tuple(complex_center(unit_pair(x)) for x in z)


@lru_cache(None)
def manifold(m,k):
    return tuple(tuple(complex_center(z) for z in row) for row in pattern(m,k))


@lru_cache(None)
def overlap(m,n):
    mr,mc = m
    nr,nc = n
    if n == (0,0):
        return ((),)
    need(1 <= nr <= mr and 1 <= nc <= mc, 'rectangle')
    return tuple(tuple((r+i)*mc+c+j for i in range(nr) for j in range(nc))
                 for r in range(mr-nr+1) for c in range(mc-nc+1))


def table(m,n,k,fixed,mobile):
    """A common central integer table for every possible ordered route.

    If z is an entry, the exact linear SNR is in [(z-1)/T,(z+2)/T].
    The proof applies to all stops simultaneously and allows tied values.
    """
    count = m[0]*m[1]
    need(len(fixed) == count and len(mobile) == n[0]*n[1], 'shared command lengths')
    need(15*count**2*T < 100*Q, 'power uncertainty smaller than one tick')
    cells = overlap(m,n)
    factor, denominator = T//100, Q**6
    change = [(a-Q,b) for a,b in mobile]
    rows = []
    for H in manifold(m,k):
        # Each base contribution is a Gaussian integer at scale Q**2.
        base = [(a*c-b*d, a*d+b*c) for (a,b),(c,d) in zip(H,fixed,strict=True)]
        fr = sum(v[0] for v in base)*Q
        fi = sum(v[1] for v in base)*Q
        user = []
        for pos in cells:
            # Replace only covered elements by the product of the two phases.
            r,i = fr,fi
            for j,(a,b) in zip(pos,change,strict=True):
                x,y = base[j]
                r += x*a-y*b
                i += y*a+x*b
            user.append((r*r+i*i)*factor//denominator)
        rows.append(user)
    return rows


def lift(cost,H,W):
    """Min-plus distance transform for one rectangular grid."""
    for a in range(0,H*W,W):
        for j in range(a+1,a+W):
            if cost[j] > cost[j-1]+1:
                cost[j] = cost[j-1]+1
        for j in range(a+W-2,a-1,-1):
            if cost[j] > cost[j+1]+1:
                cost[j] = cost[j+1]+1
    for j in range(W,H*W):
        if cost[j] > cost[j-W]+1:
            cost[j] = cost[j-W]+1
    for j in range(H*W-W-1,-1,-1):
        if cost[j] > cost[j+W]+1:
            cost[j] = cost[j+W]+1


def reachable(scores,H,W,budget,target):
    """Does some schedule have all central scores >= target?"""
    size = H*W
    cost = [j//W+j%W for j in range(size)]
    for row in scores:
        cost = [v if u >= target else budget+1 for u,v in zip(row,cost,strict=True)]
        if min(cost) > budget:
            return False
        lift(cost,H,W)
    return cost[0] <= budget


def maximum(scores,H,W,budget,attained):
    """Best central score with these very same phases and a travel budget."""
    free = min(map(max,scores))
    if budget is None:
        return free
    if free == attained or not reachable(scores,H,W,budget,attained+1):
        return attained
    options = sorted({v for row in scores for v in row if attained < v <= free})
    need(options, 'larger attainable value')
    lo, hi = 0,len(options)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if reachable(scores,H,W,budget,options[mid]):
            lo = mid
        else:
            hi = mid
    return options[lo]


def path_length(path,H,W):
    need(all(type(x) is int and 0 <= x < H*W for x in path), 'valid stops')
    last = moves = 0
    for j in (*path,0):
        moves += abs(j//W-last//W)+abs(j%W-last%W)
        last = j
    return moves


def test_route(scores,m,n,path,moves,budget):
    """Enclose the stated route and the optimum over routes for this command."""
    H,W = m[0]-n[0]+1, m[1]-n[1]+1
    need(len(path) == len(scores) and all(len(row)==H*W for row in scores),
         'one stop per user')
    need(type(moves) is int and path_length(path,H,W) == moves, 'travel length')
    need(budget is None or moves <= budget, 'travel budget')
    values = [row[j] for row,j in zip(scores,path,strict=True)]
    actual = min(values)
    best = maximum(scores,H,W,budget,actual)
    cap = (m[0]*m[1])**2*(T//100)
    low, high = max(0,actual-1),min(cap,actual+2)
    end = min(cap,best+2)
    need(0 <= low <= high <= end, 'ordered route bounds')
    return low,high,end
