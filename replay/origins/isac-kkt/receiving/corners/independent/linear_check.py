"""Independent finite-radius linear model and primal/dual checks.

The small price search in heuristics() is a comparison control. The separate
active-face search only proposes witnesses. A lower bound is accepted after
a rational check of every linear inequality and the ball. An upper bound
requires just nonnegative prices and uses an outward square-root bound.
"""
from decimal import Decimal,localcontext
from fractions import Fraction
from itertools import combinations,product
from math import isqrt,nextafter,inf
import numpy as np
from scipy.optimize import nnls

from angle_inputs import require

RADIUS = 1.e-4
RAD = Fraction(1,10000)
WALL = 1.e-12
LEVEL = 1.e-8
NAMES = ('at_box','near_box','linear_bound')


def vector(x):
    return np.asarray(x,float).reshape(-1)


def model(state,level):
    """Stored full-power convention with the original BS bridge tests retained."""
    g0 = vector(state['gradient'])
    h0 = vector(state['targetGradient']) if state['overlap']<1.e-10 else None
    v = vector(state['v'])
    r = vector(state['angles'])
    limit = vector(state['limits'])
    free = np.flatnonzero(limit>0)
    k = len(g0)-6
    require((h0 is None or len(g0)==len(h0)) and k-len(v) in (0,36),'scaled gradient')
    g = np.r_[g0[:k],g0[k+free]]
    normals = []
    def add(kind,panel,index,normal,slack):
        if np.linalg.norm(normal)>1.e-30:
            normals.append((kind,int(panel),int(index),normal,float(slack)))
    add('power',0,0,np.r_[v,np.zeros(len(g)-len(v))],0.)
    for j,i in enumerate(free):
        distance = limit[i]-abs(r[i])
        if distance<=(0. if level==0 else WALL):
            d = np.zeros_like(g)
            d[k+j] = np.sign(r[i])
            add('box',1+i//3,1+i%3,d,max(distance,0.))
    for e in np.asarray(state['edges']).reshape(-1,7):
        panel = int(e[0])
        axis = 3*(panel-1)
        if not limit[axis]:
            continue
        begin = k+int(np.sum(free<axis))
        d = np.zeros_like(g)
        d[begin:begin+3] = (1.-2.*e[3])*e[4:]
        add('ray',panel,e[1],d,abs(e[2]))
    if level==2 and state['overlap']<1.e-10:
        add('floor',0,0,-np.r_[h0[:k],h0[k+free]],max(0.,state['overlap']-1.e-14))
    labels = [z[:3] for z in normals]
    D = np.column_stack([z[3] for z in normals])
    b = np.array([z[4] for z in normals])
    lengths = np.linalg.norm(D,axis=0)
    return dict(g=g,D=D,b=b,labels=labels,M=D/lengths,h=b/lengths,lengths=lengths)


def heuristics(a):
    """Recreate the four scalar penalties and the zero-price fallback."""
    g,M,h = a['g'],a['M'],a['h']
    proposals = []
    for w in (0.,.01,1.,100.,None):
        if w is None:
            x = np.zeros(len(h))
        else:
            try:
                x,_ = nnls(np.vstack((M,w*h/RADIUS)),np.r_[g,0.],maxiter=max(120,20*len(h)))
            except (RuntimeError,np.linalg.LinAlgError):
                continue
        price = x/a['lengths']
        length = np.linalg.norm(g-M@x)
        charge = x@h
        proposals.append(dict(bound=RADIUS*length+charge,charge=charge,residual=length,
                              prices=price,weight='zero' if w is None else w))
    return min(proposals,key=lambda z:z['bound'])


def groups(a):
    # Within each panel the normals span at most three angular coordinates.
    n = len(a['labels'])
    parts = []
    for panel in range(3):
        where = [i for i in range(n) if a['labels'][i][1]==panel]
        subsets = [()]
        for k in range(1,min(len(where),3)+1):
            for idx in combinations(where,k):
                if sum(a['labels'][i][0]=='ray' for i in idx)<=2:
                    subsets.append(idx)
        parts.append(subsets)
    for v in product(*parts):
        yield list(sum(v,()))


def proposals(a,baseline):
    """Intersect the radius ball with each independent affine face.

    For an active matrix B and slack h, u0 is the minimum-norm solution
    to B.T @ u0=h. The remaining budget follows the projected gradient.
    Candidate prices come from g=B@p+eta*u. Singular faces can be skipped
    because upper and lower witnesses are checked separately afterwards.
    """
    g,M,h = a['g'],a['M'],a['h']
    dual = [(baseline['bound'],baseline['prices'])]
    primal = [(0.,np.zeros_like(g))]
    for idx in groups(a):
        price = np.zeros(len(h))
        if idx:
            B = M[:,idx]
            U,d,V = np.linalg.svd(B,full_matrices=False)
            if d[-1]<2.e-13:
                continue
            u0 = U@((V@h[idx])/d)
            direction = g-U@(U.T@g)
            direction -= U@(U.T@direction)
        else:
            u0 = np.zeros_like(g)
            direction = g.copy()
        radius2 = RADIUS**2-u0@u0
        if radius2<0:
            continue
        norm = np.linalg.norm(direction)
        t = np.sqrt(radius2)
        eta = norm/t if t>1.e-24 else 0.
        u = u0+direction*(t/norm) if norm>1.e-20 else u0
        if idx:
            price[idx] = np.maximum(0.,V.T@((U.T@(g-eta*u0))/d))
        bound = RADIUS*np.linalg.norm(g-M@price)+h@price
        dual.append((bound,price/a['lengths']))
        if np.max(M.T@u-h)<1.e-11:
            primal.append((g@u,u))
    return min(dual,key=lambda t:t[0])[1],sorted(primal,key=lambda t:-t[0])


def rational(x):
    return Fraction.from_float(float(x))


def exact_arrays(a):
    g = [rational(x) for x in a['g']]
    D = [tuple((i,rational(z[i])) for i in np.flatnonzero(z)) for z in a['D'].T]
    b = [rational(x) for x in a['b']]
    return g,D,b


def upper(arrays,price,power=None):
    """Directed upper bound for the linear problem with binary64 inputs."""
    g,D,b = arrays
    rem = g.copy()
    charge = Fraction(0)
    require(len(price)==len(b) and min(price)>=0.,'dual sign')
    for j,p in enumerate(price):
        if p:
            v = rational(p)
            charge += v*(power if j==0 and power is not None else b[j])
            for i,x in D[j]:
                rem[i] -= v*x
    norm2 = sum(t*t for t in rem)
    # floor(2**100 * sqrt(norm2)) + 1, divided by 2**100.
    root = Fraction(isqrt((norm2.numerator<<200)//norm2.denominator)+1,1<<100)
    return nextafter(float(charge+RAD*root),inf)


def lower(arrays,direction):
    g,D,b = arrays
    u = [rational(z) for z in direction]
    if sum(t*t for t in u)>RAD**2:
        return None
    for col,bound in zip(D,b,strict=True):
        if sum(u[i]*x for i,x in col)>bound:
            return None
    value = sum(x*y for x,y in zip(g,u,strict=True))
    return 0. if not value else nextafter(float(value),-inf)


def inside(a,arrays,candidates):
    """Move a numerical candidate slightly inward. Fall back to the zero step."""
    best = (0.,np.zeros_like(a['g']))
    M,h = a['M'],a['h']
    for goal,candidate in candidates[:20]:
        if goal<best[0]-1.e-17:
            break
        for tiny in (1.e-19,1.e-17,1.e-15):
            u = candidate*(1.-max(1.e-12,1.e6*tiny))
            for _ in range(18):
                hit = False
                for j,column in enumerate(M.T):
                    gap = column@u-h[j]
                    if gap>=-.25*tiny:
                        u -= (gap+tiny)*column
                        hit = True
                if not hit:
                    break
            score = lower(arrays,u)
            if score is not None:
                if score>best[0]:
                    best = score,u
                break
    return best


def power_gap(packet):
    """Slack of the linearized squared-power constraint before normalization."""
    with localcontext() as ctx:
        ctx.prec = 68
        target = Decimal(10)**((Decimal(int(packet['cfg'][4]))-30)/10)
        energy = sum(Decimal.from_float(float(x))**2 for y in (packet['w'].real,packet['w'].imag)
                     for x in y.ravel())
        q = (energy/target).sqrt()
        diff = (1-q*q)/(2*q)
        return float(q-1),nextafter(float(diff),inf)


def solution(q,level,packet):
    a = model(q,level)
    base = heuristics(a)
    arrays = exact_arrays(a)
    p,candidates = proposals(a,base)
    limit = upper(arrays,p)
    old = upper(arrays,base['prices'])
    if old<limit:
        p,limit = base['prices'],old
    lb,u = inside(a,arrays,candidates)
    require(0.<=lb<=limit<=old,'certified values')
    names = a['labels']
    info = dict(model=NAMES[level],size=len(a['g']),columns=len(names),penalty=base['weight'],
                heuristic=old,linear_norm=base['residual'],charge=base['charge'],
                lower=lb,upper=limit,width=limit-lb,
                price_reduction=old-limit,possible_reduction=old-lb,
                status='below' if limit<LEVEL else ('above' if lb>=LEVEL else 'open'))
    details = []
    for name in ('power','box','ray','floor'):
        mask = [x[0]==name for x in names]
        info[name+'_normals'] = sum(mask)
        info[name+'_price'] = np.sum(base['prices'][mask])
    for j,(name,panel,index) in enumerate(names):
        details.append(dict(kind=name,panel=panel,index=index,slack=a['b'][j],length=a['lengths'][j],
                            heuristic_price=base['prices'][j],new_price=p[j],charge=a['b'][j]*p[j]))
    if 'center' in q:
        delta,slack = power_gap(packet)
        normed = model(q['center'],level)
        fit = heuristics(normed)
        safe = upper(exact_arrays(normed),fit['prices'])
        if delta<=0.:
            actual = upper(arrays,base['prices'],rational(max(0.,slack)))
        else:
            actual = safe
        info.update(relative_norm_error=delta,power_slack=max(0.,slack),
                    normalized_bound=safe,power_aware_bound=actual,
                    normalized_overlap=q['center']['overlap'],
                    normalized_value_delta=q['center']['utility']-q['utility'],
                    power_mode='radial slack' if delta<=0. else 'normalized')
    return info,details,u
