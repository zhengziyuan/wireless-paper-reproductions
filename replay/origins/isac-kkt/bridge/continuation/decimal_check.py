"""Tie breaker at 36 decimal digits with the same binary64 ray parameters."""
from decimal import Decimal as D, localcontext
from branch_checks import need, FLOOR
from bridge_model import Outward
from channels import NOISE
from model import K0, TINY

TAU = D('6.28318530717958647692528676655900576839433879875021164')
ZERO = D(0)
ONE = D(1)


def real(x):
    return D.from_float(float(x))


def val(a):
    return real(a.real),real(a.imag)


def mul(a,b):
    u,v = a
    x,y = b
    return u*x-v*y,u*y+v*x


def conj(a):
    return a[0],-a[1]


def sq(a):
    return a[0]**2+a[1]**2


def scale(a,s):
    return a[0]*s,a[1]*s


def inner(u,v,hermitian=True):
    q = [mul(conj(a) if hermitian else a,b) for a,b in zip(u,v,strict=True)]
    return sum(x for x,_ in q),sum(y for _,y in q)


def cis(phase):
    x = phase.remainder_near(TAU)
    factor = -x*x
    c = a = ONE
    s = b = x
    for j in range(2,100,2):
        a *= factor/((j-1)*j)
        b *= factor/(j*(j+1))
        c += a
        s += b
        if abs(a)+abs(b)<D('1e-42'):
            return c,s
    raise ArithmeticError('trigonometric evaluation')


def response(panel,angles):
    (cx,sx),(cy,sy),(cz,sz) = [cis(real(a)) for a in angles]
    k = real(K0)
    xy = [(real(a),real(b)) for a,b,_ in panel.pos]
    fields = []
    for u,offset in zip(panel.u[0],panel.offset[0],strict=True):
        x,y,z = map(real,u)
        y,z = y*cx+z*sx,z*cx-y*sx
        x,z = x*cy-z*sy,z*cy+x*sy
        x,y = x*cz+y*sz,y*cz-x*sz
        if z<=ZERO:
            fields.append([(ZERO,ZERO)]*len(xy))
            continue
        amplitude = real(panel.peak)*(z if panel.b else ONE)
        center = scale(cis(k*real(offset)),amplitude)
        X = {a:mul(center,cis(k*a*x))for a,b in xy}
        Y = {b:cis(k*b*y)for a,b in xy}
        fields.append([mul(X[a],Y[b])for a,b in xy])
    taps = list(map(val,panel.taps[0,0]))
    cols = []
    for j in range(0,len(taps),2):
        cols.append([inner(taps[j:j+2],u,False)
                     for u in zip(*fields[j:j+2],strict=True)])
    return cols+fields[len(taps):-2],fields[-2:]


def utility(x,state):
    """Return the profiled utility and overlap after exact normalization.

    Decimal arithmetic improves ordering resolution. No interval guarantee is
    claimed. Center compensation for C is fixed in the input path gains.
    """
    w,p,r = state
    with localcontext() as ctx:
        ctx.prec = 36
        H,B = response(x.bs,r[:3])
        if x.enabled:
            G,Dm = response(x.ris,r[3:])
            h = not isinstance(x.ris,Outward)
            aligned = [scale(v,ONE/sq(v).sqrt()) for v in map(val,p)]
            for j,v in enumerate(G):
                y = list(map(mul,aligned,v))
                gains = [mul(val(c),inner(d,y,h)) for c,d in zip(x.cross[0,0],Dm,strict=True)]
                for i,t in enumerate(H[j]):
                    z = inner(gains,(B[0][i],B[1][i]),False)
                    H[j][i] = t[0]+z[0],t[1]+z[1]
        beams = [list(map(val,c)) for c in w.T]
        ratio = real(x.watts)/sum(sq(v) for col in beams for v in col)
        rate = A = L = ZERO
        for j,f in enumerate(H):
            powers = [sq(inner(f,u))*ratio for u in beams]
            if j<x.k:
                desired = powers.pop(j)
                rate += (ONE+desired/(real(NOISE)+sum(powers))).ln()
            else:
                g = sum(powers)
                A += real(x.desired[j-x.k])*g
                L += g*g
        need(A>ZERO and L>real(TINY),'positive overlap in decimal check')
        return (rate/D(2).ln()-real(x.rho)*(ONE-A*A/L/real(x.energy))),A
