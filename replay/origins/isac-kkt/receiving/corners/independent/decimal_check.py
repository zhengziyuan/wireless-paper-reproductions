"""High-precision targeted overlap check near the numerical guard.

The formula is evaluated from the stored binary64 variates, phases, beams
and Euler angles, with mathematical pi and decimal physical constants.
No array optimizer or cached channel evaluator is used here.
"""
from decimal import Decimal as D,localcontext
import numpy as np

from angle_inputs import PI,bearings,require,sc


def val(x):
    return D.from_float(float(x))


def pair(z):
    return val(z.real),val(z.imag)


def mul(a,b):
    return a[0]*b[0]-a[1]*b[1],a[1]*b[0]+a[0]*b[1]


def add(a,b):
    return a[0]+b[0],a[1]+b[1]


def dot(a,b):
    minus = plus = D(0)
    for (x,y),(v,w) in zip(a,b,strict=True):
        plus += x*v+y*w
        minus += x*w-y*v
    return plus,minus


def panel(packet,angles,j,cols):
    cfg = packet['cfg']
    k = int(cfg[2])
    m,n = (6,6) if j else tuple(int(x) for x in cfg[:2])
    sx,cx = sc(val(angles[3*j]))
    sy,cy = sc(val(angles[3*j+1]))
    sz,cz = sc(val(angles[3*j+2]))
    peak = D(2*(1+int(cfg[3]))).sqrt()
    result = []
    for col in cols:
        a,b = bearings(packet['sample'],k,j,col)
        sa,ca = sc(a*PI)
        sb,cb = sc(b*PI)
        x0,y0,z0 = ca*cb,sa*cb,sb
        y,z = cx*y0+sx*z0,cx*z0-sx*y0
        x,t = cy*x0-sy*z,sy*x0+cy*z
        u,v = cz*x+sz*y,cz*y-sz*x
        v0 = peak*(t if cfg[3] else 1) if t>0 else D(0)
        out = []
        for h in range(n):
            for i in range(m):
                r = (2*i-m+1)*u+(2*h-n+1)*v
                cycles = r/2+200*j*x0
                sin,cos = sc(cycles.remainder_near(D(2))*PI)
                out.append((v0*cos,v0*sin))
        result.append(out)
    return result


def overlap(packet,angles,bits):
    with localcontext() as c:
        c.prec = bits
        k = int(packet['cfg'][2])
        # The desired binary directions have (azimuth,elevation) = (36,27),(144,9).
        cols = [2*k+t for t in (40,57,66,67)]
        bs = panel(packet,angles,0,cols)
        on = packet['cfg'][7]>=0
        if on:
            rr = panel(packet,angles,1,cols)
            phase = [pair(z) for z in packet['phase']]
            link = packet['sample'][-4:]
            gains = [(val(link[j])/20,val(link[j+2])/20) for j in range(2)]
        total = D(0)
        for j in range(2):
            f = bs[j]
            if on:
                incident = [mul(x,y) for x,y in zip(phase,rr[j],strict=True)]
                for t in range(2):
                    a = mul(gains[t],dot(rr[t+2],incident))
                    f = [add(x,mul(a,y)) for x,y in zip(f,bs[t+2],strict=True)]
            for stream in packet['w'].T:
                y,z = dot(f,[pair(p) for p in stream])
                total += y*y+z*z
        return total


def check(packet,angles,raw):
    x = overlap(packet,angles,44)
    y = overlap(packet,angles,64)
    require(abs(x-y)<D('1.e-36') and y>0,'two independent precisions for small overlap')
    ratio = float(y/D('1.e-14'))
    relative = float(abs(val(raw)/y-1))
    require(relative<1.e-5,'forward overlap near the floor')
    return ratio,relative


def audit(q,packet):
    value = q['overlap']
    count = changes = 0
    highest = 0.
    center = None
    if value<1.e-10:
        center,highest = check(packet,packet['angles'],value)
        require(center>1.,'weak center guard')
    for v in np.asarray(q['probes']).reshape(-1,11):
        if not v[3] or abs(v[9]/1.e-14-1)>1.e-5:
            continue
        k = abs(int(v[1]))-1
        raw = packet['angles'].copy()
        step = (2.e-7,np.pi/18000.)[int(v[0])-1]
        bound = q['limits'][k]
        raw[k] = np.clip(raw[k]+np.sign(v[1])*step,-bound,bound)
        require(abs(raw[k]-packet['angles'][k]-v[2])<1.e-18,'same probe')
        ratio,error = check(packet,raw,v[9])
        highest = max(highest,error)
        count += 1
        changes += int((ratio>1.)!=(v[9]>1.e-14))
    return center,highest,count,changes
