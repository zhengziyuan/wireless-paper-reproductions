"""Auxiliary vector support for a fixed tuple of reference angles.

The floating-point iteration supplies only test vectors. Every final bound
follows from the signed integer coefficients and the rounded vector itself.
"""
from integer_screen import ceil_root
from echo_cells import np, need, MASK, WINDOW, AXES
from exact_geometry import D

R = 64


def products(raw, stops, b):
    k = len(stops)
    sites = WINDOW[stops]
    value = raw[np.arange(k), b]
    c = value[:, np.arange(k)[:,None], sites]
    a = (value*MASK[stops][None,:,:,None]).sum(axis=1)
    return a, c, sites


def sums(sites, pairs):
    total = np.zeros((len(pairs), 100), dtype=pairs.dtype)
    for i, t in enumerate(sites):
        total[:, t] += pairs[:, i]
    return total


def corrections(stops, c, price, q):
    """Cauchy diagonal rebates from coherent parallel edges."""
    m = len(stops)
    dx = np.array(AXES)[stops]
    windows = WINDOW[stops]
    ret = np.zeros((len(c),64), np.int64)
    i,j = np.triu_indices(m, 1)
    swap = stops[i] > stops[j]
    i[swap], j[swap] = j[swap], i[swap]
    steps = dx[j]-dx[i]
    for d in np.unique(steps,axis=0):
        ids = np.flatnonzero((steps==d).all(axis=1))
        if len(ids)<2:
            continue
        good, other = np.where((windows[i[ids[0]],:,None] ==
                                windows[j[ids[0]],None,:]))
        p = i[ids,None]
        u = j[ids,None]
        x = c[:,p,good]
        y = c[:,u,other]
        den = q[:,windows[p,good]]
        a,b=x[...,0],x[...,1]
        h,z=y[...,0],y[...,1]
        real = ((2*(a*h+b*z)+den)//(2*den)).sum(axis=1)
        imag = ((2*(b*h-a*z)+den)//(2*den)).sum(axis=1)
        charge = (price[:,p,good]*price[:,u,other]//den).sum(axis=1)
        rebate = np.maximum(0, charge-ceil_root(real*real+imag*imag)-len(ids))
        ret[:,good] += rebate
        ret[:,other] += rebate
    return ret


def witness(a,c,sites,w,n,q,delta,steps):
    """Projected fixed points for the Cauchy quadratic majorant."""
    h = (a[...,0]+1j*a[...,1])/D
    z = (c[...,0]+1j*c[...,1])/D
    inverse = D/q
    v = np.zeros((len(a),64),complex)
    diagonal = ((w[:, :, :]/D)*(n[:,sites]/q[:,sites])).sum(axis=1)-delta/D
    for _ in range(steps):
        image = (h+sums(sites, z*v[:,None]))*inverse
        u = (z.conj()*image[:,sites]).sum(axis=1)
        v = u/np.maximum(np.maximum(abs(u),diagonal),1.e-12)
    return np.rint(v.real*R).astype(np.int64), np.rint(v.imag*R).astype(np.int64)


def finish(stops,raw,b,steps=8,parallel=True):
    a,c,sites = products(raw,stops,b)
    ax,ay=a[...,0],a[...,1]
    x,y=c[...,0],c[...,1]
    w = ceil_root(x*x+y*y)
    n = sums(sites,w)
    q = np.maximum(1, n+ceil_root(ax*ax+ay*ay))
    need(q.max()<=16*D and R==64, "energy size")
    delta = corrections(stops,c,w,q) if parallel else np.zeros((len(a),64),np.int64)
    vx,vy = witness(a,c,sites,w,n,q,delta,steps)
    v2 = vx*vx+vy*vy
    need(np.max(v2)<=(R+1)**2, "trial size")
    zx = sums(sites, x*vx[:,None]-y*vy[:,None])
    zy = sums(sites, x*vy[:,None]+y*vx[:,None])
    energy = (ax*ax+ay*ay+n*n)*R**2 + n*sums(sites,w*v2[:,None]) - (zx*zx+zy*zy)
    cost = (q+(energy + q*R**2-1)//(q*R**2)).sum(axis=1)
    cost -= (delta*(R**2+v2)//(R**2)).sum(axis=1)
    ux = (ax*R+zx)[:,sites]
    uy = (ay*R+zy)[:,sites]
    den = q[:,sites]*R
    d = n[:,sites]*w
    def assemble(value,v):
        return ((2*value+den)//(2*den)).sum(axis=1) + (2*delta*v+R)//(2*R)
    real = assemble(x*ux+y*uy-d*vx[:,None],vx)
    imag = assemble(x*uy-y*ux-d*vy[:,None],vy)
    need(np.max(abs(real))<=512*D and np.max(abs(imag))<=512*D, "residual")
    gain = ceil_root(real*real+imag*imag).sum(axis=1) + 64*(len(stops)+1)
    return (cost+1)//2 + gain + 2*100*len(stops)
