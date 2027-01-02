"""A linearized feasible-step test and a level-set correction for weak returns."""
import math
import numpy as np
from scipy.optimize import brentq, nnls
from gather import FLOOR, need
from second_order import N, field, encode, embed, contract

RADIUS = 1.e-4
ACTIVE = 1.e-10
GOAL = FLOOR*(1.+2.e-6)


def differential(x,state,z):
    """Gradient and sphere Hessian of the *physical* desired-direction power."""
    w,t,r = state
    f,d,second,_,active = field(x,0,t,r)
    keep = np.flatnonzero(x.desired)+x.k
    need(np.all(x.desired[keep-x.k]==1.),'binary target pattern')
    n = z['dimension']
    root = math.sqrt(x.watts)
    F,D = f[:,keep], d[:,:,keep]
    y = F.conj().T@w
    dy = D.conj().swapaxes(1,2)@w
    gf = np.zeros_like(f)
    gf[:,keep] = 2.*w@y.conj().T
    g = np.r_[encode(2.*F@y)*root, contract(gf,d)]
    h = np.zeros_like(z['H'])
    idx = np.arange(w.shape[1])
    block = h[:n,:n].reshape(len(idx), 2*x.m, len(idx), 2*x.m)
    block[idx,:,idx,:] = (2*x.watts)*embed(F@F.conj().T)
    if len(d):
        rows = 2.*root*encode(D@y+F@dy)
        h[n:,:n],h[:n,n:] = rows, rows.T
        each = dy.reshape(len(d),-1)
        h[n:,n:] = second(gf)+2.*(each@each.conj().T).real
    a = encode(w)/root
    h[np.arange(n),np.arange(n)] -= a@g[:n]
    h[:n] -= np.outer(a,a@h[:n])
    h[:,:n] -= np.outer(h[:,:n]@a,a)
    return g,.5*(h+h.T)


def terms(x,state,z):
    """Fit an outward normal. Keep the original stop test separate."""
    w,t,r = state
    n = z['dimension']
    first = n+N*int(x.enabled)
    scale = np.ones(len(z['g']))
    scale[n:first] = 1./math.sqrt(N)
    v = encode(w)/np.linalg.norm(w)
    h,H = differential(x,state,z)
    size = np.linalg.norm(scale*h)
    need(size>0.,'nonzero overlap gradient')
    norm = -scale*h/size
    columns = [norm, np.r_[v,np.zeros(len(norm)-n)]]
    a = r[z['free']]
    faces = np.flatnonzero(abs(a)>=x.limits[z['free']])
    for i in faces:
        c = np.zeros_like(norm)
        c[first+i] = np.sign(a[i])
        columns.append(c)
    M = np.column_stack(columns)
    y = scale*z['g']
    lam,_ = nnls(M,y,maxiter=150)
    fit = float(np.linalg.norm(y-M@lam))
    price = float(lam[0]/size)
    slack = price*(z['overlap']-FLOOR)
    raw = z['g'].copy()
    raw[:n] -= max(0.,raw[:n]@v)*v
    for i in faces:
        if raw[first+i]*a[i]>0:
            raw[first+i] = 0.
    direct = float(np.linalg.norm(raw*scale))
    values = dict(multiplier=price,slack=slack,fitted=fit,ordinary=direct,
                  linear_bound=min(RADIUS*direct,slack+RADIUS*fit))
    return h,H,values


def correction(x,state,h,z,d,work):
    """Restore a small, strictly positive A on a line along the angle normal."""
    w,t,r = state
    start = z['dimension'] + N*int(x.enabled)
    free = z['free']
    g = np.zeros(6)
    g[free] = h[start:]
    length = float(np.linalg.norm(g))
    if length<1.e-15:
        return None
    g /= length
    maximum = min(.095, max(5.e-6, 2.*np.linalg.norm(d[start:])))
    def pose(a):
        return np.clip(r+a*g,-x.limits,x.limits)
    def error(a):
        F = x.field(x.channels(pose(a)[None]),t[None])[0,:,x.k:]
        F = F[:,x.desired>0.]
        work['level_checks'] += 1
        return float(np.linalg.norm(F.conj().T@w)-math.sqrt(GOAL))
    v = error(0.)
    if abs(v)<1.e-16:
        return state
    s = min(maximum,max(4.e-7, abs(v)*4.*math.sqrt(z['overlap'])/length))
    for _ in range(8):
        q = -math.copysign(s,v)
        if error(q)*v<=0.:
            try:
                step = brentq(error,min(0.,q),max(0.,q),xtol=7.e-16,rtol=2.e-14,maxiter=55)
            except (ValueError,RuntimeError):
                return None
            return w,t,pose(step)
        if s>=maximum:
            break
        s = min(maximum,s*4.)
    return None
