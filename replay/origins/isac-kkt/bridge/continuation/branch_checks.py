"""Diagnostics at a given set of bridge controls. No previously fitted curves."""
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import nnls

HERE = Path(__file__).resolve().parent
BRIDGE = HERE.parent
sys.path.insert(0,str(BRIDGE))
from bridge_model import CASES, Case, NAMES, DRAWS, need, scene, vector, controls
from solve_bridge import local, field, search, TOL, CAP, encode
from bridge_restart import CHALLENGES, checked, RADIUS_STEPS
from bridge_results import probes, EPS, table, stats, minus, average, control
from design import stable
from horizon import CUT, normal, orientation
from newton_phase import FLOOR
from second_order import encode as pack, N, retract

SPANS = ((0,12),(12,18),(18,20),(20,30),(30,32),(32,36))
WEAK = 1.e-10
BOX = 1.e-8
RADIUS = 1.e-4


def regions(x,cache):
    """Signed cosines. Never count the two placeholder slots on a direct link."""
    a,b = cache[3][2:]
    bs = a[2][:,0]
    if not x.enabled:
        return bs[:,:-2]
    return np.concatenate((bs,b[2][:,0]),axis=1)


def rays(x,offset):
    if offset==3:
        need(x.enabled,'disabled surface')
        return x.ris.u[0]
    return x.bs.u[0] if x.enabled else x.bs.u[0,:-2]


def expand(s):
    return tuple(v[None] for v in s)


def one(state,i):
    return tuple(v[i].copy() for v in state)


def put(state,i,trial):
    for a,v in zip(state,trial,strict=True):
        a[i] = v


def permitted(x,state):
    w,p,r = state
    if (np.max(abs(r)-x.limits)>1.e-12 or abs(np.sum(abs(w)**2)-x.watts)>1.e-9
            or np.max(abs(abs(p)-1.))>1.e-9):
        return False
    cache = x.channels(r[None])
    m = x.metrics(w[None],x.field(cache,p[None]))
    return bool(stable(x,cache)[0] and m['overlap'][0]>FLOOR and m['inv'][0]>0.)


def branch(x,state,saved=None):
    """Physical scores, free-angle tests and branch residuals for every row."""
    w,p,r = state
    q = x.diagnostics(w,p,r)
    cache = x.channels(r)
    need(stable(x,cache).all() and (q['overlap']>FLOOR).all() and (q['inv']>0.).all(),
         'illumination and stability guards')
    need(max(q[k].max() for k in ('box','modulus','power_error'))<1.e-9,'feasible command')
    cos = regions(x,cache)
    q['minimum'] = abs(cos).min(axis=1)
    if x.enabled:
        a,b = [c[2][:,0,-2:] for c in cache[3][2:]]
        q['visible'] = ((a>0)&(b>0)).sum(1)
    else:
        q['visible'] = np.zeros(len(r),int)
    q['ordinary'] = np.maximum.reduce([q[k] for k in ('precoder','phases','rotation')])
    q['horizon'] = h = q['rotation'].copy()
    q['slack'] = slack = np.zeros(len(r))
    if x.limits.any():
        for i in np.flatnonzero(q['minimum']<=CUT):
            y = x.subset(np.array([i]))
            z = local(y,0,w[i],p[i],r[i])
            info = orientation(y,z,r[i])[-1]
            h[i],slack[i] = info['horizon'],info['slack']
    q['side'] = np.maximum.reduce([q['precoder'],q['phases'],h,slack])
    if saved is not None:
        for k in ('horizon','slack'):
            need(np.max(abs(q[k]-saved[k])/(1.+abs(q[k])))<1.e-7,'initial '+k)
    q.update(probes(x,w,p,r,q['utility']))
    q['gain'] = np.maximum(q['small'],q['large'])
    q['passed'] = (q['side']<=TOL)&(q['gain']<=EPS)
    return q


def current(x,state):
    q = branch(x,expand(state))
    return {k:q[k][0].item() for k in ('rate','nmse','utility','overlap','ordinary','minimum',
                                     'side','small','large','passed','visible')}


def overlap_gradient(x,state):
    """Derivative of the sum of target-direction received powers at 1 W.

    The field packet uses the actual transpose or conjugate-transpose rule.
    The phase coordinates are angles, and W has real interleaved stream blocks.
    """
    w,p,r = state
    f,d,_,_,_ = field(x,0,p,r)
    cols = x.k+np.flatnonzero(x.desired)
    need(x.watts==1. and np.all(x.desired[cols-x.k]==1.),'one watt and binary targets')
    g = f[:,cols]
    z = g.conj().T@w
    dz = d[:,:,cols].conj().swapaxes(1,2)@w
    return np.r_[pack(2.*g@z),2.*(z.conj()*dz).real.sum((1,2))]


def envelope(x,state,floor):
    """An upper estimate on a linearized trust step with priced offsets.

    This auxiliary diagnostic is not used to relax the side or probe tests.
    """
    w,p,r = state
    z = local(x,0,*state)
    n = z['dimension']
    start = n+N*int(x.enabled)
    unit = np.ones_like(z['g'])
    unit[n:start] = 1./np.sqrt(N)
    raw = z['g']*unit
    columns = []
    def add(label,a,gap):
        v = unit*a
        length = np.linalg.norm(v)
        if length>1.e-30:
            columns.append((label,v/length,max(0.,float(gap))/length,length))
    add('power',np.r_[pack(w),np.zeros(len(unit)-n)],0.)
    for i,a in enumerate(np.flatnonzero(z['free'])):
        gap = x.limits[a]-abs(r[a])
        if gap<=BOX:
            row = np.zeros_like(unit)
            row[start+i] = np.sign(r[a])
            add('angle',row,gap)
    for j in (0,3):
        if not z['free'][j]:
            continue
        v,J,_,_ = normal(r[j:j+3])
        U = rays(x,j)
        u = U@v
        k = start+int(z['free'][:j].sum())
        for i in np.flatnonzero(abs(u)<=CUT):
            row = np.zeros_like(unit)
            row[k:k+3] = (U[i]@J)*(-1. if u[i]>0. else 1.)
            add('ray',row,abs(u[i]))
    if floor and z['overlap']<WEAK:
        add('floor',-overlap_gradient(x,state),z['overlap']-FLOOR)
    key,mat,gap,size = zip(*columns,strict=True)
    A = np.stack(mat).T
    gap = np.array(gap)
    estimates = []
    for weight in (None,0.,.01,1.,100.):
        if weight is None:
            pi = np.zeros(len(columns))
        else:
            try:
                pi,_ = nnls(np.vstack((A,weight*gap/RADIUS)),np.r_[raw,0.],
                            maxiter=max(120,25*len(columns)))
            except (RuntimeError,np.linalg.LinAlgError):
                continue
        if not (np.isfinite(pi).all() and (pi>=0).all()):
            continue
        left = raw-A@pi
        room = pi@gap
        estimates.append((RADIUS*np.linalg.norm(left)+room,pi,room,left))
    cost,pi,charge,left = min(estimates,key=lambda t:t[0])
    fprice = sum(a/d for a,d,k in zip(pi,size,key,strict=True) if k=='floor')
    return dict(linear=float(cost),slack=float(charge),floor_price=float(fprice)),unit*left
