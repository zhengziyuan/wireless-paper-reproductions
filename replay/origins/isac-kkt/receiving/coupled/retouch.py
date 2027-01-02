"""Small joint correction after an improving normal change, under a single radius."""
import sys

import numpy as np

from records import REC, draws, require, power, LIMIT
from actual import cost, GAIN, PROBE, PAD
from linear_check import RADIUS

# The sibling study also has files named records.py and comparison.py.
# Keep its import paths scoped to the derivative module imports.
paths = sys.path.copy()
try:
    sys.path.insert(0,str(REC.parent))
    from second_order import local, retract
    from channels import decode
    from model import Scene
    from horizon import generators
finally:
    sys.path[:] = paths


def scene(p):
    a,b,k,t,db,rho,h,l,_ = p['cfg']
    m = int(a*b)
    data = decode(m,int(k),draws(m,int(k))[p['seed']-1])
    return Scene(data,(int(a),int(b)),int(t),power(p['cfg']),rho,(h,l if l>=0 else None))


def length(start,end):
    beam = np.linalg.norm(start['w']-end['w'])/np.sqrt(power(start['cfg']))
    turn = np.linalg.norm(start['angles']-end['angles'])
    phase = np.linalg.norm(np.angle(start['phase']*end['phase'].conj()))*6.
    return float(np.linalg.norm([beam,turn,phase]))


def system(c,x,p,q):
    """Project the analytic power-sphere Hessian to the current visibility face."""
    r = p['angles']
    o = local(x,0,p['w'],p['phase'],r)
    # No decision uses the generic solver's nearest-column diagnostic.
    # User, pattern and enabled link fields alone enter its derivatives.
    # Place angular normals explicitly using the shorter physical ray list.
    free = np.flatnonzero(o['free'])
    n = o['dimension']
    k = n+int(x.enabled)*36
    scale = np.ones(len(o['g']))
    scale[n:k] = 1./6.
    grad = np.r_[q['gradient'][:-6],q['gradient'][-6+free]]
    require(abs(o['value']-q['utility'])<1.e-8 and
            np.max(abs(o['g']*scale-grad))<1.e-6,'recomputed gradient on the proposed side')
    g = o['tangent']*scale
    H = o['H']*scale*scale[:,None]
    curves = []
    for j,rays in enumerate(c.rays):
        if not c.limits[3*j]:
            continue
        a = slice(3*j,3*j+3)
        first = k+int(np.sum(free<3*j))
        z = slice(first,first+3)
        P,B,restore,_ = generators(rays,r[a],c.limits[a],g[z])
        H[z,z] -= B
        H[z,:] = P@H[z,:]
        H[:,z] = H[:,z]@P
        g[z] = P@g[z]
        curves.append((z,P,restore))
    values,U = np.linalg.eigh(-.5*(H+H.T))
    coeff = U.T@g
    D = np.maximum(values,1.e-3)
    R = .95*np.sqrt(max(0.,RADIUS**2-length(c.p,p)**2))
    if R<1.e-14 or np.linalg.norm(g)<=1.e-11:
        return None
    low = high = 0.
    if np.linalg.norm(coeff/D)>R:
        high = np.linalg.norm(g)/R
        for _ in range(55):
            mid = .5*(low+high)
            if np.linalg.norm(coeff/(D+mid))<=R:
                high = mid
            else:
                low = mid
    d = U@(coeff/(D+high))
    require(np.linalg.norm(d)<=R*(1.+1.e-9),'bounded tangent direction')

    def trial(factor):
        delta = d*scale*factor
        for z,P,curve in curves:
            delta[z] = curve(P@delta[z])
        w,t,a = retract(x,p['w'],p['phase'],r,delta,o['free'])
        return dict(p,w=w,phase=t,angles=a)
    return trial


def report(c,p,q):
    """Evaluate the actual acceptance rule at the destination and original draw."""
    micro,tick,count = c.probes(p,q)
    radius = length(c.p,p)
    gain = q['utility']-c.base['utility']
    physical = c.admissible(p,q) and radius<=RADIUS
    ok = physical and q['side']<=LIMIT and max(micro,tick)<=PROBE and gain>GAIN
    return dict(clear=int(ok),physical=int(physical),gain=gain,rate=q['rate'],nmse=q['nmse'],
                utility=q['utility'],ordinary=q['ordinary'],side=q['side'],slack=q['slack'],
                beam=q['w_residual'],phase=q['phase_residual'],branch=q['branch'],
                micro=micro,tick=tick,valid=count,length=radius,
                margin=c.margin(q),overlap=q['overlap'],square=q['square'],
                power_error=cost(p)[0],modulus=cost(p)[1])


def correct(c,x,t):
    p = dict(c.p,angles=t[-1].copy())
    q = c.state(p)
    require(c.admissible(p,q) and length(c.p,p)<=RADIUS,'valid angle trial')
    reason = 'budget'
    accepted = attempts = 0
    for it in range(5):
        if q['side']<=LIMIT or it==4:
            reason = 'side' if q['side']<=LIMIT else 'budget'
            break
        advance = system(c,x,p,q)
        if advance is None:
            reason = 'short'
            break
        for j in range(9):
            u = advance(2.**(-j))
            attempts += 1
            if length(c.p,u)>RADIUS:
                continue
            b = c.state(u)
            if not c.admissible(u,b) or b['utility']<q['utility']-2.e-12:
                continue
            if b['side']>=q['side'] and b['utility']<=q['utility']+2.e-12:
                continue
            p,q = u,b
            accepted += 1
            break
        else:
            reason = 'blocked'
            break
    row = report(c,p,q)
    row.update(reason=reason,steps=accepted,attempts=attempts,source_gain=t[0],
               method=t[1],scale=t[2],first_distance=t[3])
    return p,row


def refine(c,trials):
    """Keep the first successful correction. One shorter restart on a failure."""
    choices = [v for v in trials if v[0]>GAIN]
    if not choices:
        return None,[]
    x = scene(c.p)
    best = choices[0]
    selected = [best]
    alt = next((t for t in choices[1:] if t[3]<=.8*best[3]),None)
    if alt is not None:
        selected.append(alt)
    log = []
    for start in selected:
        u,row = correct(c,x,start)
        log.append(row)
        if row['clear']:
            return u,log
    return None,log
