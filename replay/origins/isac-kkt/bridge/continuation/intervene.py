"""Uniform follow-up policy for the two independently budgeted bridge studies."""
from collections import Counter

import numpy as np
from scipy.optimize import brentq

from branch_checks import (need, normal, local, expand, current, regions, rays, overlap_gradient,
    envelope, stable, permitted, search, TOL, EPS, CUT, FLOOR, CAP, BOX, WEAK, N, retract)
from decimal_check import utility as precise

TICK = np.deg2rad(.01)
SMALL = 2.e-7
TIE = 1.e-9
ROUNDS = 2
TRUSTS = 3
TARGET = FLOOR*(1.+5.e-5)


def crossings(U,r,k):
    """Nearest representative of each zero on an Euler-coordinate line."""
    cx,sx = np.cos(r[0]),np.sin(r[0])
    cy,sy = np.cos(r[1]),np.sin(r[1])
    a,b,c = U.T
    if k==0:
        A,B,C = c*cy,-b*cy,a*sy
    else:
        A,B,C = c*cx-b*sx,a,np.zeros(len(U))
    radius = np.hypot(A,B)
    ok = (radius>1.e-14)&(np.abs(C)<=radius*(1.+2.e-14))
    phi = np.arctan2(B[ok],A[ok])
    gap = np.arccos(np.clip(-C[ok]/radius[ok],-1.,1.))
    raw = np.r_[phi+gap,phi-gap]
    d = np.remainder(raw-r[k]+np.pi,2*np.pi)-np.pi
    return r[k]+d[abs(d)<=TICK+1.e-12]


def pin(x,r,j):
    """Test the exact box face and restore an adjacent contact on a spare angle."""
    k = j%3
    side = j-k
    idx = slice(side,side+3)
    face = r.copy()
    face[j] = np.copysign(x.limits[j],r[j])
    yield face
    if k==2:
        return
    free = 1-k
    U = rays(x,side)
    v = U@normal(r[idx])[0]
    for i in np.flatnonzero(abs(v)<=CUT):
        edge = 1.0002e-9 if not x.b else 1.e-13
        for t in (v[i],np.copysign(edge,v[i]),-np.copysign(edge,v[i])):
            offset = face.copy()
            for _ in range(4):
                n,J,_,_ = normal(offset[idx])
                g = U[i]@J[:,free]
                if abs(g)<1.e-10:
                    break
                offset[side+free] -= (U[i]@n-t)/g
            if np.max(abs(offset-r))<=TICK and (abs(offset)<=x.limits).all():
                yield offset


def angles(x,r):
    """Explicit tests at both probe sizes and on both sides of nearby roots."""
    seen = {tuple(r)}
    for j in np.flatnonzero(x.limits):
        if x.limits[j]-abs(r[j])<=BOX:
            for v in pin(x,r,j):
                if tuple(v) not in seen:
                    seen.add(tuple(v))
                    yield 'face',v
        k = j%3
        points = [r[j]+s*d for s in (-1.,1.) for d in (SMALL,TICK)]
        if k!=2:
            roots = crossings(rays(x,j-k),r[j-k:j-k+3],k)
            for t in roots:
                points.extend(t+s*d for d in (2.e-9,2.e-7,2.e-6) for s in (-1.,1.))
            edges = np.unique(np.r_[r[j]-TICK,roots,r[j]+TICK])
            points.extend((edges[:-1]+edges[1:])*.5)
        for val in points:
            a = r.copy()
            a[j] = np.clip(val,max(-x.limits[j],r[j]-TICK),min(x.limits[j],r[j]+TICK))
            if tuple(a) not in seen:
                seen.add(tuple(a))
                yield 'axis',a


def level(x,state,gradient,trace):
    """Attempt a strict interior return along an angular normal.

    This is only a proposal. The mask, exact energy guard and utility are
    checked anew. No continuation is allowed to replace a zero profile.
    """
    w,p,r = state
    h = np.zeros(6)
    h[x.limits>0.] = gradient[2*w.size+N*int(x.enabled):]
    norm = np.linalg.norm(h)
    if norm<1.e-18:
        return
    h /= norm
    keep = np.flatnonzero(x.desired)+x.k
    def pose(t):
        return np.clip(r+t*h,-x.limits,x.limits)
    def err(t):
        f = x.field(x.channels(pose(t)[None]),p[None])[0][:,keep]
        trace['level'] += 1
        return float(np.linalg.norm(f.conj().T@w)**2-TARGET)
    start = err(0.)
    for sign in (1.,-1.):
        for radius in (2.e-10,2.e-8,2.e-6,2.e-4,.01):
            end = sign*radius
            if err(end)*start>0.:
                continue
            try:
                t = brentq(err,min(0.,end),max(0.,end),xtol=5.e-16,rtol=5.e-15,maxiter=70)
            except (RuntimeError,ValueError):
                continue
            yield w,p,pose(t)
            break


def offers(x,state,trace):
    """Return the best candidates from distinct local interventions."""
    w,p,r = state
    source = regions(x,x.channels(r[None]))[0]>0.
    blocks = {}
    trial = list(angles(x,r))
    for i in range(0,len(trial),48):
        rows = trial[i:i+48]
        u = x.subset(np.zeros(len(rows),int))
        R = np.stack([v[1] for v in rows])
        cache = u.channels(R)
        scores = u.metrics(np.broadcast_to(w,(len(rows),*w.shape)),
                           u.field(cache,np.broadcast_to(p,(len(rows),len(p)))))
        changed = ((regions(u,cache)>0.)!=source).any(1)
        ok = stable(u,cache)&(scores['overlap']>FLOOR)&(scores['inv']>0.)
        trace['examined'] += len(rows)
        trace['rejected'] += int((~ok).sum())
        trace['crossing'] += int((ok&changed).sum())
        for j in np.flatnonzero(ok):
            val = scores['utility'][j]
            method = rows[j][0] if rows[j][0]=='face' else ('across' if changed[j] else 'same')
            if method not in blocks or val>blocks[method][0]:
                blocks[method] = (float(val),(w,p,R[j].copy()))

    def add(label,q):
        trace['examined'] += 1
        if not permitted(x,q):
            trace['rejected'] += 1
            return
        val = float(x.diagnostics(*expand(q))['utility'][0])
        if label not in blocks or val>blocks[label][0]:
            blocks[label] = val,q

    z = local(x,0,*state)
    weak = z['overlap']<WEAK
    if weak:
        h = overlap_gradient(x,state)
    _,direction = envelope(x,state,True)
    size = np.linalg.norm(direction)
    if size>1.e-15:
        for radius in (1.e-3,1.e-5,1.e-7,1.e-9,1.e-11):
            q = retract(x,*state,(radius/size)*direction,z['free'])
            add('tangent',q)
            if weak:
                for v in level(x,q,h,trace):
                    add('level',v)
    if weak:
        for pose in [r]+[q[-1] for _,q in list(blocks.values())]:
            for q in level(x,(w,p,pose),h,trace):
                add('level',q)
    return blocks

def attempt(x,start,cap,trace):
    """Continue from the actual command and reinitialize the trust radius."""
    trial,status = search(x,start,cap=cap,tol=TOL)
    trace['steps'] += int(status['steps'])
    trace['trials'] += int(status['trials'])
    trace['calls'] += 1
    trace['capped'] += int(status['reason']=='budget')
    trace['stalled'] += int(status['reason']=='no_progress')
    need(status['steps']<=cap and permitted(x,trial),'trust budget and feasibility')
    return trial,float(status['after'])


def choose(x,incumbent,menu,trace):
    """Choose the best raw utility. Resolve small incumbent differences at 36 digits."""
    base = float(x.diagnostics(*expand(incumbent))['utility'][0])
    best = ('hold',incumbent)
    if not menu:
        return best
    ordered = sorted(menu,key=lambda t:-t[0])
    if ordered[0][0]>base+TIE:
        return ordered[0][1:]
    original = high = None
    for value,name,state in ordered:
        if value<base-TIE:
            break
        if all(np.array_equal(v,u) for v,u in zip(incumbent,state,strict=True)):
            continue
        if original is None:
            original,profile = precise(x,incumbent)
            need(profile>0 and abs(float(original)-base)<1.e-7,'decimal incumbent')
            high = original
        q,A = precise(x,state)
        trace['ties'] += 1
        need(abs(float(q)-value)<1.e-7,'decimal candidate')
        if q>high and A>FLOOR:
            high = q
            best = name,state
    return best


def equalize(x,first,used):
    """Match the original 140-step cap, starting from a short restart endpoint."""
    trace = Counter()
    left = CAP-int(used)
    need(left>0,'remaining trust allowance')
    s,v = attempt(x,first,left,trace)
    name,state = choose(x,first,[(v,'continued',s)],trace)
    return state,dict(trace,available=left,selected=name)


def extend(x,first):
    """A separately accounted rescue with the same limits for H, T, C and off."""
    trace = Counter()
    state = first
    route = []
    for k in range(ROUNDS):
        start = current(x,state)
        if start['passed']:
            break
        trace['rounds'] += 1
        offers_ = offers(x,state,trace)
        menu = [(v,name,t) for name,(v,t) in offers_.items()]
        order = [name for _,name,_ in sorted(menu,key=lambda row:-row[0])]
        # Reserve a slot for each physical alternative when it exists. A
        # nearly active mechanical face or weak target may need its own trial.
        names = order[:1]+['across','face','level','same','tangent']
        choices = list(dict.fromkeys(n for n in names if n in offers_))[:TRUSTS]
        for name in choices:
            v,q = offers_[name]
            if x.diagnostics(*expand(q))['overlap'][0]<FLOOR*(1.+2.e-7):
                continue
            t,val = attempt(x,q,CAP,trace)
            menu.append((val,name+'-trust',t))
        name,updated = choose(x,state,menu,trace)
        route.append(name)
        need(current(x,updated)['utility']>=start['utility']-TIE,'retained value')
        state = updated
        if name=='hold':
            break
    return state,dict(trace,route=route)
