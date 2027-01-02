"""Resolve a few difficult probes by solving for angular inequalities jointly.

The full tangent Hessian is regularized. Electronic coordinates are eliminated
by a Schur complement. Angular faces are small enough to enumerate. Every
proposal still has to pass a new field evaluation after the nonlinear lift.
"""
from itertools import combinations
import numpy as np
from scipy.linalg import cho_factor,cho_solve

from records import require,power,LIMIT
from actual import PAD, GAIN, PROBE
from retouch import scene, length, report
from second_order import local, retract, encode
from horizon import generators
from linear_check import RADIUS,groups
from direction_probe import project
from field_check import basis

BUFFER = 2.e-12


def constraints(c,p,free):
    """Return M d <= b. Use the current orientation and every reachable wall."""
    labels,rows,slack = [],[],[]
    r = p['angles']
    for j,rays in enumerate(c.rays):
        if not c.limits[3*j]:
            continue
        sl = slice(3*j,3*j+3)
        z = np.flatnonzero(free//3==j)
        _,_,normal,J = basis(r[sl])
        sigma = c.sigma[c.n*j:c.n*(j+1)]
        g = sigma*(rays@normal)-c.band-BUFFER
        for i in np.flatnonzero(g<=2.01*RADIUS):
            u = np.zeros(len(free))
            u[z] = -sigma[i]*np.array([rays[i]@dn for _,_,dn in J])
            labels.append(('ray',j+1,int(i)+1))
            rows.append(u)
            slack.append(g[i])
    for j,a in enumerate(free):
        b = c.limits[a]-abs(r[a])
        if b<=2.01*RADIUS:
            u = np.zeros(len(free))
            u[j] = np.sign(r[a])
            labels.append(('box',1+a//3,1+a%3))
            rows.append(u)
            slack.append(b)
    return labels,np.asarray(rows).reshape(-1,len(free)),np.asarray(slack)


def lift(c,p,t,free):
    """Closest local angular correction under true Euler box and side margins."""
    a = p['angles'].copy()
    a[free] += t
    lim = c.limits
    np.clip(a,-lim,lim,out=a)
    for j,rays in enumerate(c.rays):
        if not lim[3*j]:
            continue
        xy = slice(3*j,3*j+2)
        sigma = c.sigma[c.n*j:c.n*(j+1)]
        target = a[xy].copy()
        for _ in range(4):
            _,_,n,deriv = basis(a[3*j:3*j+3])
            gaps = sigma*(rays@n)-c.band
            if min(gaps)>=.75*BUFFER:
                break
            active = gaps<2.01*RADIUS
            J = np.column_stack((deriv[0][2],deriv[1][2]))
            M = sigma[active,None]*(rays[active]@J)
            b = BUFFER-gaps[active]
            I = np.eye(2)
            # Preserve an exact wall where it binds. Use offsets about the
            # current guess so feasibility tolerances are independent of r.
            M = np.vstack((M,I,-I))
            b = np.r_[b,-lim[xy]-a[xy],a[xy]-lim[xy]]
            try:
                d = project(M,b,target-a[xy])
            except (ValueError,np.linalg.LinAlgError):
                return None
            a[xy] = np.clip(a[xy]+d,-lim[xy],lim[xy])
        # If a coordinate is already within a few ulps of a wall, test
        # the exact mechanical limit. The full mask gets checked afterwards.
        z = np.flatnonzero(abs(lim[xy]-abs(a[xy]))<5.e-15)+3*j
        a[z] = np.copysign(lim[z],a[z])
    return a


def faces(labels,M,b):
    n = M.shape[1]
    for i in groups(dict(labels=labels)):
        if not i:
            yield np.zeros(n),np.eye(n)
            continue
        B = M[i]
        U,d,V = np.linalg.svd(B,full_matrices=True)
        if d[-1]<1.e-12:
            continue
        t = V[:len(i)].T@((U.T@b[i])/d)
        if np.linalg.norm(t)<=2.01*RADIUS:
            yield t,V[len(i):].T


def solve_qp(H,g,s,k,M,b,support,cap):
    """Minimize .5 d'H d-g'd subject to M d_ang<=b and ||s+d||<=cap."""
    n = len(g)
    ia = np.arange(n)

    def shifted(mu):
        A = H.copy()
        A[ia,ia] += mu
        h = g-mu*s
        # Eliminate every electronic coordinate before solving on each face.
        F = cho_factor(A[:k,:k],check_finite=False)
        L = cho_solve(F,np.column_stack((h[:k],A[:k,k:])),check_finite=False)
        Schur = A[k:,k:]-A[k:,:k]@L[:,1:]
        cost = h[k:]-A[k:,:k]@L[:,0]
        best = None
        value = -np.inf
        for origin,Z in support:
            if Z.shape[1]:
                u = np.linalg.solve(Z.T@Schur@Z,Z.T@(cost-Schur@origin))
                r = origin+Z@u
            else:
                r = origin
            if np.max(M@r-b,initial=0.)>1.e-14:
                continue
            trial = (cost-.5*Schur@r)@r
            if trial>value:
                best,value = r,trial
        if best is None:
            return None
        return np.r_[L[:,0]-L[:,1:]@best,best]

    best = shifted(0.)
    if best is None or np.linalg.norm(s+best)<=cap:
        return best
    upper = max(1.e-3,np.linalg.norm(g)/cap)
    for _ in range(12):
        best = shifted(upper)
        if best is None:
            return None
        if np.linalg.norm(s+best)<=cap:
            break
        upper *= 4.
    else:
        return None
    low = 0.
    for _ in range(28):
        mid = .5*(low+upper)
        t = shifted(mid)
        if t is not None and np.linalg.norm(s+t)<=cap:
            best = t
            upper = mid
        else:
            low = mid
    return best


def advance(c,x,p,q,cap):
    r = p['angles']
    z = local(x,0,p['w'],p['phase'],r)
    root = np.sqrt(x.watts)
    n = z['dimension']
    k = n+36*int(x.enabled)
    scale = np.ones(len(z['g']))
    scale[n:k] = 1./6.
    free = np.flatnonzero(z['free'])
    g = z['tangent']*scale
    grad = np.r_[q['gradient'][:-6],q['gradient'][-6+free]]
    require(np.max(abs(z['g']*scale-grad))<1.e-6 and abs(z['value']-q['utility'])<1.e-8,
            'same physical derivatives for joint correction')
    # Use angular Lagrangian curvature, but keep possible inward angular motion.
    H = z['H']*scale*scale[:,None]
    for j,rays in enumerate(c.rays):
        if not c.limits[3*j]:
            continue
        sl = slice(3*j,3*j+3)
        start = k+int(np.sum(free<3*j))
        sector = slice(start,start+3)
        H[sector,sector] -= generators(rays,r[sl],c.limits[sl],g[sector])[1]
    values,V = np.linalg.eigh(-.5*(H+H.T))
    A = (V*np.maximum(values,1.e-3))@V.T
    s = np.zeros_like(g)
    s[:n] = encode(p['w']-c.p['w'])/root
    if x.enabled:
        s[n:k] = 6.*np.angle(p['phase']*c.p['phase'].conj())
    s[k:] = (r-c.p['angles'])[free]
    labels,M,b = constraints(c,p,free)
    support = list(faces(labels,M,b))
    d = solve_qp(A,g,s,k,M,b,support,cap)
    if d is None:
        return None

    def proposal(factor):
        u = scale*d*factor
        w,t,_ = retract(x,p['w'],p['phase'],r,u,z['free'])
        a = lift(c,p,u[k:],free)
        if a is None:
            return None
        return dict(p,w=w,phase=t,angles=a)
    return proposal


def follow(c,ratio):
    """A separate bounded search from the original control. Keep all failures."""
    x = scene(c.p)
    p,q = c.p,c.base
    trials = accepted = 0
    reason = 'budget'
    for j in range(5):
        f = advance(c,x,p,q,RADIUS*ratio)
        if f is None:
            reason = 'no_face'
            break
        for h in range(8):
            u = f(2.**(-h))
            trials += 1
            if u is None or length(c.p,u)>RADIUS:
                continue
            v = c.state(u)
            if not c.admissible(u,v) or v['utility']<q['utility']-2.e-12:
                continue
            if v['side']>=q['side'] and v['utility']<=q['utility']+2.e-12:
                continue
            accepted += 1
            p,q = u,v
            break
        else:
            reason = 'blocked'
            break
        if q['side']<=LIMIT:
            reason = 'side'
            break
    row = report(c,p,q)
    row.update(steps=accepted,attempts=trials,method=2,scale=ratio,reason=reason,
               first_distance=0.,source_gain=0.)
    return p,row
