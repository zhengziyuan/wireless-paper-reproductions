"""Guard the full linear model, then score changes to the actual panel normals.

The linear model gives a trial direction. Its value is not a nonlinear bound.
Incumbent feasibility is recorded separately from the trial movement.
"""
import numpy as np

from records import require
from actual import PAD,BAND,A_MIN,legal
from field_check import basis
from linear_check import (RADIUS,LEVEL,heuristics,proposals,exact_arrays,
                          inside,upper,lower)
from direction_probe import FRACTIONS,project


def program(c):
    p = c.p
    q = c.base
    r = p['angles']
    lim = c.limits
    free = np.flatnonzero(lim)
    v = q['v']
    k = len(q['gradient'])-6
    ix = np.r_[np.arange(k),k+free]
    g = q['gradient'][ix]
    names,rows,slacks = [],[],[]

    def add(label,vector,slack):
        # When the high-precision centre fails, zero slack gives a proposal
        # model only. Such rows are identified separately, never certified as
        # a feasible centre for the original guarded problem.
        if np.linalg.norm(vector)>1.e-30:
            rows.append(vector)
            names.append(label)
            slacks.append(max(0.,float(slack)))

    add(('power',0,0),np.r_[v,np.zeros(len(g)-len(v))],0.)
    for i,h in enumerate(free):
        dist = lim[h]-abs(r[h])
        if dist<=RADIUS+1.e-12:
            u = np.zeros_like(g)
            u[k+i] = np.sign(r[h])
            add(('box',1+h//3,1+h%3),u,dist)
    for j,rays in enumerate(c.rays):
        if not lim[3*j]:
            continue
        off = k+int(np.sum(free<3*j))
        _,_,_,der = basis(r[3*j:3*j+3])
        jac = rays@np.column_stack([t[2] for t in der])
        mask = abs(q['rays'][j*c.n:(j+1)*c.n])<=RADIUS+c.band+PAD
        for t in np.flatnonzero(mask):
            u = np.zeros_like(g)
            u[off:off+3] = -c.sigma[j*c.n+t]*jac[t]
            add(('ray',j+1,t+1),u,c.gap(j,t))
    d = -q['targetGradient'][ix]
    if c.A-A_MIN<=2.*RADIUS*np.linalg.norm(d):
        add(('floor',0,0),d,c.A-A_MIN)
    D = np.column_stack(rows)
    b = np.asarray(slacks)
    length = np.linalg.norm(D,axis=0)
    return dict(g=g,D=D,b=b,labels=names,M=D/length,h=b/length,lengths=length)


def direction(c):
    """Recover finite witnesses by active faces, then check with rational numbers."""
    m = program(c)
    arrays = exact_arrays(m)
    guess = heuristics(m)
    price,possible = proposals(m,guess)
    lo,u = inside(m,arrays,possible)
    hi = min(upper(arrays,v) for v in (price,guess['prices']))
    require(0.<=lo<=hi and lower(arrays,u)==lo,'linear certification of local proposal')
    free = np.flatnonzero(c.limits)
    step = np.zeros(6)
    step[free] = u[-len(free):]
    step[2::3] = 0.
    return dict(lo=lo,hi=hi,rows=len(m['labels']),floor=int(('floor',0,0) in m['labels'])),step


def lift(c,j,step):
    r = c.p['angles'][3*j:3*j+3]
    _,_,n,der = basis(r)
    J = np.column_stack((der[0][2],der[1][2]))
    rays = c.rays[j]
    sigma = c.sigma[j*c.n:(j+1)*c.n]
    v = rays@n
    mask = abs(v)<=2*RADIUS
    M = sigma[mask,None]*(rays[mask]@J)
    b = c.band+PAD-sigma[mask]*v[mask]
    # The two-dimensional projection may be empty or nearly singular.
    # Reject, then keep the straight trial as a separate comparison.
    try:
        h = project(M,b,step)
    except (ValueError,np.linalg.LinAlgError):
        return None
    if np.linalg.norm(h)>RADIUS:
        return None
    x,y,z = n+J@h
    return np.array([np.arctan2(-y,z),np.arctan2(x,np.hypot(y,z))])


def trial_grid(c,step):
    """Seven radii, two representations. Hold W, phase and both spins fixed."""
    r = c.p['angles']
    lim = c.limits
    out = []
    for normal in (0,1):
        for scale in FRACTIONS:
            a = r.copy()
            for j in range(len(c.rays)):
                if not lim[3*j]:
                    continue
                z = slice(3*j,3*j+2)
                y = lift(c,j,step[z]*scale) if normal else r[z]+step[z]*scale
                if y is None:
                    break
                a[z] = y
            else:
                norm = np.linalg.norm(a-r)
                if not (0.<norm<=RADIUS and np.all(abs(a)<=lim)):
                    continue
                q = c.field(c.p,a)
                margin = c.margin(q)
                if not legal(q) or margin<=.5*PAD:
                    continue
                out.append((q['utility']-c.base['utility'],normal,scale,norm,margin,a))
    return sorted(out,key=lambda v:-v[0])


def diagnostic(c,d,linear,trials):
    p = c.p
    q = c.base
    gain,mode,scale,norm,margin,a = trials[0] if trials else (0.,-1,0.,0.,0.,p['angles'])
    t = c.state(dict(p,angles=a)) if trials else q
    power = int(p['cfg'][3])
    micro,tick,valid = c.probes(p,q)
    fields = dict(index=p['index'],id=p['setting'],seed=p['seed'],stage=p['stage'],b=power,
                  ris=int(len(c.rays)==2),aligned=int(c.precise_clear),
                  shift=c.mask_changes,border=c.padded,err=c.score_error,ord_err=c.ord_error,
                  utility=q['utility'],rate=q['rate'],nmse=q['nmse'],
                  overlap=q['overlap'],refined=c.A,cosine=q['cosine'],ordinary=q['ordinary'],
                  side=q['side'],micro=micro,tick=tick,valid=valid,
                  **linear,dx=d[0],dy=d[1],du=d[3],dv=d[4],
                  admissible=len(trials),normal=sum(v[1] for v in trials),
                  method=mode,scale=scale,distance=norm,margin=margin,gain=gain,
                  trial_side=t['side'],trial_ordinary=t['ordinary'],
                  trial_rate=t['rate'],trial_nmse=t['nmse'],trial_utility=t['utility'])
    return fields


def assess(p):
    from actual import Channel
    ch = Channel(p)
    linear,step = direction(ch)
    trials = trial_grid(ch,step)
    row = diagnostic(ch,step,linear,trials)
    return ch,row,trials
