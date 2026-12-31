"""Rotation-aware block ascent and geometry-aware initial candidates.

Only the propagation bank, physical parameters and the method's limits
enter candidate generation. Reading the published panels is a separate step.
"""
from dataclasses import dataclass
import math
import numpy as np
from channels import need, herm, power, NOISE, N
from model import choose,apply,inner,norm,projected
from beam import update


@dataclass(frozen=True)
class Policy:
    outer: int = 36
    beam: int = 4
    phase: int = 4
    angle: int = 3
    poses: int = 9
    threshold: float = 1.e-5
    consecutive: int = 3
    line: int = 28
    armijo: float = 1.e-5


def full_power(x,w):
    return apply(math.sqrt(x.watts)/norm(w),w)


def ordinary(x):
    eye = np.broadcast_to(np.eye(x.m),(x.size,x.m,x.m))
    w = np.concatenate([x.Wc,eye],axis=2)
    return full_power(x,w),np.ones((x.size,N),complex),np.zeros((x.size,6))


def prepare_w(x,f,sense=.006):
    """Regularized zero forcing with a sensing floor, valid on blocked channels."""
    h = f[:,:,:x.k]
    reg = (x.k*NOISE/x.watts)*np.eye(x.k)
    gram = herm(h)@h
    Wc = h@np.linalg.inv(gram+reg)
    n = norm(Wc)
    Wc = apply(1./np.maximum(n,1.e-12),Wc)
    eye = np.broadcast_to(np.eye(x.m),(x.size,x.m,x.m))
    Ws = eye*math.sqrt(sense/x.m)
    return full_power(x,np.concatenate((Wc,Ws),axis=2))


def phases(x,cache,user):
    """Align each reflected contribution at one direct-user combiner."""
    h,C,g,_ = cache
    a = h[:,:,user]
    # On a blocked direct path, steer along the strongest bridge column.
    j = np.argmax(power(C).sum(1),axis=1)
    a = choose(norm(a)>1.e-13,a,C[np.arange(len(C)),:,j])
    coeff = ((a.conj()[:,None,:]@C)[:,0,:]*g[:,:,user])
    return np.exp(-1j*np.angle(coeff))


def stable(x,cache):
    # At b=0 a sub-ulp perturbation can change which half-space is
    # active. Avoid line-search endpoints on those ambiguous boundaries.
    if x.b or x.archive:
        return np.ones(len(cache[0]),bool)
    return np.logical_and.reduce([np.min(abs(c[2]),axis=(1,2))>1.e-9
                                  for c in cache[3][2:] if c is not None])


def take_score(x,w,p,r):
    f = x.field(x.channels(r),p)
    q = x.metrics(w,f)
    return np.where(q['overlap']>1.e-14,q['utility'],-np.inf)


def starts(x,policy):
    w,p,r = ordinary(x)
    best = [w,p,r]
    score = take_score(x,w,p,r)
    initial = score.copy()
    count = np.zeros(x.size,int)
    def keep(f,new_p,new_r,valid):
        new = prepare_w(x,f)
        metric = x.metrics(new,f)
        ok = valid&(metric['overlap']>1.e-14)&(metric['utility']>score)
        score[ok] = metric['utility'][ok]
        for a,b in zip(best,(new,new_p,new_r)):
            a[ok] = b[ok]
        count[ok] += 1
    # A zero pose and a deterministic set spread over the allowed box.
    # Projection into any smaller box is applied before scoring.
    spin = np.sqrt([2,3,5,7,11,13])
    for j in range(policy.poses if np.any(x.limits)else 1):
        if j==0:
            angles = np.zeros_like(r)
        else:
            sample = ((j*spin)%1)*2.-1.
            angles = np.broadcast_to(sample*x.limits,r.shape)
        poses = [angles]
        if j and x.limits[0] and x.limits[3]:
            poses.extend([angles*[1,1,1,0,0,0],angles*[0,0,0,1,1,1]])
        for pose in poses:
            base = x.channels(pose)
            valid = stable(x,base)
            unity = np.ones_like(p)
            keep(x.field(base,unity),unity,pose,valid)
            if x.enabled:
                for u in (range(x.k) if j==0 else ((j-1)%x.k,)):
                    th = phases(x,base,u)
                    keep(x.field(base,th),th,pose,valid)
    need(np.isfinite(score).all(),'initial overlap')
    return tuple(best),initial,score,count


def secant(s,y,seed,upper):
    # Use the curvature of the minimization of -utility.
    curvature = -inner(s,y)
    length = inner(s,s)
    bb = np.divide(length,curvature,where=curvature>1.e-18,out=seed.copy())
    return np.clip(bb,1.e-9,upper)


def phase_step(x,w,cache,p,policy,seed):
    """Riemannian conjugate gradient on the product of complex circles."""
    restart = np.zeros(x.size,int)
    fail = restart.copy()
    tries = restart.copy()
    old = None
    for _ in range(policy.phase):
        f = x.field(cache,p)
        base = x.metrics(w,f,True)
        ambient,_ = x.derivative(cache,p,base['gf'],False)
        g = (p.conj()*ambient).imag
        gg = inner(g,g)
        direction = g
        if old is not None:
            prior,grad,d = old
            # Projection transport written in the unit-circle angle basis.
            carry = np.real(p*prior.conj())
            y = g-grad*carry
            raw = inner(g,y)/np.maximum(1.e-22,inner(grad,grad))
            v = g+raw[:,None]*carry*d
            reject = (inner(v,g)<=.1*gg)|(inner(v,v)>100*gg)
            restart += reject&(gg>1.e-16)
            direction = choose(reject,g,v)
            seed = secant(np.angle(p*prior.conj()),y,seed,10.)
        old = (p,g,direction)
        slope = inner(g,direction)
        active = gg>1.e-16
        if not active.any():
            break
        step = np.minimum(seed,2./np.maximum(abs(direction).max(1),1.e-12))
        result = p.copy()
        h,C,G,_ = cache
        for _ in range(policy.line):
            ids = np.where(active)[0]
            phi = p[ids]*(1.+1j*apply(step[ids],direction[ids]))
            phi /= abs(phi)
            candidate = h[ids]+(C[ids]*phi[:,None,:])@G[ids]
            z = x.metrics(w[ids],candidate)
            good = (z['utility']>=base['utility'][ids]+policy.armijo*step[ids]*slope[ids])&(z['overlap']>1.e-14)
            tries[ids] += 1
            result[ids[good]] = phi[good]
            active[ids[good]] = False
            if not active.any():
                break
            step[active] *= .5
        fail += active
        p = result
        seed = np.where(active,.1,np.minimum(10.,1.6*step))
    return p,seed,restart,fail,tries


def rotate_step(x,w,p,r,cache,policy,seed):
    """Ascent BB, projection in radians, and a separate line search per channel."""
    old = None
    tries = np.zeros(x.size,int)
    fail = tries.copy()
    for _ in range(policy.angle):
        f = x.field(cache,p)
        base = x.metrics(w,f,True)
        _,g = x.derivative(cache,p,base['gf'])
        pg = projected(r,g,x.limits)
        if old is not None:
            prior,grad = old
            seed = secant(r-prior,g-grad,seed,1.)
        old = (r,g)
        active = norm(pg)>1.e-7
        if not active.any():
            break
        step = np.minimum(seed,.4/np.maximum(np.max(abs(pg),axis=1),1.e-14))
        result = r.copy()
        for _ in range(policy.line):
            ids = np.flatnonzero(active)
            t = np.clip(r[ids]+step[ids,None]*pg[ids],-x.limits,x.limits)
            gap = inner(t-r[ids],g[ids])
            y = x if len(ids)==x.size else x.subset(ids)
            link = y.channels(t)
            test = y.field(link,p[ids])
            trial = y.metrics(w[ids],test)
            good = ((trial['utility']>=base['utility'][ids]+policy.armijo*gap)&
                    (trial['overlap']>1.e-14)&(gap>0.)&stable(y,link))
            result[ids[good]] = t[good]
            tries[ids] += 1
            active[ids[good]] = False
            if not active.any():
                break
            step[active] *= .5
        fail += active
        r = result
        seed = np.where(active,.01,np.minimum(1.,1.6*step))
        cache = x.channels(r)
    return r,cache,seed,fail,tries

def optimize(x,policy=Policy(),warm=None,*,screen=True,fallback=None):
    """Run an explicit block budget with a rolling relative change test.

    Each line search has its own state and each seed retires independently.
    The test is an outer objective test. Separate projected and tangential
    diagnostics are evaluated only at the returned joint state.
    """
    if screen:
        (w,p,r),initial,score,count = starts(x,policy)
    else:
        # Controlled ablation. Keep the same optimizer and budgets.
        w,p,r=ordinary(x)
        initial=take_score(x,w,p,r)
        score=initial.copy()
        count=np.zeros(x.size,int)
    warm_used = np.zeros(x.size,bool)
    if warm is not None:
        wt,pt,rt = warm
        wt = full_power(x,wt)
        rt = np.clip(rt,-x.limits,x.limits)
        score_warm = take_score(x,wt,pt,rt)
        warm_used = score_warm>score
        score = np.maximum(score,score_warm)
        for a,b in zip((w,p,r),(wt,pt,rt)):
            a[warm_used] = b[warm_used]
    need(np.isfinite(initial).all() and (score>=initial-1.e-11).all(),'seeded scores')
    track = [score.copy()]
    addr = np.arange(x.size)
    hist = {name:np.zeros(x.size,int)for name in
                ('outer','consecutive','beam_trials','phase_trials','rotation_trials',
                 'phase_misses','rotation_misses','restarts')}
    hist.update(first=initial,seeded=score.copy(),accepted_starts=count,transfer=warm_used,
                final_change=np.zeros(x.size),beam_gain=np.zeros(x.size),
                phase_gain=np.zeros(x.size),rotation_gain=np.zeros(x.size))
    beam_rate = None
    angle_rate = np.full(x.size,.02)
    phase_rate = np.full(x.size,.5)
    for outer in range(1,policy.outer+1):
        y = x if len(addr)==x.size else x.subset(addr)
        u,q,t = w[addr],p[addr],r[addr]
        start = score[addr].copy()
        cache = y.channels(t)
        f = y.field(cache,q)
        for _ in range(policy.beam):
            u,beam_rate,trials = update(y,f,u,beam_rate,fallback=fallback)
            hist['beam_trials'][addr] += trials
        after_w = y.metrics(u,f)['utility']
        after_p = after_w
        if y.enabled:
            q,phase_rate,restarts,miss,trials = phase_step(y,u,cache,q,policy,phase_rate)
            hist['restarts'][addr] += restarts
            hist['phase_trials'][addr] += trials
            hist['phase_misses'][addr] += miss
            after_p = y.metrics(u,y.field(cache,q))['utility']
        if np.any(y.limits):
            t,cache,angle_rate,miss,trials = rotate_step(y,u,q,t,cache,policy,angle_rate)
            hist['rotation_trials'][addr] += trials
            hist['rotation_misses'][addr] += miss
        end = y.metrics(u,y.field(cache,q))['utility']
        for a,b,key in [(start,after_w,'beam'),(after_w,after_p,'phase'),(after_p,end,'rotation')]:
            need((b>=a-1.e-9).all(),key+' ascent')
            hist[key+'_gain'][addr] += b-a
        w[addr],p[addr],r[addr] = u,q,t
        score[addr] = end
        track.append(score.copy())
        change = np.abs(end-start)/(1.+np.abs(start))
        hist['outer'][addr] = outer
        hist['consecutive'][addr] = (hist['consecutive'][addr]+1)*(change<policy.threshold)
        hist['final_change'][addr] = change
        stay = hist['consecutive'][addr]<policy.consecutive
        if not stay.any():
            break
        beam_rate,phase_rate,angle_rate = beam_rate[stay],phase_rate[stay],angle_rate[stay]
        addr = addr[stay]
    hist['stop'] = hist['consecutive']>=policy.consecutive
    final = x.diagnostics(w,p,r)
    need(np.max(abs(final['utility']-score))<1.e-9,'terminal rescore')
    need(all(np.isfinite(z).all()for z in final.values()),'finite terminal')
    need(np.min(final['overlap'])>1.e-14 and np.min(final['inv'])>0.,'finite optimal scale')
    need(max(np.max(final[key]) for key in ('power_error','modulus','box'))<1.e-10,'constraints')
    return (w,p,r),dict(**hist,**final),np.stack(track)
