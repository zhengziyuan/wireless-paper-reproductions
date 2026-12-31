"""Joint, projected quasi-Newton improvement after the three AO blocks.

The coordinates are full-power digital beams, real phase angles and Euler
rotations. Each seed has its own secant memory and backtracking decisions.
"""
from dataclasses import dataclass
import math
import numpy as np
from channels import need, N
from model import apply, inner, norm, projected
from design import optimize, Policy, stable


@dataclass(frozen=True)
class Refinement:
    steps: int = 140
    memory: int = 9
    min_steps: int = 8
    window: int = 4
    relative: float = 1.e-6
    line: int = 23
    armijo: float = 1.e-5
    phase: float = 6.
    angle: float = .18


class Coordinates:
    def __init__(self,x,policy):
        self.scale = math.sqrt(x.watts)
        self.limit = x.limits/policy.angle
        self.length = x.m*(x.k+x.m)
        self.method = policy
        self.shape = (x.m,x.m+x.k)

    def pack(self,w,p,r):
        z = (w/self.scale).reshape(len(w),-1)
        return np.concatenate([z.real,z.imag,np.angle(p)/self.method.phase,r/self.method.angle],axis=1)

    def unpack(self,x):
        a = self.length
        u = x[:,:a]+1j*x[:,a:2*a]
        w = u.reshape((-1,*self.shape))*self.scale
        p = np.exp(1j*x[:,-N-6:-6]*self.method.phase)
        r = x[:,-6:]*self.method.angle
        return w,p,r

    def projected(self,v,g):  # project onto the sphere and box tangent cone
        t = self.length*2
        v = v.copy()
        v[:,:t] -= apply(inner(v[:,:t],g[:,:t]),g[:,:t])
        v[:,-6:] = projected(g[:,-6:],v[:,-6:],self.limit)
        return v

    def trial(self,q,d,step):
        z = q+step[:,None]*d
        a = self.length*2
        z[:,:a] /= norm(z[:,:a])[:,None]
        z[:,-6:] = np.clip(z[:,-6:],-self.limit,self.limit)
        return z

    def gradient(self,x,q):
        w,p,r = self.unpack(q)
        info = x.evaluate(w,p,r)
        g = info['gw'].reshape(len(q),-1)*self.scale
        packed = np.concatenate([g.real,g.imag,info['angle']*self.method.phase,
                                 info['rotation']*self.method.angle],axis=1)
        return info['utility'],self.projected(packed,q)

    def direction(self,x,g,q,pairs):
        z = g.copy()
        a = []
        for s,y,inv in reversed(pairs):
            scale = inv*inner(z,s)
            a.append(scale)
            z -= scale[:,None]*y
        init = np.minimum(.25,1./np.maximum(1.e-15,8.*norm(g)))
        if pairs:
            s,y,inv = pairs[-1]
            seed = np.maximum(1.e-10,inner(s,y)/np.maximum(1.e-30,inner(y,y)))
            init = np.where(inv>0.,np.minimum(seed,10.),init)
        z *= init[:,None]
        for (s,y,inv),alpha in zip(pairs,reversed(a)):
            z += (alpha-inv*inner(z,y))[:,None]*s
        z = self.projected(z,q)
        bad = inner(z,g)<1.e-4*norm(z)*norm(g)
        z[bad] = init[bad,None]*g[bad]
        ratio = np.maximum.reduce((norm(z[:,:self.length*2])/.8,
                np.max(np.abs(z[:,-N-6:-6]),axis=1)*self.method.phase/2.,
                np.max(np.abs(z[:,-6:]),axis=1)*self.method.angle/.25,np.ones(len(g))))
        return z/ratio[:,None]


def _joint_pass(x,start,method,minimum_overlap):
    accepted_overlap=np.full(x.size,-1.)
    coords = Coordinates(x,method)
    solution = coords.pack(*start)
    active = np.arange(x.size)
    pairs = []
    q = solution.copy()
    score,g = coords.gradient(x,q)
    values = score.copy()
    status = {k:np.zeros(x.size,int)for k in ('steps','small','calls','misses','dropped','restricted')}
    status.update(last=np.zeros(x.size),before=score.copy())
    track = [values.copy()]
    streak = np.zeros(x.size,int)
    for j in range(method.steps):
        d = coords.direction(x,g,q,pairs)
        next_q = q.copy()
        trial_score = score.copy()
        step = np.ones(len(q))
        untried = norm(g)>1.e-9
        for h in range(method.line):
            loc = np.flatnonzero(untried)
            if not len(loc):
                break
            if h==10 and np.any(x.limits):
                # Retry without crossing a visibility boundary. Count the
                # restricted line explicitly, even when it succeeds.
                status['restricted'][active[loc]] += 1
                d[loc,-6:] = 0.
                no_ascent = inner(d[loc],g[loc])<=0.
                if no_ascent.any():
                    v = g[loc[no_ascent]].copy()
                    v[:,-6:] = 0.
                    d[loc[no_ascent]] = apply(.05/np.maximum(1.,norm(v)),v)
                step[loc] = 1.
            trial = coords.trial(q[loc],d[loc],step[loc])
            ids = active[loc]
            y = x if len(ids)==x.size else x.subset(ids)
            w,p,r = coords.unpack(trial)
            cache = y.channels(r)
            test = y.metrics(w,y.field(cache,p))
            directional = inner(g[loc],trial-q[loc])
            accept = (stable(y,cache)&(directional>0.)&(test['overlap']>minimum_overlap)&
                      (test['utility']>=score[loc]+method.armijo*directional))
            good = loc[accept]
            next_q[good] = trial[accept]
            accepted_overlap[active[good]] = test['overlap'][accept]
            status['calls'][ids] += 1
            trial_score[good] = test['utility'][accept]
            untried[good] = False
            step[untried] *= .5
        status['misses'][active] += untried
        status['steps'][active] = j+1
        relative = (trial_score-score)/(1.+np.abs(score))
        need(np.all(relative>=-1.e-10),'projected joint step')
        status['last'][active] = relative
        status['small'][active] = (status['small'][active]+1)*((relative<method.relative)&~untried)
        solution[active] = next_q
        values[active] = trial_score
        track.append(values.copy())
        keep = ((status['small'][active]<method.window)|(j+1<method.min_steps))
        # Repeated failures are distinct from an objective stop.
        streak[active] = (streak[active]+1)*untried
        blocked = streak[active]>=3
        keep &= ~blocked
        if not keep.any() or j+1>=method.steps:
            break
        active = active[keep]
        y = x if x.size==len(active)else x.subset(active)
        old_q,old_g = q[keep],g[keep]
        q = next_q[keep]
        score,g = coords.gradient(y,q)
        need(np.max(abs(score-values[active]))<1.e-8,'joint re-evaluation')
        s = q-old_q
        delta = old_g-g
        curvature = inner(s,delta)
        used = (curvature>1.e-10*norm(s)*norm(delta))&(curvature>1.e-20)
        status['dropped'][active] += ~used
        inv = np.divide(1.,curvature,where=used,out=np.zeros_like(curvature))
        pairs = [(a[keep],b[keep],c[keep])for a,b,c in pairs[-method.memory+1:]]
        pairs.append((s,delta,inv))
    state = coords.unpack(solution)
    final = x.diagnostics(*state)
    need(max(np.max(final[k])for k in ('power_error','modulus','box'))<1.e-10,'joint constraints')
    need(np.max(abs(final['utility']-values))<1.e-8,'joint score')
    status['small_stop'] = status['small']>=method.window
    return state,dict(**status,**final),np.stack(track),accepted_overlap


def refine(x,start,method=Refinement()):
    """Preserve the actual incumbent at a grazing visibility boundary.

    The conversion from radians to scaled coordinates and back can move a
    rotation by one floating-point spacing. If the converted incumbent is
    outside the numerical overlap guard and no joint trial was accepted,
    retain the original, valid AO state. Keep every unsuccessful search.
    """
    state,info,trace,accepted=_joint_pass(x,start,method,1.e-14)
    bad=np.flatnonzero((info['overlap']<=1.e-14)|(info['inv']<=0.))
    audit=[]
    if len(bad):
        need(np.all(accepted[bad]<0.),'accepted a state below the overlap guard')
        for i in bad:
            audit.append(dict(seed=int(x.seed[i]),accepted=0,
                      rounded_overlap=float(info['overlap'][i]),steps=int(info['steps'][i]),
                      misses=int(info['misses'][i]),
                      angle_change=float(np.max(abs(state[2][i]-start[2][i])))))
        for trial,anchor in zip(state,start,strict=True):
            trial[bad]=anchor[bad]
        final=x.diagnostics(*state)
        need(np.max(abs(final['utility']-info['utility']))<1.e-8,'incumbent score')
        info.update(final)
        for i,item in zip(bad,audit,strict=True):
            item['retained_overlap']=float(final['overlap'][i])
            trace[:,i]=final['utility'][i]
        info['before'][bad]=final['utility'][bad]
    need(np.min(info['overlap'])>1.e-14 and np.min(info['inv'])>0.,'finite scale')
    info['scale_checks']=audit
    return state,info,trace
