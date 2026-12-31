"""A fixed-budget implementation of the four-block order in Algorithm 4.

The profile is intentionally distinct from experiments.py. One optimal
scale is held fixed during the entire W, phase and orientation pass. There
is no warm start, pose search or joint quasi-Newton step. Record the scores
before and after using the full power at the very end.
"""
from dataclasses import dataclass
import numpy as np

from channels import need,herm,power
from model import inner,apply,norm,choose,projected
from plan import layout
from design import ordinary,stable,secant,full_power
from beam import quadratic

# Both 30 dBm power panels and the five apertures directly linked to the
# fixed-pose numerical archive. Every selection is independent of the return.
PANEL = tuple(range(12,18))+tuple(range(42,48))+tuple(range(424,449,6))


@dataclass(frozen=True)
class Budget:
    cycles: int = 12
    beam: int = 4
    phase: int = 4
    angle: int = 3
    line: int = 28
    armijo: float = 1.e-5


def bisection(A,B,P):
    """Find an upper root bracket using ||(A + nu I)^-1 B|| <= ||B||/nu."""
    lam,U = A
    y = herm(U)@B
    weights = power(y).sum(2)
    def usage(nu):
        return (weights/(lam+nu[:,None])**2).sum(1)
    lo = np.zeros(len(B))
    active = usage(lo)>P
    hi = np.where(active,norm(B)*(1.+1.e-10)/np.sqrt(P),0.)
    for _ in range(56):
        mid = (lo+hi)/2.
        inside = usage(mid)<=P
        hi = np.where(inside,mid,hi)
        lo = np.where(inside,lo,mid)
    need((usage(hi)<=P*(1.+1.e-11)).all()and
         (usage(hi)[active]>=P*(1.-1.e-8)).all(),'bisection bracket')
    return U@(y/(lam+hi[:,None])[:,:,None])


def beams(x,w,f,beta,profile):
    u = x.metrics(w,f,beta=beta)['utility']
    for _ in range(profile.beam):
        (a,U),C,g,L=quadratic(x,f,w,1./beta)
        rhs=C+apply(L,w)-g
        new=bisection((a+L[:,None],U),rhs,x.watts)
        score=x.metrics(new,f,beta=beta)
        ok=(score['utility']>=u)&(score['overlap']>1.e-14)
        w=choose(ok,new,w)
        u=np.where(ok,score['utility'],u)
    return w,u


def line_search(x,w,p,r,base,beta,link,d,g,seed,profile,angular):
    count=np.zeros(x.size,int)
    active=norm(g)>1.e-9
    z=r.copy() if angular else p.copy()
    val=base.copy()
    for _ in range(profile.line):
        idx=np.flatnonzero(active)
        if not len(idx):
            break
        rate=seed[idx]
        if angular:
            trial=np.clip(r[idx]+apply(rate,d[idx]),-x.limits,x.limits)
            trial_link=x.subset(idx).channels(trial)
            f=x.field(trial_link,p[idx])
            visible=stable(x,trial_link)
            slope=inner(g[idx],trial-r[idx])
        else:
            trial=p[idx]*(1.+1j*apply(rate,d[idx]))
            trial/=abs(trial)
            H,C,G,_=link
            f=H[idx]+(C[idx]*trial[:,None,:])@G[idx]
            visible=True
            slope=rate*inner(g[idx],d[idx])
        score=x.metrics(w[idx],f,beta=beta[idx])
        take=(visible&(slope>0.)&(score['overlap']>1.e-14)&
              (score['utility']>=base[idx]+profile.armijo*slope))
        count[idx]+=1
        keep=idx[take]
        z[keep]=trial[take]
        val[keep]=score['utility'][take]
        active[keep]=False
        seed[active]*=.5
    return z,val,count,active


def move(x,w,p,r,beta,profile,angular):
    """Standard circle transport for theta, projected ascent in the box for r."""
    link=x.channels(r)
    seed=np.full(x.size,.02 if angular else .5)
    trials=np.zeros(x.size,int)
    failures=trials.copy()
    old=None
    for _ in range(profile.angle if angular else profile.phase):
        val=x.metrics(w,x.field(link,p),True,beta=beta)
        phase,angles=x.derivative(link,p,val['gf'],angular)
        if angular:
            g=projected(r,angles,x.limits)
            d=g
            if old is not None:
                seed=secant(r-old[0],angles-old[1],seed,1.)
            old=(r,angles)
            step=np.minimum(seed,.4/np.maximum(abs(d).max(1),1.e-14))
        else:
            g=(p.conj()*phase).imag
            d=g
            if old is not None:
                prev,u,v=old
                carry=(p*prev.conj()).real
                y=g-carry*u
                s=inner(g,y)/np.maximum(1.e-22,inner(u,u))
                proposal=g+apply(s,carry*v)
                d=choose((inner(proposal,g)>.1*inner(g,g))&
                         (norm(proposal)<=10.*norm(g)),proposal,g)
                seed=secant(np.angle(p*prev.conj()),y,seed,10.)
            old=(p,g,d)
            step=np.minimum(seed,2./np.maximum(abs(d).max(1),1.e-12))
        z,u,counts,miss=line_search(x,w,p,r,val['utility'],beta,link,d,g,step,profile,angular)
        trials+=counts
        failures+=miss
        if angular:
            r=z
            link=x.channels(r)
        else:
            p=z
    return z,u,trials,failures


def solve(number,ids=range(1,101),profile=Budget()):
    """Return fixed-iteration states and the score at each subproblem boundary."""
    need(min(profile.cycles,profile.beam,profile.phase,profile.angle)>0,'inner block budget')
    x=layout()[0][number].active(ids)
    w,p,r=ordinary(x)
    steps=[]
    failures=np.zeros((x.size,2),int)
    tests=failures.copy()
    for cycle in range(profile.cycles):
        f=x.field(x.channels(r),p)
        base=x.metrics(w,f)
        need(np.min(base['inv'])>0.,'positive initial scale')
        beta=1./base['inv']
        w,wb=beams(x,w,f,beta,profile)
        pb=wb
        if x.enabled:
            p,pb,t,h=move(x,w,p,r,beta,profile,False)
            tests[:,0]+=t
            failures[:,0]+=h
        rb=pb
        if x.limits.any():
            r,rb,t,h=move(x,w,p,r,beta,profile,True)
            tests[:,1]+=t
            failures[:,1]+=h
        f=x.field(x.channels(r),p)
        end=x.metrics(w,f)
        step=np.stack([base['utility'],wb,pb,rb,end['utility']])
        need(np.isfinite(step).all()and np.diff(step,axis=0).min()>=-1.e-8,'four-block ascent')
        need(np.max(norm(w))<=np.sqrt(x.watts)+1.e-10,'pass power')
        steps.append(step)
    before=x.diagnostics(w,p,r)
    w=full_power(x,w)
    after=x.diagnostics(w,p,r)
    need((before['utility']<=after['utility']+1.e-8).all(),'full-power envelope')
    need(max(np.max(after[k])for k in ('power_error','modulus','box'))<1.e-9 and
         before['overlap'].min()>0. and after['overlap'].min()>0.,'physical end')
    return dict(state=(w,p,r),history=np.array(steps),failure=failures,tests=tests,
                before=before,after=after)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('id',type=int,choices=range(len(layout()[0])))
    p.add_argument('--seeds',type=int,nargs='+')
    p.add_argument('--cycles',type=int,default=12)
    z=p.parse_args()
    out=solve(z.id,z.seeds or range(1,101),Budget(cycles=z.cycles))
    print('Columns: start, W, phases, orientations, new scale')
    print(out['history'].mean(2))
    print('Average raw power and utility at full power',out['before']['power'].mean(),
          out['after']['utility'].mean())
