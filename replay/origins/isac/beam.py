"""Power-constrained complex QT/MM beam step, batched over independent seeds."""
import numpy as np
from channels import need, power, herm, NOISE
from model import LN2, inner, norm, apply, choose


def ldt(x,f,w,conjugated=False):
    """Expand the communication lower bound as -<W,QW> + 2<B,W> + const."""
    k = x.k
    h = f[:,:,:k]
    y = herm(h)@w
    idx = np.arange(k)
    a = y[:,idx,idx]
    sig = power(a)
    off = power(y)
    off[:,idx,idx] = 0.
    inter = off.sum(2)+NOISE
    t = inter+sig
    # eta = a/T.  ck * eta = a/(log(2) I).  Q remains PSD.
    factors = sig/(LN2*t*inter)
    Q = (h*factors[:,None,:])@herm(h)
    linear = np.zeros_like(w)
    linear[:,:,:k] = h*((a.conj() if conjugated else a)/(LN2*inter))[:,None,:]
    return Q,linear


def sensing(x,f,w,inv):
    """Gradient of the weighted loss and global upper curvature L||dW||^2."""
    s = f[:,:,x.k:]
    z = herm(s)@w
    p = power(z).sum(2)
    e = p*inv[:,None]-x.desired
    a = (2.*x.rho/x.energy*inv)[:,None]
    half = s@((a*e)[:,:,None]*z)
    c = power(s).sum(1)
    cap = (a*(3.*x.watts*c*inv[:,None]+x.desired)*c).sum(1)
    return half,cap


def trust_region(eig,b,shift,watts):
    """Solve (Q + (L + nu) I) W = b using a secular equation in the eigenbasis.

    1/||W(nu)|| is increasing and concave when b is nonzero. A Newton
    iterate starting at nu=0 approaches a positive root from below.
    """
    values,U = eig
    proj = herm(U)@b
    weight = power(proj).sum(2)
    d = values+shift[:,None]
    need(np.all(d>0),'positive shifted spectrum')
    shift_dual = np.zeros(len(b))
    for _ in range(40):
        denom = d+shift_dual[:,None]
        power_at = weight/denom**2
        used = power_at.sum(1)
        over = np.sqrt(used/watts)-1.
        if np.max(over)<5.e-13:
            break
        slope = (power_at/denom).sum(1)
        shift_dual += np.maximum(over,0.)*used/np.maximum(slope,1.e-200)
    else:
        raise ArithmeticError('secular equation')
    step = U@(proj/denom[:,:,None])
    need(np.all(used<=watts*(1.+2.e-12)) and
         np.all((shift_dual==0.)|(used>=watts*(1.-2.e-11))),'complementarity')
    return step,shift_dual


def quadratic(x,f,w,inv,conjugated=False):
    q,b = ldt(x,f,w,conjugated)
    g,limit = sensing(x,f,w,inv)
    eig,U = np.linalg.eigh(.5*(q+herm(q)))
    need(np.min(eig)>-1.e-8,'QT spectrum')
    return (np.maximum(eig,0.),U),b,g,np.maximum(limit,1.e-9)


def candidate(x,eig,b,g,w,L,sign=1.):
    rhs = b+sign*(apply(L,w)-g)
    new,dual = trust_region(eig,rhs,L,x.watts)
    return new,dual,rhs


def update(x,f,w,last=None,*,fallback=None):
    """Try local curvature and require the actual MM inequality at the trial."""
    base = x.metrics(w,f)
    inv = base['inv']
    need((inv>0.).all(),'finite scale before beam update')
    eig,b,g,cap = quadratic(x,f,w,inv)
    L = np.maximum(cap/48. if last is None else np.minimum(cap,last*.65),1.e-8)
    trials = np.zeros(len(w),int)
    active = np.ones(len(w),bool)
    for j in range(18):
        trial,_,_ = candidate(x,eig,b,g,w,L)
        delta = trial-w
        loss = x.rho*(x.metrics(trial,f,beta=1./inv)['nmse']-base['nmse'])
        bound = 2.*inner(g,delta)+L*inner(delta,delta)
        ok = loss<=bound+1.e-12*max(1.,x.rho)
        trials += active
        active &= ~ok
        if not active.any():
            break
        # A very small previous scale can require more than 17 multipliers
        # of four before the global upper model is actually reached. Test
        # that model explicitly once. Keep the same loss acceptance test.
        if j==16:
            if fallback is not None:
                for i in np.flatnonzero(active):
                    fallback.append(dict(seed=int(x.seed[i]),last=float(L[i]),global_bound=float(cap[i]),
                        excess=float(loss[i]-bound[i]),inv=float(inv[i])))
            L=np.where(active,cap,L)
        else:
            L = np.where(active,np.minimum(cap,4.*L),L)
    else:
        bad=np.flatnonzero(active)
        raise ArithmeticError('global curvature failed at '+str(
            [(int(x.seed[i]),float(cap[i]),float(loss[i]-bound[i]))for i in bad]))
    # Rescaling preserves the profiled NMSE. Every numerator and every
    # interference term grows proportionally, with receiver noise fixed.
    candidate_norm = norm(trial)
    v = apply(np.sqrt(x.watts)/np.maximum(candidate_norm,1.e-20),trial)
    y = x.metrics(v,f)
    take = ((y['utility']>=base['utility'])&(candidate_norm>1.e-15)&
            (y['overlap']>1.e-14))
    return choose(take,v,w),L,trials
