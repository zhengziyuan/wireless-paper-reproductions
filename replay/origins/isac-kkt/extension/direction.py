"""Rebuild a Newton correction without an absolute utility-gain cutoff."""
import math
import numpy as np
from gather import GRAZING, FLOOR, need, mask, RESIDUALS, physical, TOL
from second_order import N, local, retract, measures
from newton_phase import spectral
from horizon import CUT, orientation, model as visibility
from design import prepare_w
from overlap import ACTIVE, terms, correction

TIE = 1.e-9
POLISH_CAP = 38


def worst(d):
    return max(d[k] for k in RESIDUALS)


def derivatives(x,state):
    z = local(x,0,*state)
    check = physical(x,state)
    observed = np.array([check[k] for k in RESIDUALS])
    delta = max(abs(measures(x,z,state[2])-observed)/np.maximum(1.,observed))
    need(delta<1.e-7 and abs(check['utility']-z['value'])<1.e-7,'physical gradients')
    h,H,fit = terms(x,state,z)
    return z,h,H,fit,float(delta)


def model(x,state,z,h,H,fit,face,freeze=False):
    """Curved power-sphere step, optionally tangent to a weak return level."""
    n = z['dimension']
    a = n+int(x.enabled)*N
    scale = np.ones_like(z['g'])
    scale[n:a] = 3.
    scale[a:] = .18
    use = np.ones(len(scale),bool)
    price = fit['multiplier'] if face else 0.
    lag = z['tangent'] + price*h
    pose = state[2][z['free']]
    limit = x.limits[z['free']]
    use[a:] = ~(((pose>=limit)&(lag[a:]>=0.))|((pose<=-limit)&(lag[a:]<=0.)))
    if freeze:
        use[a:] = False
    tangent = np.flatnonzero(use)
    d = scale[use]
    B = (z['H']+price*H)[np.ix_(tangent,tangent)] * d[:,None]*d[None,:]
    g = z['tangent'][use]*d
    if face:
        normal = h[use]*d
        # h includes a beam radial component. The physical norm constraint
        # removes it before the additional level-set projection.
        from second_order import encode
        v = encode(state[0])/np.linalg.norm(state[0])
        normal[:n] -= (normal[:n]@v)*v
        size = np.linalg.norm(normal)
        if size<1.e-20:
            return
        normal /= size
        g -= (normal@g)*normal
        B -= np.outer(normal,normal@B)
        B -= np.outer(B@normal,normal)
    B = .5*(B+B.T)
    eig,Q = np.linalg.eigh(B)
    # Weak eigenvalues include beam phase symmetries. A truncated inverse
    # on the negative spectrum corrects the resolved stationarity equations.
    cut = 1.e-12*max(1.,max(abs(eig)))
    strong = eig < -cut
    if strong.any():
        newton = Q[:,strong]@((Q[:,strong].T@g)/(-eig[strong]))
    else:
        newton = np.zeros_like(g)
    def expand(v):
        step = np.zeros_like(scale)
        step[use] = v*d
        step[a:] = np.clip(pose+step[a:],-limit,limit)-pose
        return step
    length = np.linalg.norm(newton)
    if length>0.:
        newton *= min(1.,(.14 if face else .24)/length)
        for ratio in (1.,.875,.75,.5,.25,.0625):
            yield expand(ratio*newton),'level' if face else 'root'
    # Positive curvature can persist on a branch with a large residual.
    # A finite trust step gives it a chance before the next local model.
    if np.linalg.norm(g)>1.e-4 and eig[-1]>cut:
        trust,_ = spectral(B,g)
        for radius in (.08,.02,.005):
            yield expand(trust(radius)),'level_trust' if face else 'trust'
    if g@g>0.:
        v = g/np.linalg.norm(g)
        d1 = min(.025,np.linalg.norm(g)/max(1.e-9,-v@B@v))
        for ratio in (1.,.25):
            yield expand(v*(d1*ratio)),'level_gradient' if face else 'gradient'


def values(x,states,work):
    need(states,'positive proposal batch')
    w,t,r = [np.stack(q) for q in zip(*states,strict=True)]
    y = x.subset(np.zeros(len(states),int))
    cache = y.channels(r)
    metrics = y.metrics(w,y.field(cache,t))
    mask_ok = np.min(abs(mask(cache)),axis=1) > GRAZING
    good = (metrics['overlap']>FLOOR)&(metrics['inv']>0.)&mask_ok
    work['trials'] += len(states)
    work['screened'] += int((~good).sum())
    return np.where(good,metrics['utility'],-np.inf),metrics


def score(x,state,initial):
    q = physical(x,state)
    if q['minimum_cosine']<=GRAZING or q['utility']<initial['utility']-TIE:
        return None
    return q


def refine(x,initial,work):
    """Test feasibility on the true fields. Defer tiny comparisons to a
    separate higher-precision end check. Intermediate ties may reduce the
    ordinary residual without changing the reported binary64 utility.
    """
    current = initial
    d = physical(x,current)
    path = []
    why = 'cap'
    for _ in range(POLISH_CAP):
        if worst(d)<=TOL:
            why='residual'
            break
        z,h,H,fit,_ = derivatives(x,current)
        work['models'] += 1
        face = z['overlap']<ACTIVE and fit['multiplier']>0.
        trials = []
        steps = []
        for on in ([True,False] if face else [False]):
            for move,name in model(x,current,z,h,H,fit,on):
                if np.linalg.norm(move)<5.e-17:
                    continue
                state = retract(x,*current,move,z['free'])
                if on:
                    restored = correction(x,state,h,z,move,work)
                    if restored is not None:
                        trials.append(restored)
                        steps.append(name)
                else:
                    trials.append(state)
                    steps.append(name)
        if z['grazing']<=CUT and z['free'].any() and not face:
            # A positive yet small cosine can block a full unconstrained
            # step. Search along the current side, and at fixed attitude.
            edge = orientation(x,z,current[2])
            if edge[-1]['binding']:
                family,_ = visibility(x,z,edge,spectral)
                for radius in (.06,.015,.00375,.0009375):
                    move,_,_ = family(radius)
                    if np.linalg.norm(move)>1.e-16:
                        trials.append(retract(x,*current,move,z['free']))
                        steps.append('visibility')
            for move,name in model(x,current,z,h,H,fit,False,True):
                trials.append(retract(x,*current,move,z['free']))
                steps.append('fixed_'+name)
        why = 'stalled'
        if not trials:
            break
        scores,_ = values(x,trials,work)
        old = d['utility']
        peak = float(max(scores))
        if peak<old-TIE:
            break
        choices = []
        for j in np.argsort(-scores,kind='stable'):
            if scores[j]<max(old,peak)-TIE:
                break
            q = score(x,trials[j],d)
            if q is None:
                continue
            if q['utility']-old>TIE or worst(q)<.98*worst(d):
                choices.append((j,q))
        if not choices:
            break
        if peak>old+TIE:
            j,q = max(choices,key=lambda item:item[1]['utility'])
        else:
            j,q = min(choices,key=lambda item:worst(item[1]))
        state = trials[j]
        path.append([steps[j],q['utility'],worst(q),q['overlap']])
        current,d = state,q
        why = 'cap'
    if worst(d)<=TOL:
        why = 'residual'
    return current,d,dict(reason=why,path=path)


def redirects(x,state,work,count):
    """Finite reorientation proposals. Prefer genuinely visible targets here."""
    w,t,r = state
    views = [np.zeros_like(r)]
    target = x.bs.u[0,2*x.k:-2][x.desired>0.]
    for k in (0,3):
        if x.limits[k]==0.:
            continue
        for ray in target:
            a = math.atan2(-ray[1],ray[2])
            b = math.asin(ray[0])
            for fraction in (.35,.7,1.):
                y = r.copy()
                y[k:k+2] = y[k:k+2]*(1.-fraction)+np.array([a,b])*fraction
                views.append(y)
        for j in (k,k+1):
            for s in (-1.,1.):
                for step in (.1,.3,.65,1.2):
                    y = r.copy()
                    y[j] += s*step
                    views.append(y)
    turns = np.clip(np.stack(views),-x.limits,x.limits)
    angles = np.unique(turns,axis=0)
    many = x.subset(np.zeros(len(angles),int))
    passive = np.broadcast_to(t,(len(angles),len(t)))
    field = many.field(many.channels(angles),passive)
    warm = prepare_w(many,field)
    batch = [(w,t,y) for y in angles] + [(u,t,y) for u,y in zip(warm,angles,strict=True)]
    u,m = values(x,batch,work)
    choices = []
    for i in np.argsort(-u,kind='stable'):
        if not np.isfinite(u[i]) or m['overlap'][i] < 1.e-4:
            continue
        if any(np.linalg.norm(batch[i][2]-other[2])<.32 for other in choices):
            continue
        choices.append(batch[i])
        if len(choices)==count:
            break
    return choices
def fraction(i,base):
    """One coordinate of an unscrambled radical-inverse sequence."""
    a,b=0.,1.
    while i:
        i,r=divmod(i,base)
        b/=base
        a+=r*b
    return a


def additional(x,state,earlier,work,count):
    """Look farther than a single-axis change. All designs face the same U."""
    w,t,r=state
    # A deterministic set on the mechanical box, including partial changes
    # of only the BS or the reflecting array. Keep the first menu intact.
    grid=np.array([[2.*fraction(i,j)-1. for j in (2,3,5,7,11,13)]
                   for i in range(1,97)])*x.limits
    samples=[grid,.4*grid+.6*r]
    if x.limits[0] and x.limits[3]:
        for k in (0,3):
            other=grid[:48].copy()
            other[:,k:k+3]=r[k:k+3]
            samples.append(other)
    views=np.unique(np.clip(np.vstack(samples),-x.limits,x.limits),axis=0)
    many=x.subset(np.zeros(len(views),int))
    passive=np.broadcast_to(t,(len(views),len(t)))
    field=many.field(many.channels(views),passive)
    warm=prepare_w(many,field)
    batch=[(w,t,y) for y in views]+[(u,t,y) for u,y in zip(warm,views,strict=True)]
    values_u,m=values(x,batch,work)
    # Two alternatives rank broad views more favorably when rho is small.
    # Only this initial proposal order uses modified coefficients.
    nr=m['nmse']
    scores=(values_u, values_u-max(0.,15.-x.rho)*nr,values_u-max(0.,40.-x.rho)*nr)
    candidates=[]
    for j in range(count):
        for i in np.argsort(-scores[j%len(scores)],kind='stable'):
            if not np.isfinite(values_u[i]) or m['overlap'][i]<1.e-4:
                continue
            if any(np.linalg.norm(batch[i][2]-v[2])<.32 for v in earlier+candidates):
                continue
            candidates.append(batch[i])
            break
    return candidates
def closest(A,b):
    """Minimum norm feasible displacement in a two-dimensional half-plane set.

    Its projection is zero, lies on one line, or is the intersection of
    two independent active lines. All returned proposals are tested again
    with the original nonlinear visibility functions.
    """
    if max(b)<=0.:
        return np.zeros(2)
    norm = np.sum(A*A,axis=1)
    possible = norm>1.e-24
    if np.any((~possible)&(b>0.)):
        return None
    A,b,norm = A[possible],b[possible],norm[possible]
    single = A*(b/norm)[:,None]
    i,j = np.triu_indices(len(A),1)
    det = A[i,0]*A[j,1]-A[i,1]*A[j,0]
    valid = abs(det)>1.e-14
    i,j,det=i[valid],j[valid],det[valid]
    both = np.column_stack(((b[i]*A[j,1]-b[j]*A[i,1])/det,
                            (b[j]*A[i,0]-b[i]*A[j,0])/det))
    trial = np.vstack([single,both])
    trial = trial[np.linalg.norm(trial,axis=1)<.001]
    trial = trial[(A@trial.T>=b[:,None]-1.e-13).all(axis=0)]
    if not len(trial):
        return None
    return trial[np.argmin(np.linalg.norm(trial,axis=1))]


def enter_cell(x,state):
    """Find a nearby, numerically clear point with exactly the same signs."""
    from horizon import normal
    w,t,r=state
    start = mask(x.channels(r[None]))[0]
    if np.min(abs(start))<=1.e-14:
        # Never choose a side at a numerically uncertain sign.
        return None
    for goal in (4.e-7,2.e-7):
        y = r.copy()
        for j,part in ((0,x.bs),(3,x.ris)):
            if not x.limits[j]:
                continue
            U = part.u[0]
            a = y[j:j+3]
            wall = x.limits[j:j+2]
            side = np.sign(U@normal(a)[0])
            for _ in range(4):
                n,J,_,_ = normal(a)
                c = U@n
                if min(c*side)>GRAZING*1.2:
                    break
                eye = np.eye(2)
                A = np.vstack([(side[:,None]*U)@J[:,:2],eye,-eye])
                b = np.r_[goal-c*side,-wall-a[:2],a[:2]-wall]
                move = closest(A,b)
                if move is None:
                    break
                a[:2] = np.clip(a[:2]+move,-wall,wall)
        if np.linalg.norm(y-r)>.001:
            continue
        cache=x.channels(y[None])
        final=mask(cache)[0]
        if min(abs(final))<=GRAZING or not np.array_equal(final>0.,start>0.):
            continue
        metric=x.metrics(w[None],x.field(cache,t[None]))
        if metric['overlap'][0]>FLOOR and metric['inv'][0]>0.:
            return (w,t,y),float(np.linalg.norm(y-r))
    return None
