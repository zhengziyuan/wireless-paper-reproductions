"""One shared phase vector in every user's field.

Construct and verify a diagonal upper bound on a Hermitian quadratic form.
The search used to propose a diagonal can stop at any iteration.
"""
import numpy as np
from price_limit import (H, diag, herm, need, dot, norm_sq, LOG2, ROUND_UP,
                         single_link, FEEDS)


def diagonal_bound(Q, iterations):
    """Scaled diagonal majorizer with a unit-diagonal Gram matrix proposal."""
    n = Q.shape[-1]
    Y = np.eye(n)
    for _ in range(iterations):
        R = Q@Y
        d = np.linalg.norm(R,axis=-1)
        need(np.min(d)>0., "positive rows")
        Y = R/d[...,None]
    inv = 1./np.sqrt(d)
    L = herm(Q*(inv[:,:,None]*inv[:,None,:]))
    e = np.linalg.eigvalsh(L)[:,-1]
    delta = d*(e+2.e-9)[:,None]
    # Independent full matrix test, in the original coordinates.
    np.linalg.cholesky(np.eye(n)*delta[:,:,None]-Q)
    return delta,Y@H(Y)


def projected_phase(Q, iterations=80):
    """A feasible proposal for the single-user lower bound only."""
    _,V = np.linalg.eigh(Q)
    x = np.exp(1j*np.angle(V[:,:,-1:]))
    for _ in range(iterations):
        x = np.exp(1j*np.angle(Q@x))
    return x[:,0,:]*x[:,1:,0].conj()


def lift(Q):
    """A scalar shift preserves the ordering on unit-modulus vectors."""
    low = np.linalg.eigvalsh(Q)[:,0]
    shift = np.maximum(0.,-low)
    return herm(Q+np.eye(Q.shape[1])*shift[:,None,None]),shift


def coefficients(v,tau,rho,c,touch):
    """Affine minorant of the sum of two convex power penalties."""
    q = 1.-tau
    t = rho[:,None]
    point = t*touch
    r = 1.-point
    need(np.min(q)>0. and np.min(r)>0., "positive tangent denominators")
    # D_i = (v_i/q_i) * rho*l_i / (1-rho*l_i)
    slope = (v/q)*t/(r*r)
    extra = (v/q)*(point/r)**2
    # Z_i = tau_i * rho*l_i^2 / (q_i + tau_i*rho*l_i)
    f = tau*point
    z = c[:,None]*f/(q+f)**2
    slope += z*(2*q+f)
    extra += z*q*touch
    return slope,extra.sum(axis=1)


def coupled_limit(Z,D,v,b,split,hmax,hint):
    """Joint protected-user feedback via an inverse-price matrix.

    Only the verified nonnegative multipliers and scalar t matter.
    The first feasible proposal helps choose multiplier scales.
    """
    Y = H(D)*np.sqrt(v)[:,None,:]
    G = herm(H(Y)@Y)
    A = -norm_sq(G)
    j = np.arange(G.shape[1])
    A[:,j,j] += diag(G).real
    need(A.sum(axis=2).min()>0., "positive comparison row sums")
    rho = split/(1.+split)
    remain = np.maximum(b-split/hmax,b*1.e-6)
    C = G+np.eye(len(j))*(v/remain[:,None])[:,:,None]
    best = np.full(len(b),np.inf)
    picks = np.empty_like(Z[:,:,0].real)
    costs = np.empty_like(v)
    slopes = np.empty_like(b)
    choice = np.empty((len(b),Z.shape[1],Z.shape[1]),complex)
    for exponent in (0.,1.,2.):
        target = v*(hint/v)**exponent
        lam = np.linalg.solve(A,target[:,:,None])[:,:,0]
        alpha = (A@lam[:,:,None])[:,:,0]/v
        need(min(alpha.min(),lam.min())>0.,"positive feedback multiplier")
        budget = b+dot(v,(np.sqrt(alpha)-1.)**2)
        L = herm((Y*(rho[:,None]*lam)[:,None,:])@H(Y))
        base = np.eye(FEEDS)*budget[:,None,None]-L
        LY = L@Y
        for scale in (.03,.23,.48,.73,.96):
            t = scale*budget
            F = LY+.5*(t-budget)[:,None,None]*Y
            S = herm(H(Y)@LY+t[:,None,None]*C)
            V = np.linalg.solve(np.linalg.cholesky(S),H(F))
            T = herm(base+H(V)@V)
            M = herm(Z@T@H(Z))
            shifted,offset = lift(M)
            delta,_ = diagonal_bound(shifted,32)
            delta -= offset[:,None]
            np.linalg.cholesky(np.eye(Z.shape[1])*delta[:,:,None]-M)
            bound = np.maximum(split,delta.sum(axis=1))
            change = bound<best
            best[change],picks[change] = bound[change],delta[change]
            costs[change],slopes[change] = lam[change],t[change]
            choice[change] = shifted[change]
    return best,dict(multiplier=costs,quadratic=slopes,coupled=picks),choice


def single_phase(g,A,v,b,R,random_upper):
    """A conditional upper bound with protected and hotspot penalties."""
    D = g@R
    gain = norm_sq(D).sum(axis=2)
    tau = gain*v
    Z = A@R
    Q = herm(Z@H(Z))
    W = Z@H(D)/np.sqrt(gain)[:,None,:]
    # H=h S^{-1} h^H has this bound for every surface phase.
    hdelta,Y = diagonal_bound(Q,64)
    hmax = hdelta.sum(axis=1)
    # An initial lower witness and a threshold for the conditional split.
    start = 1.-np.exp(-LOG2*random_upper)
    penalty = start[:,None]*v/(1.-tau)
    base = herm(Q*b[:,None,None]-(W*penalty[:,None,:])@H(W))
    phase = projected_phase(lift(base)[0])
    h = A[:,:1]+phase[:,None,:]@A[:,1:]
    floor,cap,power,slack = single_link(g,h,v)
    split = np.expm1(LOG2*np.maximum(floor,random_upper))
    rho = split/(1.+split)
    c = split/hmax
    best = np.full(len(b),np.inf)
    saved = np.empty_like(hdelta)
    anchor = np.empty_like(v)
    choice = np.empty_like(base)
    for index in range(5):
        # Infer a tangent from the preceding unit-diagonal Gram matrix.
        num = np.einsum('nmk,nmk->nk',W.conj(),Y@W).real
        denom = np.einsum('nmj,njm->n',Y,Q).real
        need(denom.min()>0., "positive aggregate")
        point = np.clip(num/denom[:,None],0.,1.)
        if index==0:
            point[:] = 0.
        slope,offset = coefficients(v,tau,rho,c,point)
        T = herm(Q*(b+offset)[:,None,None]-(W*slope[:,None,:])@H(W))
        F,shift = lift(T)
        delta,U = diagonal_bound(F,40)
        delta -= shift[:,None]
        # Recheck after subtracting the scalar shift.
        np.linalg.cholesky(np.eye(Q.shape[1])*delta[:,:,None]-T)
        limit = np.maximum(split,delta.sum(axis=1))
        keep = limit<best
        best[keep],saved[keep] = limit[keep],delta[keep]
        anchor[keep],choice[keep] = point[keep],F[keep]
        Y = .5*(Y+U)
    coupled,certificate,other = coupled_limit(Z,D,v,b,split,hmax,power)
    local = np.log1p(best)/LOG2+ROUND_UP
    joint = np.log1p(coupled)/LOG2+ROUND_UP
    bound = np.minimum(local,joint)
    # Try both diagonal proposals while keeping only one primal witness.
    for candidate in (choice,other):
        second = projected_phase(candidate)
        h = A[:,:1]+second[:,None,:]@A[:,1:]
        lo,hi,p,q = single_link(g,h,v)
        use = lo>floor
        for old,new in [(phase,second),(floor,lo),(cap,hi),(power,p),(slack,q)]:
            old[use] = new[use]
    need(np.min(bound-floor)>0., "all-phase single bound")
    state = dict(phase=phase,qphase=power,split=split,hdelta=hdelta,
                 touch=anchor,delta=saved,**certificate)
    return floor,bound,state,cap-floor,slack,local,joint


def partition(a):
    """Bound max sum ln(1+a_i*s_i^2) on the nonnegative unit simplex.

    The same scalar slope applies to every stream. For a given slope the
    one-variable maxima occur at an endpoint or the larger stationary root.
    """
    n,u = a.shape
    lo = np.zeros((n,1))
    hi = np.full((n,1),2.*u)
    for _ in range(25):
        t = .5*(hi+lo)
        p = np.minimum(1.,(1.+np.sqrt(np.maximum(1.-t*t/a,0.)))/t)
        y = np.where(a>=t*t,np.log1p(a*p*p)-t*p,-np.inf)
        q = np.log1p(a)-t
        value = np.maximum(0.,np.maximum(y,q))
        mass = np.where(value>0.,np.where(y>=q,p,1.),0.).sum(axis=1,keepdims=True)
        lo,hi = np.where(mass>1.,t,lo),np.where(mass>1.,hi,t)
    return t[:,0]+value.sum(axis=1),t[:,0]


def shape(D,b,identity=False):
    """Choose user weights and a receive-coordinate contraction T=I-LL^H.

    D_i are Gram matrices from a proposed correlation of the phase vector.
    This balancing step is only a heuristic. It does not supply a bound
    until the diagonal and spectral tests below.
    """
    n,u = D.shape[:2]
    trace = diag(D).real.sum(axis=2)
    need(trace.min()>0., "visible user")
    w = 1./trace
    if identity:
        return w,np.zeros((n,FEEDS,u-1),complex)
    for _ in range(3):
        w = w/(w.mean(axis=1,keepdims=True))
        K = herm((D*w[:,:,None,None]).sum(axis=1))
        values,V = np.linalg.eigh(K)
        e = values[:,::-1]
        # Minimize the trace divided by the geometric mean of the
        # smallest u eigenvalues of T, with an added noise floor.
        tail = np.cumsum(e[:,::-1],axis=1)[:,::-1][:,:u]
        water = ((tail+(u*u/b)[:,None])/np.arange(u,0,-1)).min(axis=1)
        t = np.minimum(1.,water[:,None]/np.maximum(e[:,:u-1],1.e-30))
        need(t.min()>1.e-10, "conditioning of receive contraction")
        L = V[:,:,::-1][:,:,:u-1]*np.sqrt(1.-t)[:,None,:]
        loss = np.einsum('nmj,numj->nu',L.conj(),D@L[:,None]).real
        w = 1./np.maximum(trace-loss,trace*1.e-10)
    return w,L


def candidate(A,b,X,identity):
    """A valid bound for every choice of the shared unit phases."""
    u = A.shape[1]
    D = H(A)@(X[:,None]@A)
    w,L = shape(D,b,identity)
    w = w/w.mean(axis=1,keepdims=True)
    T = herm(np.eye(FEEDS)-L@H(L))
    penalty = -2.*np.log(diag(np.linalg.cholesky(T)).real).sum(axis=1)
    # The pooled quadratic retains all cross terms for each surface
    # vector. The same phase vector appears in every row of the channel.
    Q = herm((((A@T[:,None])*w[:,:,None,None])@H(A)).sum(axis=1))
    delta,correlation = diagonal_bound(Q,14)
    mass = b*delta.sum(axis=1)
    cost,slope = partition(mass[:,None]/w)
    bound = (penalty+cost)/LOG2 + ROUND_UP
    need(np.isfinite(bound).all() and np.min(w)>0. and np.min(bound)>0.,
         "finite shared bound")
    return bound,dict(L=L,weights=w,delta=delta,slope=slope),correlation


def multi_phase(A,b,rounds=4):
    """Take the best of valid, independently checkable upper bounds."""
    n,u,r,m = A.shape
    need(u>=2 and m==FEEDS and rounds>=2,"multiuser dimensions")
    X = np.broadcast_to(np.eye(r),(n,r,r))
    best,proof,_ = candidate(A,b,X,True)
    initial = best.copy()
    which = np.zeros(n,int)
    for index in range(1,rounds):
        proposed,state,Y = candidate(A,b,X,False)
        better = proposed<best
        which[better] = index
        best[better] = proposed[better]
        for k,v in state.items():
            proof[k][better] = v[better]
        X = .5*(X+Y)
    return best,proof,which,initial

