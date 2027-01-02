"""Outer bounds on AP max-min SINR for all phases and beamformers.

The archived AP powers, beams and reflected phases are NOT assumed
optimal. Their prices only initialize a search for valid upper witnesses.
See DERIVATION.zh.md for the matrix inequalities and hypotheses.
"""
from pathlib import Path
import sys
import math
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from audit_finish import (selected, overlay, collect, channels, AP, need)

# Dimensionless excess to cover floating point roundoff in reported bounds.
# The computation uses double precision, not interval arithmetic.
GUARD=1.e-7
INTERVALS=80


def material():
    cfgs,base,work=selected()
    merged,_,_=overlay(cfgs,base,collect(HERE.parent/'states'),work)
    return cfgs,{k:v['methods'][AP]for k,v in merged.items()}


def simplex(x):
    v=np.asarray(x,dtype=float)
    need(np.isfinite(v).all() and v.min()>=-1.e-12 and v.max()>0.,'price sign')
    v=np.maximum(v,0.)
    return v/np.sum(v)


def hermitian(H):
    return (H+np.swapaxes(H.conj(),-1,-2))*.5


def gram(x):
    return np.outer(x,x.conj())


def costs(ch,cfg,rho):
    """Resource mix whose paid amount cannot exceed one."""
    rho=simplex(rho)
    need(rho.shape==(1+ch.j,),'price vector')
    return (rho[0]*ch.psi/cfg.limit+
            rho[1:,None,None]*ch.identity/cfg.power)


def noise_floor(ch):
    # The radius lower bound uses the direct ray only.
    return 1.+ch.gv+np.maximum(0.,np.abs(ch.gd)-np.abs(ch.g).sum(-1))**2


def links(ch,j,i):
    return np.c_[ch.d[j,i],ch.J[j,i]]


def direct_floor(L):
    """Phase independent lower form on a single mean channel.

    For the direct projection a and all reflected projections b_r,
    |a|^2 <= (1+sum u) (|a+sum b|^2 + sum |b_r|^2/u_r).
    """
    r=np.linalg.norm(L,axis=0)
    if not r[0]>r[1:].sum():
        return np.zeros((L.shape[0],L.shape[0]),complex)
    weight=r[1:]/(r[0]-r[1:].sum())
    good=weight>0
    J=L[:,1:][:,good]/np.sqrt(weight[good])
    return hermitian(gram(L[:,0])/(1.+weight.sum())-J@J.conj().T)


def absolute_forms(ch,res,ratio):
    # Allocate a fraction of the direct lower form to the interference.
    B=ch.cov+noise_floor(ch)[None,:,None,None]*res[:,None]
    L=np.stack([[links(ch,j,i) for i in range(ch.u)]for j in range(ch.j)])
    A=np.stack([[direct_floor(v)for v in group]for group in L])
    return B,L,ratio*A


def raw(U,lam):
    """Uniform bound by an entrywise majorant in the unit phase vector."""
    B,L,H=U
    base=(lam[None,:,None,None]*(B+H)).sum(axis=1)
    M=hermitian(base[:,None]-lam[None,:,None,None]*H)
    try:
        S=np.linalg.solve(np.linalg.cholesky(M),L)
    except np.linalg.LinAlgError:
        # No positive definiteness claim is made for a failed price.
        return None
    Z=S.conj().swapaxes(-1,-2)@S
    return np.abs(Z).sum(axis=(-1,-2))


def normalized(ch,res,noise_share):
    """Channel means and a common per-user normalization for one spacecraft."""
    need(ch.j==1 and 0<=noise_share<1.,'single spacecraft, noise split')
    R=res[0]
    H=[];E=[];C=[];F=[];span=[];penalty=[]
    for i in range(ch.u):
        L=links(ch,0,i)
        proj=ch.d[0,i].conj()@L
        p=simplex(abs(proj))
        need(p.min()>0 and p[0]>.5,'dominant reference ray')
        ref=np.exp(-1j*np.angle(proj))
        h=L@ref
        e=(L*ref-h[:,None]*p)/np.sqrt(p)
        # t=|p^T (x/ref)|^2 is positive on the entire torus.
        span.append((2*p[0]-1.)**(-2)-1.)
        g=np.r_[ch.gd[i],ch.g[i]]
        g0=g@ref
        f=(g*ref-g0*p)/np.sqrt(p)
        eta0=1.+ch.gv[i]
        beta=noise_share*eta0
        floor=eta0+abs(g0)**2*(eta0-beta)/(eta0-beta+np.vdot(f,f).real)
        floor=max(floor,float(noise_floor(ch)[i]))
        c=ch.cov[0,i]+floor*R
        d=ch.cov[0,i]+beta*R
        v=np.linalg.solve(np.linalg.cholesky(hermitian(d)),e)
        eps=np.linalg.norm(v,ord=2)**2
        H.append(h);E.append(e);C.append(c);F.append(d);penalty.append(eps)
    return tuple(np.stack(a)for a in (H,E,C,F,span,penalty))


def split(U,lam,parts):
    """Bound every normalized displacement r on a closed interval.

    At each left endpoint use inverse monotonicity. The linear and
    quadratic displacement terms use the right endpoint norm. Diagonalize
    the pencil once per user, then evaluate all intervals in parallel.
    """
    H,E,C,F,span,eps=U
    cost=lam[:,None,None]*(H[:,:,None]*H[:,None,:].conj())/(1.+eps[:,None,None])
    base=(lam[:,None,None]*C+cost).sum(axis=0)
    M=hermitian(base-cost)
    L=np.linalg.cholesky(M)
    N=M.shape[-1]
    W=np.linalg.solve(L,np.broadcast_to(np.eye(N),L.shape))
    G=lam[:,None,None]*F
    l,U=np.linalg.eigh(hermitian(W@G@W.conj().swapaxes(-1,-2)))
    need(float(l.min())>0.,'positive definite pencil')
    W=U.conj().swapaxes(-1,-2)@W
    h=(W@H[:,:,None])[:,:,0]
    e=W@E
    radius=np.sqrt(span[:,None])*np.linspace(0.,1.,parts+1)[None,:]**2
    inv=1./(1.+radius[:,:-1,None]**2*l[:,None,:])
    rc=radius[:,1:]
    c=np.einsum('iks,is->ik',inv,np.abs(h)**2)
    b=(inv*h[:,None,:].conj())@e
    d=np.linalg.norm(b,axis=-1)
    # Frobenius norm bounds the largest eigenvalue of the error form.
    A=np.abs(e@e.conj().swapaxes(-1,-2))**2
    g=np.sqrt(np.sum(inv*(inv@A),axis=-1))
    values=c+rc*(2.*d+rc*g)
    return values.max(axis=1)[None,:]


def adjust(oracle,initial,iters):
    """Choose positive weights. Every accepted iterate gives an upper bound."""
    lam=simplex(np.maximum(initial,1.e-16))
    best=None
    for j in range(iters+1):
        score=oracle(lam)
        if score is None:break
        need(np.isfinite(score).all()and score.min()>0.,'positive, finite')
        cap=score.max(axis=0)
        value=float(np.max(lam*cap))
        if best is None or value<best[0]:
            best=(value,lam.copy(),j)
        if np.min(lam*cap)>=(1.-5.e-10)*value:break
        lam=simplex(1./cap)
    return best


def controls(cfg,sol):
    ch=channels(cfg)[0]
    z=np.exp(1j*np.asarray(sol['angles']))
    t=simplex(sol['t'])
    rho=simplex(sol['rho'])
    initial=simplex(t/ch.moments(z).offset)
    return ch,rho,initial



def paid_forms(ch,res,ratio):
    # Use candidate-specific weights t_k / eta_k. The resource contribution
    # adds to sum(t) R. All other users pay a lower bound on their costs.
    lower=noise_floor(ch)
    ambient=1.+ch.gv
    upper=ambient+(abs(ch.gd)+abs(ch.g).sum(-1))**2
    g=np.column_stack((ch.gd,ch.g))
    _,L,H=absolute_forms(ch,res,ratio)
    G=g[:,:,None].conj()*g[:,None,:]
    return (L,res,ch.cov/upper[None,:,None,None],H/upper[None,:,None,None],
            G,ambient,lower,upper)


def unit_bound(M,refine):
    """Upper bound for an indefinite form at all unit modulus vectors."""
    m=M.shape[-1]
    diag=np.diagonal(M,axis1=-2,axis2=-1)
    upper=np.sum(abs(M),axis=(-1,-2))+np.sum(diag.real-abs(diag),axis=-1)
    if refine:
        # Use a diagonal certificate on the reflecting block plus the
        # Schur complement for the direct ray.
        v=np.exp(1j*np.angle(M[:,:,:,0]))
        y=(v.conj()*(M@v[...,None])[...,0]).real
        Y=y[...,1:,None]*np.eye(m-1)-M[...,1:,1:]
        try:
            C=np.linalg.cholesky(Y)
        except np.linalg.LinAlgError:
            return upper
        t=np.linalg.solve(C,M[...,1:,0:1])
        z=diag[...,0].real+y[...,1:].sum(-1)+(abs(t[...,0])**2).sum(-1)
        upper=np.minimum(upper,z)
    return upper


def paid(T,lam,refine=True):
    L,res,V,H,G,ambient,lower,upper=T
    a=lam[None,:,None,None]
    R=lam.sum()*res+(a*(V+H)).sum(axis=1)
    D=hermitian(R[:,None]-a*H)
    try:
        W=np.linalg.solve(np.linalg.cholesky(D),L)
    except np.linalg.LinAlgError:return None
    A=hermitian(W.conj().swapaxes(-1,-2)@W)
    beta=unit_bound(A,False)/lower
    for j in range(5):
        T=hermitian(A-beta[:,:,None,None]*G)
        score=unit_bound(T,refine and j>=2)-beta*ambient
        beta=np.minimum(beta,beta+np.maximum(score/lower,score/upper))
    return beta


def oracle(ch,cfg,rho,rule,spec):
    C=costs(ch,cfg,rho)
    if rule=='scaled':
        data=normalized(ch,C,spec)
        return lambda l:split(data,l,INTERVALS)
    need(spec in (0.,1.),'weight on the direct-channel lower bound')
    if rule=='raw':
        data=absolute_forms(ch,C,spec)
        return lambda l:raw(data,l)
    need(rule=='paid','price rule')
    data=paid_forms(ch,C,spec)
    return lambda l:paid(data,l)


def upper(ch,cfg,row):
    fun=oracle(ch,cfg,row['rho'],row['rule'],row['parameter'])
    lam=simplex(row['lambda'])
    need(abs(sum(row['lambda'])-1.)<1.e-10 and abs(sum(row['rho'])-1.)<1.e-10,
         'normalized prices')
    values=fun(lam)
    need(values is not None and values.shape==(ch.j,6) and np.isfinite(values).all()
         and values.min()>0.,'finite positive prices')
    return float(np.max(values*lam))


def solve(key,cfg,sol):
    from resource import suggest
    ch,rho,initial=controls(cfg,sol)
    options=[]
    def insert(rule,param,resource,stamp,source,proxy=None):
        fun=oracle(ch,cfg,resource,rule,param)
        best=adjust(fun,stamp,24 if rule=='scaled' else 36)
        if best is None:return
        ub,v,index=best
        need(ub>=sol['value']-1.e-8,'upper must cover the achievable design')
        options.append(dict(rule=rule,parameter=param,rho=simplex(resource).tolist(),
             **{'lambda':v.tolist()},chosen=index,source=source,proxy=proxy,upper=ub))
    for rule in ('raw','paid'):
        stamp=initial if rule=='raw' else simplex(sol['t'])
        for param in (0.,1.):
            insert(rule,param,rho,stamp,'original')
        t=simplex(stamp*noise_floor(ch)) if rule=='raw' else stamp
        price,w,stats=suggest(ch,cfg,rho,t,rule)
        if rule=='raw':w=w/noise_floor(ch)
        insert(rule,1.,price,w,'auxiliary',dict(iterations=int(stats[0]),status=int(stats[1])))
    if cfg.single:
        for share in (0.,.25,.6):
            insert('scaled',share,rho,initial,'original')
    need(options,'at least one upper')
    best=min(options,key=lambda z:z['upper'])
    cap=upper(ch,cfg,best)
    need(abs(cap-best['upper'])<1.e-8,'repeatability')
    return dict(case=key,lower=(1.-GUARD)*float(sol['value']),
                upper=cap+GUARD*max(1.,cap),options=options,selected=options.index(best))
