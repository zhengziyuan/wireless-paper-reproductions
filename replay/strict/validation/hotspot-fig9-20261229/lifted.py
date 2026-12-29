"""Solve the unchanged 26 by 26 lifted log-SDP and certify it on the full cone.

The search uses low-rank proposals. No proposal is accepted on the basis of its
rank, iteration count, local optimality, or the convergence flag of a search.
Acceptance requires a primal check and a tangent upper bound on the entire SDP.
"""
import numpy as np
from scipy.optimize import minimize, root
from rebuild import norm

LN=np.log(2.)
GAP=1e-7


def affine(direct,cascade,w,a,noise):
    n=cascade.shape[1]+1
    c=np.zeros(len(a))
    B=np.zeros((len(a),n,n),complex)
    for u,z in enumerate(a):
        Z=np.vstack([cascade[u],direct[u]])@w
        c[u]=1+2*(z.conjugate()*Z[-1,u]).real-abs(z)**2*noise
        other=np.delete(Z,u,axis=1)
        block=-abs(z)**2*(other@other.conj().T)
        block[:-1,-1]+=z.conjugate()*Z[:-1,u]
        block[-1,:-1]+=z*Z[:-1,u].conj()
        B[u]=(block+block.conj().T)*.5
    return c,B


def value(c,B,V):
    terms=c+np.einsum('ijk,kj->i',B,V).real
    if not np.all(np.isfinite(terms)) or terms.min()<=0:
        raise ValueError('log domain')
    grad=np.einsum('i,ijk->jk',1/(LN*terms),B)
    return float(np.log2(terms).sum()),grad


def normalized(X):
    return X/np.linalg.norm(X,axis=1,keepdims=True)


def certificate(c,B,X):
    n=len(X)
    V=X@X.conj().T
    f,D=value(c,B,V)
    # For any PSD correlation T, the tangent upper bound is
    # F(V) + <D,T-V>. Any y with diag(y)-D PSD bounds <D,T> by sum(y).
    y=np.diag(D@V).real
    S=np.diag(y)-D
    eigen,Q=np.linalg.eigh(S)
    # Factor a PSD comparison matrix and dominate the remaining Hermitian
    # residual by its Frobenius norm. Add a conservative floating-point margin.
    L=Q*np.sqrt(np.maximum(eigen,0))
    shift=np.linalg.norm(S-L@L.conj().T,'fro')+1e-11*(1+np.linalg.norm(S,'fro'))
    upper=float(f+np.sum(y+shift)-np.trace(D@V).real)
    diag=norm(np.diagonal(V)-1)
    lo=float(np.linalg.eigvalsh(V)[0])
    margin=float(np.linalg.eigvalsh(np.diag(y+shift)-D)[0])
    if not (diag<1e-11 and lo>=-1e-11 and 0<=upper-f and margin>=-1e-12):
        raise ValueError('primal or dual infeasible')
    report=dict(objective=f,upper=upper,gap=upper-f,dual=(y+shift).tolist(),
                rank_columns=X.shape[1],diag_error=diag,eigen_min=lo,dual_min=margin)
    return V,report,Q[:,0]


def propose(c,B,X):
    shape=X.shape
    def func(p):
        z=p.view(np.complex128).reshape(shape)
        scale=np.linalg.norm(z,axis=1,keepdims=True)
        unit=z/scale
        try:
            f,D=value(c,B,unit@unit.conj().T)
        except ValueError:
            return 1e100,np.zeros_like(p)
        G=D@unit
        G=-2*(G-unit*np.sum((unit.conj()*G).real,axis=1,keepdims=True))/scale
        return -f,np.ascontiguousarray(G).view(float).ravel()
    result=minimize(func,np.ascontiguousarray(X).view(float).ravel(),jac=True,method='L-BFGS-B',
        options=dict(ftol=1e-15,gtol=1e-13,maxiter=500,maxls=40))
    candidate=normalized(result.x.view(complex).reshape(shape))
    if shape[1]==1:
        # Refine the tangent equations. The constant last phase fixes the gauge.
        def unit(phi):
            return np.exp(1j*np.r_[phi,0.])[:,None]
        def eq(phi):
            z=unit(phi)
            _,D=value(c,B,z@z.conj().T)
            return (z.conj()*(D@z))[:-1,0].imag
        x0=np.angle(candidate[:-1,0]/candidate[-1,0])
        refined=root(eq,x0,method='hybr',options={'xtol':1e-11,'maxfev':500})
        trial=unit(refined.x)
        if value(c,B,trial@trial.conj().T)[0]>=value(c,B,candidate@candidate.conj().T)[0]-1e-12:
            candidate=trial
    return candidate,int(result.nit)


def solve(c,B,initial):
    X=np.r_[initial.conj(),1.+0j][:,None]
    path=[]
    for size in range(1,len(X)+1):
        X,steps=propose(c,B,X)
        V,report,direction=certificate(c,B,X)
        path.append([size,steps,report['gap']])
        if report['gap']<=GAP:
            report['search']=path
            return V,report
        X=normalized(np.column_stack((X,.05*direction)))
    raise ValueError('missing full-cone bound '+str(path))


def surrogate(direct,cascade,w,a,noise,phi):
    """Vectorized original nonlinear expression, with no lifted coefficients."""
    T=np.atleast_2d(phi)
    H=direct[None]+np.einsum('rm,umn->run',T,cascade)
    y=H@w
    i=np.arange(len(a))
    signal=y[:,i,i].copy()
    y[:,i,i]=0.
    d=1+2*(a.conj()*signal).real-abs(a)**2*(np.sum(abs(y)**2,axis=2)+noise)
    valid=np.all(d>0,axis=1)
    scores=np.full(len(T),-np.inf)
    scores[valid]=np.log2(d[valid]).sum(axis=1)
    return scores


def randomized(V,normal,direct,cascade,w,a,noise,phi,report):
    val,U=np.linalg.eigh(V)
    factor=(U*np.sqrt(np.maximum(val,0)))@U.conj().T
    samples=factor@normal
    if samples.shape!=(26,1000) or np.min(abs(samples))<1e-14:
        raise ValueError('Gaussian projection domain')
    trial=(samples[:-1]/samples[-1]).conj().T
    all_phi=np.vstack([phi,trial/abs(trial)])
    scores=surrogate(direct,cascade,w,a,noise,all_phi)
    j=int(np.argmax(scores))
    if not np.isfinite(scores[0]) or scores[j]>report['upper']+1e-7 or scores[j]>report['objective']+1e-5:
        raise ValueError('Gaussian or incumbent bound')
    report.update(candidates=len(trial),outside_log_domain=int(sum(~np.isfinite(scores))),
                  incumbent=float(scores[0]),rounded=float(scores[j]),selected=j,
                  unit_modulus=norm(abs(all_phi)-1),root_error=norm(factor@factor-V))
    if report['unit_modulus']>1e-11 or report['root_error']>1e-10:
        raise ValueError('unit norm or root check')
    return all_phi[j].copy()
