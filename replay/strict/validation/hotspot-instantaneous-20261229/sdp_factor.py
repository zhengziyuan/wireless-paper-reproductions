"""Factor search for a full-cone log-SDP certificate.

X has unit-norm rows. The tangent-space Newton proposal uses the
Hessian on the product of spheres. A direction of negative dual slack
can add another column. No rank limit smaller than the matrix size is
assumed. Acceptance uses the primal and dual checks in lifted.py.
"""
import numpy as np
from lifted import value,normalized,certificate,LN,GAP


def real_rows(z):
    return np.concatenate((z.real,z.imag),axis=-1)


def tangent_basis(x):
    n,k=x.shape
    v=x.copy()
    v[:,0]+=np.where(x[:,0]<0.,-1.,1.)
    H=np.eye(k)-2*v[:,:,None]*v[:,None,:]/(v*v).sum(axis=1)[:,None,None]
    return H[:,:,1:]


def curvature(c,B,X):
    n,r=X.shape
    V=X@X.conj().T
    t=c+np.einsum('ijk,kj->i',B,V).real
    if min(t)<=0:
        raise ArithmeticError('infeasible base point')
    D=np.einsum('i,ijk->jk',1/(LN*t),B)
    D=.5*(D+D.conj().T)
    d=np.sum((X.conj()*(D@X)).real,axis=1)
    S=np.diag(d)-D
    Q=tangent_basis(real_rows(X))
    JQ=np.concatenate((-Q[:,r:],Q[:,:r]),axis=1)
    nt=n*(2*r-1)
    # This is minus the Riemannian Hessian of the concave function of V,
    # expressed in local real coordinates for the factor X.
    blocks=(S.real[:,None,:,None]*np.einsum('nia,mib->namb',Q,Q)
           +S.imag[:,None,:,None]*np.einsum('nia,mib->namb',Q,JQ))
    slopes=2*np.einsum('uni,nia->una',real_rows(B@X),Q).reshape(len(t),nt)/t[:,None]
    H=2*blocks.reshape(nt,nt)+(slopes.T@slopes)/LN
    g=slopes.sum(axis=0)/LN
    return g,.5*(H+H.T),Q,S


def step_matrix(Q,v):
    w=np.einsum('nia,na->ni',Q,v.reshape(len(Q),-1))
    r=w.shape[1]//2
    return w[:,:r]+1j*w[:,r:]


def update(c,B,X,old,delta,slope):
    scale=min(1.,.35/max(1.e-15,np.linalg.norm(delta,axis=1).max()))
    for _ in range(60):
        z=normalized(X+scale*delta)
        try:
            trial=value(c,B,z@z.conj().T)[0]
        except ValueError:
            scale*=.5
            continue
        if trial>=old+1e-4*scale*slope-2e-14*(1+abs(old)):
            return z
        scale*=.5
    raise ArithmeticError('no feasible Newton step')


def factor(c,B,phi):
    X=np.r_[phi.conj(),1.+0j][:,None]
    path=[]
    for rank in range(1,len(X)+1):
        for step in range(120):
            V,proof,negative=certificate(c,B,X)
            if proof['gap']<=GAP:
                path.append([rank,step,proof['gap']])
                proof.update(search=path,refinement='certified factor Newton')
                return V,proof
            g,H,Q,S=curvature(c,B,X)
            size=np.linalg.norm(g)
            if size<=1e-12:
                break
            e,U=np.linalg.eigh(H)
            shift=max(0.,-e[0])+max(1e-14*max(1.,e[-1]),min(1e-3,.01*size))
            v=U@((U.T@g)/np.maximum(e+shift,1e-16))
            slope=float(g@v)
            if not np.isfinite(slope) or slope<=0:
                raise ArithmeticError('non-ascent Newton step')
            X=update(c,B,X,proof['objective'],step_matrix(Q,v),slope)
        V,proof,negative=certificate(c,B,X)
        path.append([rank,step+1,proof['gap']])
        if proof['gap']<=GAP:
            proof.update(search=path,refinement='certified factor Newton')
            return V,proof
        if rank==len(X):
            break
        # The new column is orthogonal to all current columns in factor
        # coordinates. Its second-order gain is -v* S v.
        S=np.diag(np.diag(value(c,B,V)[1]@V).real)-value(c,B,V)[1]
        gain=float(-np.vdot(negative,S@negative).real)
        if gain<=0:
            raise ArithmeticError('missing negative slack direction')
        start=np.column_stack((X,np.zeros(len(X))))
        delta=np.zeros_like(start)
        delta[:,-1]=.3*negative
        X=update(c,B,start,proof['objective'],delta,0.)
    raise ArithmeticError('uncertified correlation SDP '+str(path))
