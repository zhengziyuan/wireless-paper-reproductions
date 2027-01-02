"""Local steps along a visibility boundary of a rotated antenna.

Visibility is set by u . (R e3) and depends only on the first two Euler
coordinates. At a nearby boundary form a supplementary model that keeps
the current side visible or invisible. This does not replace the ordinary
unrestricted step or the reported physical residual.
"""
from math import cos,sin
import numpy as np
from scipy.optimize import nnls
from second_order import N

CUT=2.e-6
I=np.eye(3)


def normal(a):
    c,d=cos(a[0]),sin(a[0])
    u,v=cos(a[1]),sin(a[1])
    n=np.array([v,-d*u,c*u])
    J=np.array([[0.,u,0.],[-c*u,d*v,0.],[-d*u,-c*v,0.]])
    xx=np.array([0.,d*u,-c*u])
    xy=np.array([0.,c*v,d*v])
    return n,J,xx,xy


def generators(U,a,limit,g):
    """Least-squares multipliers of outward box and near-horizon normals."""
    n,J,xx,xy=normal(a)
    val=U@n
    near=np.abs(val)<=CUT
    # Outward points out of the current branch. Nonnegative multipliers
    # describe its normal cone along with the active Euler box faces.
    rows=-np.where(val[near,None]>0.,1.,-1.)*U[near]
    walls=np.flatnonzero(abs(a)>=limit)
    faces=I[walls]*np.sign(a[walls,None])
    m=len(rows)
    A=np.vstack((rows@J,faces))
    h=np.zeros((3,3))
    if len(A):
        try:
            lam,err=nnls(A.T,g,maxiter=max(40,20*len(A)))
        except (RuntimeError,np.linalg.LinAlgError):
            # A failed projection does not certify anything.
            lam=np.zeros(len(A))
            err=np.linalg.norm(g)
    else:
        lam=np.empty(0)
        err=np.linalg.norm(g)
    live=lam>1.e-10
    comb=lam[:m]@rows
    h[0,0]=comb@xx
    h[0,1]=h[1,0]=comb@xy
    h[1,1]=-comb@n
    active=rows[live[:m]]
    pinned=walls[live[m:]]
    A=A[live]
    P=I-np.linalg.pinv(A,rcond=1.e-10)@A if len(A)else I
    # With two binding normal coordinates the remaining change is in
    # roll. With one, retract the new attitude onto that level curve.
    def restore(d):
        y=a+d
        if len(active):
            if np.linalg.norm(P[:2],ord=np.inf)<=1.e-9:
                y[:2]=a[:2]
            else:
                for _ in range(6):
                    y[pinned]=a[pinned]
                    b,B,_,_=normal(y)
                    dif=active@(b-n)
                    if np.max(abs(dif))<=2.e-15:break
                    jac=active@B
                    jac[:,pinned]=0.
                    step=np.linalg.pinv(jac,rcond=1.e-10)@dif
                    if np.linalg.norm(step)>.25:break
                    y-=step
        y[pinned]=a[pinned]
        return np.clip(y,-limit,limit)-a
    return P,h,restore,dict(rows=int(m),binding=len(active),residual=float(err),
        reaction=float(np.linalg.norm(comb)),slack=float(lam[:m]@abs(val[near])))


def orientation(x,z,r):
    """Block diagonal tangent projection and Lagrangian curvature."""
    free=z['free']
    idx=z['dimension']+N*int(x.enabled)
    gradient=z['tangent'][idx:]
    m=len(gradient)
    P=np.eye(m);H=np.zeros((m,m))
    ops=[];items=[]
    for j,part in [(0,x.bs),(3,x.ris)]:
        if not free[j]:continue
        a=slice(j,j+3)
        t=int(free[:j].sum())
        k=slice(t,t+3)
        U=part.u[0]
        block,h,go,item=generators(U,r[a],x.limits[a],gradient[k])
        P[k,k]=block;H[k,k]=h
        ops.append((k,go))
        items.append(item)
    def retract(v):
        d=np.empty_like(v)
        for k,fun in ops:d[k]=fun(v[k])
        return d
    meta=dict(binding=sum(s['binding']for s in items),
        horizon=float(np.linalg.norm([s['residual']for s in items])),
        reaction=sum(s['reaction']for s in items),
        slack=sum(s['slack']for s in items))
    return P,H,retract,meta


def model(x,z,boundary,solver):
    P,H,restore,details=boundary
    n=z['dimension']
    a=n+N*int(x.enabled)
    g=z['tangent']
    dg=g.copy();dg[a:]=P@g[a:]
    T=z['H'].copy()
    T[a:,a:]-=H
    T[a:]=P@T[a:]
    T[:,a:]=T[:,a:]@P
    scale=np.ones(len(g))
    scale[n:a]=3.
    scale[a:]=.18
    G=dg*scale
    trust,eig=solver(.5*(T+T.T)*scale*scale[:,None],G)
    def propose(radius,steep=False):
        v=G*(radius/max(1.e-24,np.linalg.norm(G))) if steep else trust(radius)
        q=scale*v
        q[a:]=restore(P@q[a:])
        return q,float((g+.5*z['H']@q)@q),float(np.linalg.norm(q/scale))
    return propose,eig
