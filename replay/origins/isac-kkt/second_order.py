"""Exact local derivatives of the received field and profiled ISAC utility.

The visibility mask is locally fixed. At a grazing ray we differentiate
the active piece only. The solver verifies *every* trial on the physical
model, including changes of visibility, before committing the step.
"""
import math
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parent
PRIMARY=ROOT.parent/'isac'
sys.path.insert(0,str(PRIMARY))
from channels import need,rotation,NOISE,N
from model import LN2,K0,TINY


# Rotation generators in the convention R = Rx Ry Rz.
GEN=np.array([[[0,0,0],[0,0,-1],[0,1,0]],
              [[0,0,1],[0,0,0],[-1,0,0]],
              [[0,-1,0],[1,0,0],[0,0,0]]],dtype=float)
UPPER=np.triu_indices(3)
EYE=np.eye(3)


def rotations(a):
    # Adjacent products are evaluated in physical order. For i<=j,
    # d² R / (da_i da_j) = L_i L_j R, where L_i uses the prefix
    # of rotations to the left of coordinate i.
    R=rotation(a[None])[0]
    Rx=rotation((a*EYE[0])[None])[0]
    L=np.stack((GEN[0],Rx@GEN[1]@Rx.T,R@GEN[2]@R.T))
    d=L@R
    dd=L[UPPER[0]]@d[UPPER[1]]
    return R,d,dd


def aperture(A,i,a,active):
    """First and packed symmetric second derivatives of all steering columns."""
    dirs=A.u[i]
    if active:
        R,d,dd=rotations(a)
        comp=dirs@np.concatenate((R[None],d,dd))
    else:
        comp=dirs@rotation(a[None])
    z=comp[:,:,2]
    phase=A.pos@comp.transpose(0,2,1)
    phase[0]+=A.offset[i]
    phase*=K0
    expw=np.exp(1j*phase[0])*A.peak
    on=z[0]>0.
    if A.b:
        ampl=np.where(on,z[0],0.)
    else:
        ampl=np.ones(len(on))if A.unmasked else on
    val=expw*ampl
    if active:
        k=phase[1:4];kx=phase[4:]
        g=1j*k*val
        h=(1j*kx-k[UPPER[0]]*k[UPPER[1]])*val
        if A.b:
            ds=(z[1:4]*on)[:,None,:]
            g+=expw*ds
            h+=expw*((z[4:]*on)[:,None,:]+
                    1j*(k[UPPER[0]]*ds[UPPER[1]]+k[UPPER[1]]*ds[UPPER[0]]))
        packet=np.concatenate((val[None],g,h))
    else:
        packet=val[None]
    k=A.k
    taps=packet[:,:,:2*k]*A.taps[i]
    users=taps.reshape(len(packet),len(A.pos),k,2).sum(3)
    return np.concatenate((users,packet[:,:,2*k:-2]),axis=2),packet[:,:,-2:],z[0]


def contract(G,B):
    """Real Frobenius product against the final two dimensions."""
    return (B.reshape(-1,G.size)@G.conj().ravel()).real.reshape(B.shape[:-2])


def field(x,i,p,r,fix_angles=False):
    """F, derivatives of F and a function for contraction of its Hessian."""
    active=(x.limits>0.)&(~np.full(6,fix_angles))
    bs=bool(active[0])
    ris=bool(active[3])
    need(np.all(active[:3]==bs)and np.all(active[3:]==ris),'axis decisions')
    H,B,z=aperture(x.bs,i,r[:3],bs)
    m,l=H.shape[1:]
    n=N if x.enabled else 0
    nb,nr=3*int(bs),3*int(ris)
    t=n+nb+nr
    ib=slice(n,n+nb)
    ir=slice(n+nb,t)
    df=np.zeros((t,m,l),complex)
    f=H[0].copy()
    zmin=float(np.min(abs(z)))
    if bs:df[ib]=H[1:4]
    if x.enabled:
        A,D,q=aperture(x.ris,i,r[3:],ris)
        zmin=min(zmin,float(np.min(abs(q))))
        U=B*x.cross[i]                         # BS, path
        V=D.conj().swapaxes(-1,-2)              # path, passive cell
        W=A*p[None,:,None]                     # passive cell, direction
        L=U[0]@V[0]
        f+=L@W[0]
        df[:n]=(1j*L.T)[:,:,None]*W[0,:,None,:]
        C=V[0]@W[0]
        if bs:
            df[ib]+=U[1:4]@C
        if ris:
            Cr=V[1:4]@W[0]+V[0]@W[1:4]
            df[ir]=U[0]@Cr

    def second(G):
        J=np.zeros((t,t))
        if bs:
            hb=H[4:]
            if n:
                hb=hb+U[4:]@C
                z=contract(G,1j*((U[1:4]@V[0]).transpose(0,2,1)[:,:,:,None]*W[0,:,None,:]))
                J[ib,:n]=z;J[:n,ib]=z.T
            j=J[ib,ib]
            j[UPPER]=contract(G,hb)
            j[UPPER[::-1]]=j[UPPER]
        if ris:
            a,b=UPPER
            R=V[4:]@W[0]+V[0]@W[4:]+V[1+a]@W[1+b]+V[1+b]@W[1+a]
            j=J[ir,ir]
            j[UPPER]=contract(G,U[0]@R)
            j[UPPER[::-1]]=j[UPPER]
            if bs:
                h=contract(G,U[1:4,None]@Cr[None])
                J[ib,ir]=h;J[ir,ib]=h.T
            z=contract(G,1j*((U[0]@V[1:4]).transpose(0,2,1)[:,:,:,None]*W[0,:,None,:]+
                            L.T[None,:,:,None]*W[1:4,:,None,:]))
            J[ir,:n]=z;J[:n,ir]=z.T
        if n:
            J[np.arange(n),np.arange(n)]=contract(G,1j*df[:n])
        return J

    return f,df,second,zmin,active


def encode(a):
    """Use one pair of real coordinate vectors per digital stream."""
    v=a.swapaxes(-1,-2)
    return np.concatenate((v.real,v.imag),axis=-1).reshape(*a.shape[:-2],-1)


def beam(q,m):
    v=q.reshape(-1,2*m)
    return (v[:,:m]+1j*v[:,m:]).T


def embed(X):
    a,b=X.real,X.imag
    return np.concatenate((np.concatenate((a,-b),axis=-1),
                           np.concatenate((b,a),axis=-1)),axis=-2)


def local(x,i,w,p,r,fix_angles=False):
    """Return Euclidean derivatives, and the tangent model on the power sphere."""
    f,D,second,grazing,active=field(x,i,p,r,fix_angles)
    m,b=w.shape
    k=x.k
    ti=len(D)
    n=2*w.size
    order=n+ti
    root=math.sqrt(x.watts)
    y=f.conj().T@w
    dy=D.conj().transpose(0,2,1)@w
    mag=abs(y)**2
    j=np.arange(k)
    a=mag[:k].copy()
    target=a[j,j].copy()
    a[j,j]=0.
    other=NOISE+a.sum(1)
    total=other+target
    profile=mag[k:].sum(1)
    A=profile@x.desired
    B=profile@profile
    need(B>TINY and A>1.e-14,'nondegenerate profile')
    inv=A/B
    error=x.desired-inv*profile
    loss=(error@error)/x.energy
    rate=np.log1p(target/other).sum()/LN2
    val=rate-x.rho*loss
    q=np.empty_like(mag)
    q[:k]=(-target/total/other/LN2)[:,None]
    q[j,j]=1./(total*LN2)
    q[k:]=(2*x.rho*inv/x.energy)*error[:,None]
    Z=2*q*y
    gw=f@Z
    gf=w@Z.conj().T
    g=np.r_[encode(gw)*root,contract(gf,D)]
    # Hessian terms for fixed weights: digital blocks, the bilinear
    # digital/field interaction, phase and attitude curvature.
    h=np.zeros((order,order))
    block=embed(((f[None]*q.T[:,None,:])@f.conj().T)*(2*x.watts))
    diag=np.arange(b)
    h[:n,:n].reshape(b,2*m,b,2*m)[diag,:,diag,:]=block
    if ti:
        dZ=2*q*dy
        rows=encode((D@Z+f@dZ)*root)
        h[n:,:n]=rows
        h[:n,n:]=rows.T
        h[n:,n:]=second(gf)+(dZ.reshape(ti,-1)@dy.conj().reshape(ti,-1).T).real
    # Jacobian of the k total powers, k interfering powers and L
    # illumination powers. Work with powers here, not complex voltages.
    t=(2*root)*f.T[:,:,None]*y[:,None,:]
    left=encode(t)
    scalar=2*(dy*y.conj()).real
    right=scalar.sum(axis=2).T
    others=left[:k].copy().reshape(k,b,2*m)
    others[j,j,:]=0.
    gate=right[:k]-scalar[:,j,j].T
    J=np.hstack((left,right))
    T=J[:k]/total[:,None]
    I=np.hstack((others.reshape(k,n),gate))/other[:,None]
    h+=(I.T@I-T.T@T)/LN2
    S=J[k:]
    row=(x.desired-2*inv*profile)@S
    h+=(2*x.rho/x.energy)*(np.outer(row,row)/B-inv**2*(S.T@S))
    h=(h+h.T)*.5
    # On unit-radius W/sqrt(P) subtract the sphere multiplier. Project
    # both arguments to remove the radial coordinate.
    v=encode(w)/root
    multiplier=v@g[:n]
    pure=g.copy()
    pure[:n]-=multiplier*v
    restrict=h.copy()
    restrict[np.arange(n),np.arange(n)]-=multiplier
    restrict[:n]-=np.outer(v,v@restrict[:n])
    restrict[:,:n]-=np.outer(restrict[:,:n]@v,v)
    restricted=(restrict+restrict.T)*.5
    return dict(value=val,rate=rate,nmse=loss,inv=inv,overlap=A,
                g=g,h=h,tangent=pure,H=restricted,radial=multiplier,
                dimension=n,free=active,grazing=grazing)


def retract(x,w,p,r,delta,free,unit=True,box=True):
    n=2*w.size
    q=beam(delta[:n],x.m)*math.sqrt(x.watts)+w
    if unit:q*=math.sqrt(x.watts)/np.linalg.norm(q)
    t=p*np.exp(1j*delta[n:n+N])if x.enabled else p
    y=r.copy()
    y[free]+=delta[n+N*int(x.enabled):]
    if box:np.clip(y,-x.limits,x.limits,out=y)
    return q,t,y


def measures(x,o,r):
    """Physical residuals in the units of the independent first-order audit."""
    n=o['dimension']
    a=n+N*int(x.enabled)
    norm=o['tangent'].copy()
    v=norm[a:]
    lim=x.limits[o['free']]
    location=r[o['free']]
    lock=((location>=lim)&(v>0.))|((location<=-lim)&(v<0.))
    v[lock]=0.
    return np.array([math.hypot(np.linalg.norm(norm[:n]),min(0.,o['radial'])),
                     np.linalg.norm(norm[n:a])/math.sqrt(N),np.linalg.norm(v)])

