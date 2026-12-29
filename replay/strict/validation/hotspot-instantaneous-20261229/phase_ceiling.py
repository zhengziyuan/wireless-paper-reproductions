"""A sum-rate ceiling simultaneous over all unit-modulus phase vectors."""
import numpy as np
from instant import need
from rebuild import scene
from ceiling import protect


def blocks(cfg,starts):
    factor=cfg['reported']['subsurface_element_count']/28000
    channels=[]
    for i,state in starts:
        need(len(channels)==i,'cursor')
        f,_=scene(cfg,state)
        channels.append((np.concatenate((f['direct'][:,None,:],f['cascade']/factor),axis=1),f['nhu']))
    return [np.stack(z)for z in zip(*channels,strict=True)]


def upper(A,Z,b):
    """Z is a basis for the whitened feed coordinates."""
    n,u,k,m=A.shape
    W=A@Z[:,None]
    F=W.reshape(n,u*k,m)
    lam,V=np.linalg.eigh(F.conj().transpose(0,2,1)@F/u)
    W=W@V[:,None]
    # Any positive diagonal defines a global tangent. Try several scales
    # chosen only from the input channel, and retain the tightest bound.
    coherent=np.max(np.sum(np.abs(W[:,:,:,-1]),axis=-1)**2,axis=1)
    Y=W.conj().transpose(0,1,3,2)
    results=[]
    for s in (1.,2.,4.,8.):
        q=s*np.maximum(lam,0)
        q[:,-1]=coherent
        t=1/(1+b[:,None]*q)
        X=W*np.sqrt(t[:,None,None,:])
        G=(W*t[:,None,None,:])@Y
        diagonal=np.abs(G).sum(axis=3)
        need(diagonal.min()>0,'positive diagonal')
        # The maximum diagonal scaling is evaluated in sixteen dimensions.
        Q=X.conj().transpose(0,1,3,2)@(X/diagonal[:,:,:,None])
        eig=np.linalg.eigvalsh(.5*(Q+Q.conj().transpose(0,1,3,2)))[:,:,-1]
        need(eig.max()<1+1e-9 and eig.min()>0,'scaling')
        leverage=((eig+1.e-10)*diagonal.sum(axis=2)).max(axis=1)
        val=(np.sum(t-1-np.log(t),axis=1)+b*leverage)/np.log(2)
        results.append(val)
    limits=np.stack(results,axis=1)
    return limits.min(axis=1),np.argmin(limits,axis=1),limits


def compute(cfg,starts):
    A,G=blocks(cfg,starts)
    S,b,floor,price=protect(G)
    L=np.linalg.cholesky(S)
    Z=np.linalg.inv(L.conj().transpose(0,2,1))
    need(np.max(abs(Z.conj().transpose(0,2,1)@S@Z-np.eye(16)))<1e-10,'whitening')
    db=cfg['reported']['kappa_satellite_db']
    sizes=list(range(4000,28001,4000))if db==12 else [28000]
    vals=[];choices=[]
    for count in sizes:
        C=A.copy()
        C[:,:,1:,:]*=count/28000
        v,opt,_=upper(C,Z,b)
        vals.append(v);choices.append(opt)
    return dict(sizes=sizes,means=[float(v.mean())for v in vals],limits=np.stack(vals,axis=1).tolist(),
                choices=np.stack(choices,axis=1).tolist(),minimum_eigenvalue=floor)
