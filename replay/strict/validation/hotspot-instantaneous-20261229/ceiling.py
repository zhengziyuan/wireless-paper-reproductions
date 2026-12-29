"""Upper bounds for fixed-phase sum rates. No input from a reference curve."""
import numpy as np
from instant import need, POWER, TOL, TARGET


def dual_prices(G):
    """Construct nonnegative dual prices. Check all cones for every batch member."""
    n,k,m=G.shape
    price=np.zeros((n,k))
    goal=TARGET-TOL
    alpha=goal/(1+goal)
    H=G.conj().transpose(0,2,1)
    eye=np.eye(m)
    for j in range(24):
        S=eye+H@(G*price[:,:,None])
        L=np.linalg.solve(S,H)
        price=alpha/np.einsum('nkm,nmk->nk',G,L).real
    price*=1-1.e-6
    need(price.min()>0,'positive prices')
    S=eye+H@(G*price[:,:,None])
    floor=np.inf
    for j in range(k):
        D=S-(price[:,j]/alpha)[:,None,None]*(H[:,:,j:j+1]@G[:,j:j+1])
        floor=min(floor,np.linalg.eigvalsh(D).min())
    need(floor>1.e-10,'dual PSD margin')
    cap=POWER+TOL-price.sum(axis=1)
    return S,cap,float(floor),price


def protect(G):
    S,cap,floor,price=dual_prices(G)
    need(np.all(cap>0),'available power')
    return S,cap,floor,price


def fixed(C,S,cap):
    """Tangent majorant over all scalar powers in a sum-power dual uplink."""
    n,u,m=C.shape
    upperH=C.conj().transpose(0,2,1)
    L=np.linalg.solve(S,upperH)
    F=C@L
    F=(F+F.conj().transpose(0,2,1))/2
    p=cap[:,None]*np.full((n,u),1/u)
    eye=np.eye(u)
    for j in range(121):
        D=eye+F*p[:,None,:]
        g=np.diagonal(np.linalg.solve(D,F),axis1=1,axis2=2).real
        if j<120:
            p*=g
            p*=cap[:,None]/p.sum(axis=1,keepdims=True)
    # Evaluate the final tangent in transmit dimension independently.
    T=S+upperH@(p[:,:,None]*C)
    logdet=np.linalg.slogdet(T)[1]-np.linalg.slogdet(S)[1]
    slope=np.einsum('num,nmu->nu',C,np.linalg.solve(T,upperH)).real
    check=np.linalg.slogdet(D)[1]
    need(np.max(abs(slope-g))<1e-9 and np.max(abs(logdet-check))<1e-9,'tangent arithmetic')
    diff=cap*slope.max(axis=1)-(p*slope).sum(axis=1)
    need(np.min(p)>=0 and np.min(slope)>=0 and diff.min()>-1e-9,'dual power domain')
    return np.stack([logdet,np.maximum(0,diff)],axis=1)/np.log(2.),p


def links(cfg,starts):
    from rebuild import scene
    ratio=cfg['reported']['subsurface_element_count']/28000
    channels=[]
    for i,state in starts:
        need(len(channels)==i,'stream position')
        f,_=scene(cfg,state)
        c=np.einsum('umk,m->uk',f['cascade'],f['phi0'])/ratio
        channels.append((f['direct'],f['nhu'],c))
    return [np.stack(c)for c in zip(*channels,strict=True)]


def certify(cfg,starts):
    db=cfg['reported']['kappa_satellite_db']
    need(db in (12,20)and len(starts)==1000,'setting')
    D,G,A=links(cfg,starts)
    S,b,margin,price=protect(G)
    sizes=list(range(0,28001,4000))if db==12 else [0,28000]
    table=[];inputs=[]
    for size in sizes:
        bound,p=fixed(D+size/28000*A,S,b)
        table.append(bound);inputs.append(p)
    X=G.conj().transpose(0,2,1)
    need(np.max(abs(S-np.eye(16)-X@(price[:,:,None]*G)))<1e-11,'price transform')
    need(np.max(abs(price.sum(axis=1)+b-POWER-TOL))<1e-10,'power transform')
    packet=dict(d=D,g=G,a=A,price=price,p=np.stack(inputs,axis=1),sizes=sizes,
                limits=np.stack(table,axis=1))
    record=dict(sizes=sizes,minimum_eigenvalue=margin,minimum_available_power=float(b.min()),
                means=[float(v.sum(axis=1).mean())for v in table],
                gaps=[float(v[:,1].max())for v in table],limits=packet['limits'].tolist())
    return record,packet
