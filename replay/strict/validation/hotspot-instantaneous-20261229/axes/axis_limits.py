"""Channel-specific rate limits across the user and Rician axes of the chapter."""
import numpy as np
from instant import need
from sources_axis import series,axis
from ceiling import dual_prices,fixed
from instant import POWER,TOL,TARGET
from phase_ceiling import blocks,upper


def protected_upper(G,S):
    """A feasible protected-only beam set at the full nominal SINR."""
    H=G.conj().transpose(0,2,1)
    L=np.linalg.solve(S,H)
    L=L/np.linalg.norm(L,axis=1,keepdims=True)
    C=np.abs(G@L)**2
    gamma=TARGET+1.e-9
    diag=np.diagonal(C,axis1=1,axis2=2)
    D=(1+1/gamma)*diag[:,:,None]*np.eye(G.shape[1])-C
    v=np.linalg.solve(D,np.ones((*G.shape[:2],1)))[:,:,0]
    need(v.min()>0,'power allocation')
    W=L*np.sqrt(v[:,None,:])
    R=abs(G@W)**2
    num=np.diagonal(R,axis1=1,axis2=2)
    sinr=num/(1+R.sum(axis=2)-num)
    need(sinr.min()>TARGET and sinr.max()<TARGET+1e-7,'protected beams')
    return np.sum(abs(W)**2,axis=(1,2))


def bound_at(cfg,states,u,db):
    q=axis(cfg,u,db)
    starts=states['starts']
    n=len(starts)
    need(n==1000 and states['users']==u and db in series(u),'point and sample count')
    A,G=blocks(q,starts)
    S,b,lo,prices=dual_prices(G)
    lower=prices.sum(axis=1)
    feasible=protected_upper(G,S)
    need(np.max(lower-feasible)<-1.e-8,'protected power interval')
    good=feasible<POWER
    need(np.all((b<-1.e-6)==(~good)) and np.all(b[good]>0),'protected feasibility classification')
    ids=np.where(~good)[0].tolist()
    power=np.stack([lower,feasible],axis=1)
    if not good.any():
        return dict(users=u,db=db,count=n,minimum_psd=lo,minimum_power=float(b.min()),infeasible=ids,
                    protected=power.tolist(),means=None,subset=None,limits=[None]*n,max_correction=None),{}
    S,b,A=S[good],b[good],A[good]
    V=np.linalg.inv(np.linalg.cholesky(S).conj().transpose(0,2,1))
    need(np.max(abs(V.conj().transpose(0,2,1)@S@V-np.eye(16)))<1.e-10,'power transform')
    from rebuild import scene
    x=np.stack([scene(q,s)[0]['phi0']for _,s in starts])[good]
    need(np.max(abs(abs(x)-1))<1.e-11,'shared RIS')
    direct=A[:,:,0]
    random=direct+np.einsum('nt,nutm->num',x,A[:,:,1:])
    limits=[];powers=[]
    for H in (direct,random):
        z,p=fixed(H,S,b)
        limits.append(z);powers.append(p)
    allphase,choice,scores=upper(A,V,b)
    need(np.min(allphase-limits[1][:,0])>=-1e-8,'fixed inputs under arbitrary bound')
    tab=np.stack([v.sum(axis=1)for v in limits]+[allphase],axis=1)
    filtered=tab.mean(axis=0).tolist()
    entries=[None]*n
    for i,row in zip(np.where(good)[0],tab.tolist(),strict=True):
        entries[i]=row
    result=dict(users=u,db=db,count=n,minimum_psd=lo,minimum_power=float(POWER+TOL-max(lower)),
                infeasible=ids,protected=power.tolist(),means=None if ids else filtered,subset=filtered,limits=entries,
                max_correction=[float(np.max(t[:,1])) for t in limits])
    proof=dict(A=A,G=G[good],nu=prices[good],phi=x,p=np.stack(powers,axis=1),q=choice,ref=tab)
    return result,proof
