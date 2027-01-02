"""Power-only admission test for paired instantaneous-channel experiments."""
from channel import config,link,TOTAL
from instant_solver import (
    operating_point,base_power,adj,directions,mv,scale,diag,need,np
)


def settings():
    return [(p,i)for p,xx in (
        ('4a',range(1,7)),('4b',range(1,7)),('7',(10,20)),
        ('8a',range(9)),('8b',range(8)),('9',range(1,8)))for i in xx]


def validate(H,q,k):
    """Return feasible indices and upper/lower bounds for the required power.

    The upper bound is from a downlink with every other protected beam
    interfering. For the lower bound use t q, t < 1. Its k dual slacks are
    rank-one removals from I + H* diag(t q) H. All hotspot dual prices are 0.
    """
    P,TARGET=operating_point()
    D=H[:,:k];p=q[:,:k]
    V,R=directions(D,p)
    U=V/np.sqrt(scale(V).sum(axis=1))[:,None,:]
    F=scale(D@U)
    M=np.eye(k)*diag(F)[:,:,None]*(1.+TARGET)-TARGET*F
    b=np.linalg.solve(M,np.full((*p.shape,1),TARGET))[...,0]
    need(np.min(b)>0.,'primal powers')
    beam=U*np.sqrt(b)[:,None,:]
    T=scale(D@beam)
    sinr=diag(T)/(1.+(T*(1.-np.eye(k))).sum(axis=2))
    upper=scale(beam).sum(axis=(1,2))
    t=(1.-1.e-6)*p
    _,R=directions(D,t)
    slack=1.-(1.+1./TARGET)*t*diag(R).real
    lower=t.sum(axis=1)
    err=np.max(abs(sinr-TARGET))
    need(np.min(slack)>0 and err<1.e-8 and np.all(lower<=upper+1.e-10),'admission bounds')
    idx=np.flatnonzero(upper<P-1.e-7)
    fail=np.flatnonzero(lower>P+1.e-7)
    need(len(idx)+len(fail)==len(H),'ambiguous admission')
    return idx,dict(admitted=len(idx),excluded=fail.tolist(),
        min_upper=float(upper.min()),max_upper=float(upper.max()),
        least_excluded_lower=float(lower[fail].min())if len(fail)else None,
        min_dual_slack=float(slack.min()),max_sinr_error=float(err),
        max_gap=float(np.max(upper-lower)))


def report(panel,index,n=TOTAL):
    cfg=config(panel,index)
    H=link(cfg,0,n)[0];k=16-cfg['user']
    p=base_power(H,k,True)
    return dict(panel=panel,index=index,**validate(H,p,k)[1])


def sweep():
    return [report(*item)for item in settings()]


if __name__=='__main__':
    for r in sweep():print(r)
