"""Meet a rate floor for every hotspot stream before dividing surplus power."""
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from channel import combine,need
from instant_solver import (directions,scale,diag,dot,mv,residuals,
                            operating_point,evaluate as free,LN2)
from transfer import limits,parameters,generate
from joint import joint

I=np.eye(16)
FLOORS=(.25,.5,1.,1.5)


def prepare(n):
    cfg=parameters('4b',6)
    need(operating_point()==(100.,10**.3),'physical 100 W and +3 dB')
    data,ids,admission=generate(cfg,n)
    need(np.array_equal(ids,np.arange(n)),'do not censor the sample')
    return data


def goals(u,floor):
    return np.r_[np.full(16-u,operating_point()[1]),np.full(u,np.expm1(floor*LN2))]


def system(V,R,q):
    # Unit-gain MMSE receivers. M_ij is the interference of j into i.
    d=diag(R).real
    a=q/d**2
    C=I-(1-I)*scale(R.swapaxes(1,2))*a[:,:,None]
    e=scale(V).sum(axis=1)*a
    return C,e,d


def start_zf(F,q):
    # With 16 linearly independent rows these prices meet q using ZF.
    # They may cost more than P. Refit the MMSE directions before deciding.
    return scale(np.linalg.inv(F)).sum(axis=1)*q


def settle(F,share,q,warm,minimum=False):
    n,u=share.shape
    P=0. if minimum else operating_point()[0]
    s=np.pad(share,((0,0),(16-u,0)))
    V,R=directions(F,warm)
    C,e,d=system(V,R,q)
    fallback=np.zeros(n,bool)
    for it in range(1,35):
        ab=np.linalg.solve(C,np.stack((e,s),axis=2))
        a,b=ab[:,:,0],ab[:,:,1]
        # An invalid warm receiver has no finite nonnegative power solution.
        # A ZF seed provides directions with feasible receiver inequalities.
        bad=(a.min(axis=1)<-1.e-11)|(b.min(axis=1)<-1.e-11)
        if bad.any():
            need(not fallback[bad].any(),'ZF restart')
            fallback[bad]=True
            vz,rz=directions(F[bad],start_zf(F[bad],q))
            cz,ez,_=system(vz,rz,q)
            ab[bad]=np.linalg.solve(cz,np.stack((ez,s[bad]),axis=2))
            need(ab[bad].min()>=-1.e-11,'finite ZF prices')
        # Negative surplus requires further minimum-power refinement.
        t=np.maximum(0.,(P-a.sum(axis=1))/b.sum(axis=1))
        p=a+t[:,None]*b
        V,R=directions(F,p)
        C,e,d=system(V,R,q)
        error=np.max(abs(p-q*(1/d-p)-t[:,None]*s)/(1+p))
        if error<2.e-12:break
    else:raise ArithmeticError('minimum-power iteration limit')
    need(np.isfinite(error) and p.min()>-1.e-10,'nonnegative prices')
    return p,t,V,R,C,d,s,it


def evaluator(floor):
    need(floor>=0. and np.isfinite(floor),'floor')

    def value(H,G,B,angles,share,protected,active_ris=True,warm=None):
        need(active_ris,'the panel is present')
        n,u=share.shape
        k=16-u
        F=combine(H,G,B,angles)
        q=goals(u,floor)
        p,t,V,R,C,d,s,it=settle(F,share,q,protected if warm is None else warm)
        f=p*d
        need(f.max()<1.,'finite SINR')
        rate=-np.log1p(-f[:,k:]).sum(axis=1)/LN2
        if warm is None:need(t.min()>0.,'initial phase cannot support this floor on every draw')
        rate[t<=0.]=-np.inf
        # Differentiate p_i = q_i (1/d_i - p_i) + t s_i and sum p_i = P.
        # J is the price derivative of the MMSE success fractions p_i d_i.
        J=I*d[:,:,None]-p[:,:,None]*scale(R)
        w=np.zeros_like(p)
        w[:,k:]=1./((1.-f[:,k:])*LN2)
        grad=mv(J.swapaxes(1,2),w)
        dual=np.linalg.solve(C.swapaxes(1,2),np.stack((grad,np.ones_like(p)),axis=2))
        v,c=dual[:,:,0],dual[:,:,1]
        lam=v-(dot(v,s)/dot(c,s))[:,None]*c
        gs=t[:,None]*lam[:,k:]
        # Differentiate the physical channel with prices held fixed.
        weight=p*w-lam*q/d**2
        work=(V*weight[:,None,:])@((I-R*p[:,None,:])[:,:,k:])
        gp=-2*np.imag(np.exp(1j*angles)*np.sum((G@work)*B.transpose(0,2,1),axis=2))
        return dict(p=p,V=V,R=R,f=f,rate=rate,gs=gs,gp=gp,steps=it)

    return value


def screen(H,G,B,theta,base):
    F=combine(H,G,B,theta)
    n,u=B.shape[:2]
    s=np.full((n,u),1./u)
    rows=[]
    for floor in (*FLOORS,2.,2.5):
        q=goals(u,floor)
        p,t,V,R,C,d,shares,it=settle(F,s,q,base)
        ok=t>0.
        r=p*d
        err=np.abs(r/(1.-r)-q)
        need(np.all(np.abs(p[ok].sum(axis=1)-operating_point()[0])<1.e-8) and
             err[~ok].max(initial=0.)<1.e-8,'screen check')
        rows.append(dict(floor=floor,met=int(ok.sum()),worst=float(p.sum(axis=1).max()),
                         least_surplus=float(t.min()),steps=it))
    return rows

def requirement(H,G,B,theta,base,floor):
    """Minimum sum power for the floors, with no surplus distribution."""
    n,u=B.shape[:2]
    q=goals(u,floor)
    F=combine(H,G,B,theta)
    p,t,V,R,C,d,s,it=settle(F,np.full((n,u),1./u),q,base,minimum=True)
    need(np.all(t==0.) and np.max(abs(p*d-q/(1.+q)))<1.e-9,'all goals tight')
    # Compute gradient of minus the required power.
    lam=np.linalg.solve(C.swapaxes(1,2),np.ones((n,16,1)))[:,:,0]
    weight=lam*q/d**2
    work=(V*weight[:,None,:])@((I-R*p[:,None,:])[:,:,-u:])
    gp=-2*np.imag(np.exp(1j*theta)*np.sum((G@work)*B.transpose(0,2,1),axis=2))
    return p.sum(axis=1),gp


def ready(data,floor):
    """Restore only infeasible starting angles by minimizing required power."""
    H,G,B,t,base=data
    P=operating_point()[0]
    threshold=P-1.e-6
    theta=t.copy()
    initial,g=requirement(H,G,B,t,base,floor)
    power=initial.copy()
    tries=np.zeros(len(H),int)
    steps=np.zeros(len(H),int)
    for _ in range(32):
        ids=np.flatnonzero(power>=threshold)
        if not len(ids):break
        d=.25*g[ids]/np.maximum(np.max(abs(g[ids]),axis=1,keepdims=True),1.e-20)
        for _ in range(18):
            test=theta[ids]+d
            other,ng=requirement(H[ids],G[ids],B[ids],test,base[ids],floor)
            tries[ids]+=1
            accept=other<=power[ids]-1.e-4*dot(d,g[ids])
            w=ids[accept]
            theta[w]=test[accept];power[w]=other[accept];g[w]=ng[accept]
            steps[w]+=1
            ids=ids[~accept]
            if not len(ids):break
            d=d[~accept]*.5
        need(not len(ids),'infeasible initialization: no power descent')
    need(power.max()<threshold,'a phase-feasibility trial is still required')
    return theta,dict(minimum_before=initial,minimum_after=power,
                      restore_calls=tries,restore_steps=steps)


def derivatives(data):
    H,G,B,theta,base=(a[:9] for a in data)
    n,u=B.shape[:2]
    random=np.random.default_rng(23031)
    x=random.uniform(.3,2.,(n,u))
    s=x/x.sum(axis=1)[:,None]
    a=evaluator(0.)(H,G,B,theta,s,base)
    b=free(H,G,B,theta,s,base)
    same={k:float(abs(a[k]-b[k]).max()) for k in ('rate','p','gp','gs')}
    need(max(same.values())<2.e-8,'zero-floor consistency')
    e=2.e-6
    result=[]
    for floor in FLOORS:
        fn=evaluator(floor)
        z=fn(H,G,B,theta,s,base)
        errors=[]
        for j in range(u-1+theta.shape[1]):
            ds=np.zeros_like(s)
            dt=np.zeros_like(theta)
            if j<u-1:
                ds[:,j]=1.
                ds[:,-1]=-1.
            else:dt[:,j-u+1]=1.
            pos=fn(H,G,B,theta+e*dt,s+e*ds,base)['rate']
            neg=fn(H,G,B,theta-e*dt,s-e*ds,base)['rate']
            est=(pos-neg)/(2*e)
            ref=dot(z['gp'],dt)+dot(z['gs'],ds)
            errors.append(float(np.max(abs(ref-est)/(1.+abs(ref)))))
        req,grad=requirement(H,G,B,theta,base,floor)
        d=random.standard_normal(theta.shape)
        plus=requirement(H,G,B,theta+e*d,base,floor)[0]
        minus=requirement(H,G,B,theta-e*d,base,floor)[0]
        cond=dot(d,grad)
        diff=float(np.max(abs((minus-plus)/(2*e)-cond)/(1.+abs(cond))))
        need(diff<2.e-6,'power gradient')
        result.append(dict(floor=floor,coordinates=n*len(errors),worst=max(errors),power_gradient=diff))
        need(max(errors)<2.e-6,'central derivative test')
    return dict(zero=same,checks=result)


def optimize(data,floor,steps=600,theta=None,shares=None):
    H,G,B,t,base=data
    if theta is None:theta,restore=ready(data,floor)
    else:restore={}
    z=joint(H,G,B,theta,base,steps,initial=shares,evaluate=evaluator(floor))
    z.update(restore)
    need(np.min(z['rates'])>=floor-1.e-8,'every delivered rate')
    return z

