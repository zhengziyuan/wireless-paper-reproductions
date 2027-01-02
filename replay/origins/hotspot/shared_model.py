"""Statistical beams for the very same channel law as the 100 W experiment.

Use the Rician law and the actual amplitude of every individual feed, so the
diffuse term is diagonal across feeds but not necessarily isotropic.
"""
from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre
from channel import need,wave,link,combine
from transfer import parameters
from uplink import protect,adj,squared
from protected_frontier import bracket,audit

HERE=Path(__file__).resolve().parent
P=100.
HIGH=10.**.3
WATTS=(50.,P,None)


def config(db,u):
    need(db in (0,10,20)and 1<=u<=6,'panel')
    cfg=parameters('4b'if db==20 else '4a',u)
    cfg.update(source_panel=cfg['panel'],panel='10',satellite_db=db)
    cfg['params']['satellite']=cfg['beta']=10.**(db/10.)
    return cfg


def model(cfg,surface=True):
    h,r,gain=wave(cfg)
    k=16-cfg['user'];b=cfg['beta']
    need(cfg['params']['ground']==1. and gain.shape==(41,16),'common law')
    mean=h*gain*np.sqrt(b/(1+b))
    var=gain**2/(1+b)
    power=cfg['gain']**2/2. if surface else 0.
    return dict(nhu_mean=mean[:k],direct_mean=mean[k:16],matrix_mean=mean[16:],
           ground_mean=r*np.sqrt(power),nhu_variance=var[:k],direct_variance=var[k:16],
           matrix_variance=var[16:],ground_variance=np.full(r.shape,power))


def fields(z,phase):
    A=z['matrix_mean']
    R=z['ground_mean']*phase
    bar=z['direct_mean']+R@A
    h=np.vstack((z['nhu_mean'],bar))
    variance=z['direct_variance']+(squared(R)+z['ground_variance'])@z['matrix_variance']
    diag=np.vstack((z['nhu_variance'],variance))
    C=h.conj()[:,:,None]*h[:,None,:]+diag[:,:,None]*np.eye(16)
    C[len(z['nhu_mean']):]+=adj(A)@(z['ground_variance'][:,:,None]*A)
    return (C+adj(C))*.5


def projector(z,order=96):
    """Gauss-Legendre approximation of E[(I-sum P_i)^2] for independent rows."""
    points,weights=roots_legendre(order)
    time=(1.+points)/(1.-points)
    weight=weights*2./(1.-points)**2
    avg=np.eye(16,dtype=complex);extra=np.zeros_like(avg)
    trace=0.
    for row,var in zip(z['nhu_mean'],z['nhu_variance'],strict=True):
        energy=sum(squared(row)+var)
        t=time/energy
        y=1.+t[:,None]*var
        tilted=row/y
        d=var/y
        norm=np.exp(-t*(squared(row)/y).sum(axis=1)-np.log(y).sum(axis=1))*weight/energy
        R=adj(tilted)@(norm[:,None]*tilted)+np.diag(norm@d)
        need(np.linalg.eigvalsh(R).min()>0.,'normalized covariance')
        trace=max(trace,abs(float(np.trace(R).real)-1.))
        avg-=R;extra+=R-R@R
    need(trace<2.e-10,'quadrature trace')
    return avg@avg+extra


def precheck(db,u):
    cfg=config(db,u);z=model(cfg)
    k=16-u
    phase=np.ones(25,complex)
    C=fields(z,phase)[:k]
    bounds=[]
    for w in WATTS:
        q=bracket(C,w)
        audit(C,q)
        bounds.append(q)
    M=projector(z)
    err=float(np.max(abs(M-projector(z,160))))
    need(err<1.e-10 and np.linalg.eigvalsh(M).min()>=0.,'projector quadrature')
    return dict(db=db,U=u,bounds=bounds,projection_error=err)


def admission():
    cases=[precheck(d,u)for d in (0,10,20)for u in range(1,7)]
    # Reserve at least half the power for the joint problem, without
    # relaxing the 0.5 target further than this operational rule requires.
    common=min(.5,min(s['bounds'][0]['lower']for s in cases))
    for q in cases:
        k=16-q['U']
        z=model(config(q['db'],q['U']))
        C=fields(z,np.ones(25))[:k]
        q['profiles']={}
        for key,tau in [('common',common),('requested',HIGH)]:
            t=protect(C,tau,P)
            v=q['bounds'][1]
            need(t['feasible']==(tau<=v['lower'])and not v['lower']<=tau<=v['upper'],'admission bracket')
            if key=='common':need(t['required']<=50.+1.e-6,'half-budget control')
            q['profiles'][key]=dict(target=tau,**t)
    return dict(common=common,cases=cases)


def interval(d,root=HERE):
    return json.loads((root/f'common-limit-{d}.json').read_bytes())


if __name__=='__main__':
    for db in (0,10,20):
        a=interval(db)
        for s in a:
            c=fields(model(config(db,s['U'])),np.ones(25))[:16-s['U']]
            for t,w in zip(s['bounds'],WATTS,strict=True):
                need(t['watts']==w,'power')
                audit(c,t)
        print(db,len(a),sum(v['profiles']['requested']['feasible']for v in a))
