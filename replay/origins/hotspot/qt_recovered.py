"""Affine reconstruction of log-QT and a lifted SDP on paired channels.

Here the count of 2,000 is the number of Gaussian roundings at each
passive step. One simulated channel supplies the entire 100-step trace.
This file also records the change from stopping before the phase update.
"""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from channel import link,combine,config,need
from screen import settings
from instant_solver import base_power,evaluate,downlink

HERE=Path(__file__).resolve().parent
STRICT=HERE.parents[1]/'strict/validation'
DRAWS=2000
STEPS=100


def solvers(root=STRICT):
    sys.path[:0]=[str(root/n)for n in ('hotspot-instantaneous-20261229','hotspot-fig9-20261229')]
    import active,lifted,sdp_factor
    return active,lifted,sdp_factor


def stats(x,y):
    sig=np.diag(y[:,:len(x)]).copy()
    interfer=np.abs(y)**2
    np.fill_diagonal(interfer,0.)
    den=1.+interfer.sum(axis=1)
    a=sig/den
    rates=np.log2(1+abs(sig)**2/den)
    return a,rates


def check(h,protected,w,power=25.,gamma=2.):
    u=len(h)
    p=np.abs(protected@w)**2
    q=p[:,u:].diagonal().copy()
    np.fill_diagonal(p[:,u:],0.)
    margin=(q/(1.+p.sum(axis=1))).min()-gamma
    watts=float(np.sum(np.abs(w)**2))
    need(watts<=power+1.e-7 and margin>=-1.e-8,'active feasibility')
    a,v=stats(h,h@w)
    return a,float(sum(v)),float(margin),watts


def initial(h,g,r,t):
    u=len(r);k=16-u
    # The feasibility problem has multiple solutions. Reuse the feasible
    # equal-share point of the new beam design and test the 0.001 floor.
    data=(h[None],g[None],r[None],t[None])
    p=base_power(data[0],k)
    y=evaluate(*data,np.full((1,u),1./u),p)
    beam,rates,_,_=downlink(combine(*data),y,k)
    minimum=float(np.expm1(rates.min()*np.log(2.)))
    need(minimum>=.001-1.e-9,'initial hotspot floor')
    return np.roll(beam[0],-k,axis=1),minimum


def sample(V,c,B,old,upper,rng):
    e,v=np.linalg.eigh(V)
    m=len(V)-1
    need(min(e)>=-1.e-10 and np.max(abs(np.diag(V)-1.))<1.e-8,'SDP cone')
    root=v*np.sqrt(np.maximum(0.,e))
    gaussian=(rng.standard_normal((DRAWS,m+1))+1j*rng.standard_normal((DRAWS,m+1)))/np.sqrt(2.)
    s=gaussian@root.T
    need(abs(s).min()>1.e-13,'rounding')
    f=s[:,:-1]/s[:,-1:]
    f=np.vstack([old.conj(),f/abs(f)])
    h=np.column_stack([f,np.ones(DRAWS+1)])
    # This reconstructed selector forms 1 + b before comparing with 1.
    z=np.column_stack([np.sum((h.conj()@b)*h,axis=1).real for b in B])+c
    domain=z.min(axis=1)>0.
    legacy=z.min(axis=1)>1.
    value=np.full(DRAWS+1,-np.inf)
    value[domain]=np.log2(z[domain]).sum(axis=1)
    need(domain[0] and value.max()<upper+1.e-7,'surrogate bounds')
    # 'legacy' is the affine control. qrcontrast/ restores the original
    # order (compare b with 0 first), which can retain tiny positive terms.
    rank=np.where(legacy,value,0.)
    winner=int(rank.argmax())
    free=int(value.argmax())
    j=int(rank[:1001].argmax())
    z=dict(chosen=winner,first=j,log_only=free,valid=int(sum(legacy[1:])),
           outside=int(sum(~domain[1:])),rejected_first=bool(not legacy[0]),
           incumbent=float(value[0]),surrogate=float(value[winner]),
           extra=float(value[winner]-value[j]),loose=float(value[free]-value[winner]),
           root_error=float(abs(root@root.conj().T-V).max()))
    return f[winner].conj(),f[free].conj(),z


def pack(z):
    return np.stack([z.real,z.imag],axis=-1).tolist()


def active_step(active,hu,protected,w,a,warm,budget=25.,gamma=2.):
    """Allow a different search for the same multipliers after a Newton stall.

    A numerical solver's own status never replaces the physical tests or
    the full-space upper bound. Failed proposals remain counted.
    """
    target=np.full(len(protected),gamma)
    try:
        return active.solve(hu,protected,w,a,target,warm,budget)
    except (ArithmeticError,np.linalg.LinAlgError) as problem:
        failed=[str(problem)]
    from scipy.optimize import least_squares
    eq=active.Active(hu,protected,a,target,budget)
    a0,rate,_,_=check(hu,protected,w,budget,gamma)
    need(max(abs(a-a0))<1.e-8,'auxiliary consistency')
    for initial in ([warm,None]if warm is not None else [None]):
        try:
            seed=eq.start(w) if initial is None else initial
            step=least_squares(lambda x:eq.equations(x)[0],seed,jac=lambda x:eq.equations(x)[1],
                 method='trf',bounds=(-89.,89.),x_scale='jac',ftol=1.e-14,xtol=1.e-14,gtol=1.e-14,max_nfev=240)
            proposal=eq.equations(step.x,True)[0]
            prices=np.exp(step.x[:eq.j+1])
            report=active.certificate(hu,protected,proposal,a,target,prices,budget)
            active.need(report['objective']>=rate-1.e-6 and report['rate']>=report['objective']-1.e-8,
                'insufficient improvement')
            check(hu,protected,proposal,budget,gamma)
            report.update(before=rate,iterations=int(step.nfev),failed_trials=failed,
                          fallback=float(np.max(abs(step.fun))))
            return proposal,step.x,report
        except (ArithmeticError,ValueError,np.linalg.LinAlgError)as err:
            failed.append(str(err))
    raise ArithmeticError('no certified step '+str(failed))


def feasible_sdp(lifted,method,c,B,phase):
    """Use a log-domain line search and a shifted slack certificate.

    A fixed padding times the Frobenius norm can obscure convergence on
    high-gain links. Compute the residual of a Cholesky factor after a
    shift, then add that residual to the diagonal once more.
    """
    X=np.r_[phase.conj(),1.+0j][:,None]
    n=len(X);path=[]
    for rank in range(1,n+1):
        for step in range(121):
            V,report,d=lifted.certificate(c,B,X)
            f,G=lifted.value(c,B,V)
            y=np.diag(G@V).real
            S=np.diag(y)-G
            s=np.min(np.linalg.eigvalsh(S))
            pad=max(0.,-float(s))+32*n*np.finfo(float).eps*(1+np.linalg.norm(S,'fro'))
            H=S+pad*np.eye(n)
            L=np.linalg.cholesky(H)
            e=np.linalg.norm(H-L@L.conj().T,'fro')
            upper=y+pad+e
            dual_min=np.linalg.eigvalsh(np.diag(upper)-G).min()
            gap=float(upper.sum()-np.trace(G@V).real)
            need(dual_min>=0 and gap>=0 and np.isfinite(gap),'shifted slack')
            if gap<=1.e-7:
                path.append([rank,step,gap])
                report.update(dual=upper.tolist(),upper=f+gap,gap=gap,search=path,dual_min=float(dual_min))
                return V,report
            g,M,Q,_=method.curvature(c,B,X)
            norm=np.linalg.norm(g)
            if step==120 or norm<1.e-11:break
            v,T=np.linalg.eigh(M)
            damping=max(0.,-v[0])+max(1.e-14*max(v[-1],1.),min(1.e-3,.01*norm))
            z=T@((T.T@g)/np.maximum(v+damping,1.e-16))
            slope=float(g@z)
            need(slope>0 and np.isfinite(slope),'feasible ascent')
            X=method.update(c,B,X,f,method.step_matrix(Q,z),slope)
        path.append([rank,step,gap])
        need(s<0. and rank<n,'no further improving direction')
        probe=np.column_stack([X,np.zeros(n)])
        direction=np.zeros_like(probe)
        direction[:,-1]=.3*d
        X=method.update(c,B,probe,f,direction,0.)
    raise ArithmeticError('no full-cone certificate '+str(path))


def run(panel,index,draw,root=STRICT,steps=STEPS):
    active,lifted,sdp_factor=solvers(root)
    z=config(panel,index)
    u=z['user'];k=16-u
    h,g,r,t=[v[0]for v in link(z,draw,draw+1)]
    nhu=h[:k];d=h[k:];C=r[:,:,None]*g[None]
    state=np.exp(1j*t)
    w,floor=initial(h,g,r,t)
    hu=d+state@C
    _,level,_,_=check(hu,nhu,w)
    initial_rate=level
    path=[];stats_log=[];warm=None;store=[];secondary=[]
    for i in range(1,steps+1):
        a=stats(hu,hu@w)[0]
        try:
            w,warm,ar=active_step(active,hu,nhu,w,a,warm)
        except ArithmeticError as e:
            raise ArithmeticError((panel,index,draw,i))from e
        if 'fallback'in ar:
            secondary.append(dict(cycle=i,error=ar['fallback'],calls=ar['iterations'],
                                  failed=ar['failed_trials']))
        a,now,margin,watts=check(hu,nhu,w)
        need(now>=level-1.e-6,'monotone active update')
        c,B=lifted.affine(d,C,w,a,1.)
        alt=0
        try:V,qr=sdp_factor.factor(c,B,state)
        except (ArithmeticError,ValueError,np.linalg.LinAlgError):
            alt=1
            try:V,qr=lifted.solve(c,B,state)
            except (ArithmeticError,ValueError,np.linalg.LinAlgError):
                alt=2
                try:V,qr=feasible_sdp(lifted,sdp_factor,c,B,state)
                except (ArithmeticError,ValueError,np.linalg.LinAlgError)as e:raise ArithmeticError((panel,index,draw,i))from e
        need(max(qr['gap'],ar['gap'])<=1.e-7,'full-cone and transmit gaps')
        rng=np.random.default_rng([316799,draw,i])
        next_state,free,rounding=sample(V,c,B,state,qr['upper'],rng)
        hu=d+next_state@C
        _,after,_,_=check(hu,nhu,w)
        _,free_rate,_,_=check(d+free@C,nhu,w)
        need(max(abs(rounding['incumbent']-now),abs(ar['rate']-now))<1.e-7 and
             after>=rounding['surrogate']-1.e-7 and free_rate>=now-1.e-7,'rounding replay')
        if i in (1,20,100):
            store.append(dict(step=i,W=pack(w),angles=np.angle(next_state).tolist(),old=np.angle(state).tolist()))
        state=next_state
        path.append([now,after,free_rate,ar['gap'],qr['gap'],qr['objective'],qr['rank_columns'],
                      qr['search'][-1][1],ar['iterations'],margin,watts,ar['objective'],
                      rounding['chosen'],rounding['log_only'],rounding['valid'],rounding['outside'],
                      rounding['first'],rounding['surrogate'],rounding['extra'],rounding['loose']])
        stats_log.append([len(ar['failed_trials']),int(alt),int(rounding['rejected_first']),rounding['root_error']])
        level=after
    return dict(panel=panel,index=index,draw=draw,steps=steps,minimum=floor,initial=initial_rate,path=path,
                diagnostics=stats_log,snapshots=store,secondary=secondary)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--setting',type=int,default=11,choices=range(38))
    p.add_argument('--draw',type=int,default=0,choices=range(1000))
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    result=run(*settings()[a.setting],a.draw)
    for i in (1,20,100):print(i,*result['path'][i-1][:3])
    if a.output:
        with a.output.open('x',encoding='utf8')as fp:json.dump(result,fp,allow_nan=False)
