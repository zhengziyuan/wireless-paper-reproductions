"""Figure 17. Establish when the direct-link power-bank inputs can be shared."""
from pathlib import Path
import sys
import numpy as np
from fixed_ao import setup,fields,step,bisect,utility
from checks import read,need
from banks import raw

WEIGHTS=[i/10 for i in range(1,10)]+list(range(1,10))+list(range(10,100,10))+list(range(100,1001,100))


def blocked_indices(root):
    q,=read(root/'gates/summary.json')['indices']['rho']
    need(q['setting']==18 and q['origin']==7,'common power and weight')
    ids=q['ids']['3']
    need(ids==q['ids']['4'] and len(ids)==56 and q['ids']['6']==list(range(100)),'shared gates')
    return ids


def check_program(u,result,values,rho):
    # Independent matrix assembly with outer products, followed by a direct
    # linear solve at the optimizer's multiplier. Stationarity alone is
    # insufficient, so test primal and dual feasibility and slackness too.
    w=u['w'];s=u['S'];h=u['H'];t=u['target'];limit=u['power']
    signal=h.conj().T@w
    total=np.einsum('ij,ij->i',signal.conj(),signal).real+.001
    gains=signal.diagonal()
    inverse=total-abs(gains)**2
    covariance=w@w.conj().T
    p=np.einsum('ij,ij->j',s.conj(),covariance@s).real
    amp=(p@p)/(p@t)
    k=len(total)
    P=np.zeros_like(w)
    Q=np.zeros_like(covariance)
    for j in range(k):
        f=h[:,j]
        Q+=np.outer(f,f.conj())*abs(gains[j])**2/(total[j]*inverse[j]*np.log(2))
        P[:,j]=f*gains[j]/(inverse[j]*np.log(2))
    A=s@(s.conj().T*(p-amp*t)[:,None])
    norms=np.diag(s.conj().T@s).real
    lip=12*limit*(norms@norms)+4*amp*(norms@t)
    factor=rho/(2*amp**2*(t@t))
    Q+=factor*lip*np.eye(len(w))
    P+=factor*(lip*w-4*A@w)
    nu=values[-1]
    need(nu>=0 and np.linalg.eigvalsh(Q).min()>0,'convex beam program')
    y=np.linalg.solve(Q+nu*np.eye(len(w)),P)
    power=np.linalg.norm(result)**2
    err=abs(y-result).max()
    slack=nu*abs(power-limit)/max(1.,np.linalg.norm(P))
    need(power<=limit+1.e-7 and err<1.e-7 and slack<=1.e-7,'weighted KKT check')
    return err,slack


def bind(core,plan,root,bank,dual=bisect):
    sys.path.insert(0,str(core))
    from figures import cases,make_scenario
    from core import evaluate,initialize
    cfg=read(core/'full_config.json')
    definitions=cases(cfg,'rho')
    need(definitions==plan[-1]['original_case_settings'] and [x['point'] for x in definitions]==WEIGHTS==
         read(root/'curves/relationships.json')['weights'],'all source weights')
    need(len(bank)==cfg['channel_realizations']==100,'bank')
    shared=blocked_indices(root)
    ref=cases(cfg,'power-b2')[2]
    need(ref['point']==30 and ref['rho']==10 and ref['power']==1,'30 dBm')
    inputs=[]
    for g,u in enumerate(bank):
        c=make_scenario(ref,cfg,g)
        v=setup(g+700,core)
        need(all(np.array_equal(u[k],x)for k,x in v.items()),'common exchange bank')
        inputs.append({k:x for k,x in c.items()if k not in ('rho','case_metadata')})
    def stack(k):return np.stack([x[k] for x in bank])
    w,h,s,t,p=map(stack,['w','H','S','target','power'])
    metrics=fields(w,h,s,t)
    amp=metrics[-1]
    werr=uerr=kerr=comp=0.
    for case in definitions:
        rho=case['point']
        target=utility(metrics,t,amp,rho)
        new,_,audit=step(w,h,s,t,p,metrics,amp,dual,rho)
        for g,u in enumerate(bank):
            c=make_scenario(case,cfg,g)
            note=c.pop('case_metadata')
            need(note==dict(case,realization=g) and c.pop('rho')==rho and c==inputs[g],'identical random bank')
            c.update(br_gain_re=[0.]*2,br_gain_im=[0.]*2,rho=rho,case_metadata=note)
            z,phi,r=initialize(c)
            f=evaluate(z,phi,r,c)
            werr=max(werr,float(abs(z-w[g]).max()))
            uerr=max(uerr,float(abs(f['utility']-target[g])))
            a,b=check_program(u,new[g],audit[g],rho)
            kerr=max(kerr,float(a));comp=max(comp,float(b))
    need(max(werr,uerr,kerr,comp)<1.e-7,'weighted first steps')
    return dict(weights=WEIGHTS,blocked=len(shared),cases=100*len(WEIGHTS),initial_error=werr,
                objective_error=uerr,direct_solve_error=kerr,scaled_complementarity=comp)
