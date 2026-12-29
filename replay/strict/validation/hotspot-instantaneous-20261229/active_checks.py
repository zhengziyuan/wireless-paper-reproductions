"""Numerical controls for primal equations and the global active upper bound."""
import numpy as np
from active import Active,solve,certificate
from rebuild import decode,scene,norm
import core


def compare(cfg,prior,data,update=True):
    f,_=scene(cfg,prior)
    d,c,n,x=(f[k]for k in ('direct','cascade','nhu','phi0'))
    h=core.effective_rows(d,c,x)
    w0=decode(data['W0'])
    t=f['nhu_target']
    a=core.qt_parameters(h,w0,1.)
    p=Active(h,n,a,t)
    y=p.start(w0)
    res,J=p.equations(y)
    diff=[]
    for v in np.eye(len(y)):
        d1,_=p.equations(y+1e-5*v)
        d2,_=p.equations(y-1e-5*v)
        diff.append(norm((d1-d2)/(2e-5)-J@v))
    w,y,report=solve(h,n,w0,a,t)
    if update:
        s=cfg['tuned_not_reported']
        _,original,_=core.active_qt_update(h,n,w0,1.,100.,t,s['solver'],s['solver_options'],a)
        ref=original['surrogate_rate']
        control=dict(status=original['solver_status'],objective=ref,
                  signed=report['objective']-ref,reference_above_bound=ref>report['upper']+1.e-5,
                  cumulative_rate=float(original['after']['hu_sum_rate']))
    else:
        control={}
    rates=[report['before'],report['rate']]
    decisions=[report]
    while len(rates)<=200 and (rates[-1]-rates[-2])/max(abs(rates[-2]),1e-12)>=1e-4:
        a=core.qt_parameters(h,w,1.)
        w,y,entry=solve(h,n,w,a,t,y)
        decisions.append(entry)
        actual=core.evaluate(h,n,w,1.)
        assert abs(actual['hu_sum_rate']-entry['rate'])<1e-8
        rates.append(entry['rate'])
    return dict(index=data['index'],derivative_error=max(diff),first_step=report,control=control,
         rates=rates,largest_gap=max(z['gap']for z in decisions),iterations=[z['iterations']for z in decisions],
         rejected=sum(len(z['failed_trials'])for z in decisions),
         final_delta=rates[-1]-data['RandRIS']['history'][-1],original_steps=len(data['RandRIS']['history'])-1)
