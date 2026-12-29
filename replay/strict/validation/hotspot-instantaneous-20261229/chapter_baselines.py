"""Original baselines for the chapter inputs, with lazy gradient evaluation."""
from benchmarks import initial
from two_phase import derivative
from rgd import two_stage
import numpy as np
import core
from instant import need,close,physical
from rebuild import scene,evaluate,norm,c2
from continuation import decisions,terminal_state
from extract import first_stop

def benchmarks(cfg,point):
    t=cfg['tuned_not_reported']
    f,_=scene(cfg,point['prior'])
    d,c,n,x=(f[k] for k in ('direct','cascade','nhu','phi0'))
    h=core.effective_rows(d,c,x)
    w=initial(f,h)
    start=core.evaluate(h,n,w,1.)
    qt_args=1.,100.,f['nhu_target'],t['qt_max_iterations'],t['relative_tolerance'],t['solver'],t['solver_options']
    u,v,s=two_stage(d,c,n,x,w,1.,100.,f['nhu_target'],t['rgd_max_iterations'],t['gradient_tolerance'],*qt_args[3:])
    need(v is not None,'missing phase termination')
    score,gradient=derivative(f,u)
    close(float(np.linalg.norm(gradient)),s['termination']['phase']['final_residual'],'independent phase residual')
    close(score,s['phase_criterion'][-1],'independent phase score')
    stop=first_stop('TwoStage',s,list(s['termination'].values()))
    result=terminal_state(f,u,v)
    close(result['observation'][1],s['qt_rate'][-1],'two-stage sum')
    need(abs(norm(abs(u)-1))<1e-10 and np.min(np.diff(s['phase_criterion']),initial=0)>=-1e-10,'phase path')
    result.update(stops=stop,checks=decisions(s['solver_diagnostics']),history=s['qt_rate'],phase=s['phase_criterion'],rejected=sum(s['reductions']))
    out=dict(index=point['index'],TwoStage=result,W0=c2(w),initial_error=abs(point['history'][0]-float(start['hu_sum_rate'])))
    for name,channel,ini in [('NoRIS',d,initial(f,d)),('RandRIS',h,w)]:
        info=[];exit={}
        v,r=core.qt_loop(channel,n,ini,*qt_args,info,exit)
        final=core.evaluate(channel,n,v,1.)
        obs=[final['total_power'],final['hu_sum_rate'],*final['sinr'].tolist()]
        need(physical(obs),'power and protected users')
        close(r[-1],obs[1],'terminal rate')
        out[name]=dict(observation=obs,w=c2(v),history=r,checks=decisions(info),stops=first_stop(name,r,[exit]))
    return out
