"""Missing comparators at an original failed sample, under the same initial scene."""
import numpy as np
import core
from run import feasible_initialization
from instant import need,close,physical
from rebuild import scene,evaluate,norm,c2
from continuation import decisions,terminal_state
from extract import first_stop


def initial(f,hu):
    targets=np.r_[np.full(6,.001),f['nhu_target']]
    w=feasible_initialization(np.vstack((hu,f['nhu'])),targets,1.,100.,'CLARABEL')
    a=core.evaluate(hu,f['nhu'],w,1.)
    need(max(targets-a['sinr'])<1e-5 and a['total_power']<100+1e-5,'feasible initialization')
    return w


def benchmarks(cfg,point):
    t=cfg['tuned_not_reported']
    f,_=scene(cfg,point['prior'])
    d,c,n,x=(f[k] for k in ('direct','cascade','nhu','phi0'))
    h=core.effective_rows(d,c,x)
    w=initial(f,h)
    start=core.evaluate(h,n,w,1.)
    qt_args=1.,100.,f['nhu_target'],t['qt_max_iterations'],t['relative_tolerance'],t['solver'],t['solver_options']
    u,v,s=core.two_stage(d,c,n,x,w,1.,100.,f['nhu_target'],t['rgd_max_iterations'],t['gradient_tolerance'],*qt_args[3:])
    stop=first_stop('TwoStage',s,list(s['termination'].values()))
    result=terminal_state(f,u,v)
    close(result['observation'][1],s['qt_rate'][-1],'two-stage sum')
    need(abs(norm(abs(u)-1))<1e-10 and np.min(np.diff(s['phase_criterion']),initial=0)>=-1e-10,'phase path')
    result.update(stops=stop,checks=decisions(s['solver_diagnostics']),history=s['qt_rate'],phase=s['phase_criterion'])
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
