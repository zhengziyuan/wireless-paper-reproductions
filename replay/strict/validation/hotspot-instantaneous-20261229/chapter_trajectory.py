"""Resume the chapter trajectory and save solver summaries at both budgets."""
from continuation import (core, np, scene, stream, evaluate, decode, norm, terminal_state,
                          need, close, physical, REL, TOL, active_diag, decisions)
from lifted import affine, randomized
from repair import certified


def resume(cfg,previous,point,initial):
    i=point['index'];t=point['iteration']
    need(initial['index']==i and initial['iteration']==t==previous['attempted_iteration'],'phase identity')
    f,rng=scene(cfg,point['prior'])
    x=decode(point['phi']);w=decode(point['w'])
    h=list(point['history'])
    need(len(h)==t and h==previous['retained_history'],'AO prefix')
    old=previous['solver_diagnostics']
    checks=[y for pair in old for y in (pair['active'],pair['phase'])]
    need(len(checks)==2*(t-1),'prefix diagnostics')
    for j in range(1,t):
        need((h[j]-h[j-1])/max(abs(h[j-1]),1e-12)>=REL,'stop preceding failure')
    rec=[];budget=None
    if t==21:
        v=point['before']
        budget=dict(observation=[v['total_power'],v['hu_sum_rate'],*v['sinr']],source='active_input')
        need(physical(budget['observation']),'stored step 20')
    settings=cfg['tuned_not_reported']
    need(settings['ao_max_iterations']==200 and settings['relative_tolerance']==REL,'outer budget')
    converged=False
    hundred=None
    for step,normal in enumerate(stream(rng),1):
        if step<t:continue
        if step==t:
            active=previous['active_update']
            x=decode(initial['selected'])
            report=initial['report']
            start_score=initial['rate']
        else:
            hu=core.effective_rows(f['direct'],f['cascade'],x)
            a=core.qt_parameters(hu,w,1.)
            w,active,_=core.active_qt_update(hu,f['nhu'],w,1.,100.,f['nhu_target'],
                         settings['solver'],settings['solver_options'],a)
            a=core.qt_parameters(hu,w,1.)
            args=f['direct'],f['cascade'],w,a,1.
            V,report=certified(*affine(*args),x)
            x=randomized(V,normal,*args,x,report)
            start_score=core.evaluate(core.effective_rows(f['direct'],f['cascade'],x),f['nhu'],w,1.)['hu_sum_rate']
        close(active['before']['hu_sum_rate'],h[-1],'carry rate')
        close(active['after']['hu_sum_rate'],report['incumbent'],'QT tightness before SDR')
        need(report['gap']<=1e-7 and report['candidates']==1000 and report['unit_modulus']<1e-10,'SDP checks')
        checks.extend([active_diag(active),dict(constraint_max_relative_violation=max(report['diag_error'],-report['eigen_min']),
                      sdr_bound_max_violation=max(0,report['rounded']-report['objective']),status='certified')])
        last=terminal_state(f,x,w)
        y=last['observation'][1]
        close(start_score,y,'independent physical result')
        need(y>=h[-1]-TOL and y>=report['rounded']-TOL,'true and lower bound')
        rel=(y-h[-1])/max(abs(h[-1]),1e-12)
        rec.append(dict(step=step,relative=rel,active=active['solver_status'],
           phase={k:v for k,v in report.items() if k not in ('dual','search')}))
        h.append(y)
        if step==20:budget=dict(last,source='recovered')
        if step==100:hundred=last
        if rel<REL:
            converged=True
            break
    if step<20:budget=dict(last,source='early_stop')
    if step<100:hundred=last
    return dict(index=i,history=h,tail=rec,final=last,AO20=budget,AO100=hundred,
                checks=decisions(checks),budget_checks=[decisions(checks[:2*k]) for k in (20,100)],converged=converged)
