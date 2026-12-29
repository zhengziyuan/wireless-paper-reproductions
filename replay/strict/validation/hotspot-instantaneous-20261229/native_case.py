"""Read CVX diagnostics in their native convention and retain inaccurate exits."""
from extract import first_stop,values
from instant import need,close,numerical,terminal,physical,check,SCHEMES,FLAGS


def original(diagnostics, decisions):
    rows=[]
    for q in diagnostics:
        if 'phase' not in q:
            rows.append(q)
        else:
            y=q['phase']
            tries=y['post_rounding_same_problem_attempts']
            need(tries[-1]['accepted'] and all(not a['accepted'] for a in tries[:-1]),'guard')
            for a in tries:
                if 'rounded_surrogate' in a:
                    need(a['all_candidates']==1000,'Gaussian trial count')
                    close(max(0,a['rounded_surrogate']-a['sdr_upper_bound']),a['bound_excess'],'excess')
            close(tries[-1]['bound_excess'],y['sdr_bound_max_violation'],'rounding')
            rows.extend([q['active'],y])
    need(len(rows)>0 and all(q['status'] in ('Solved','Inaccurate/Solved')for q in rows),'CVX')
    a=max(r['constraint_max_relative_violation']for r in rows)
    b=max(r.get('qt_bound_max_violation',r.get('sdr_bound_max_violation')) for r in rows)
    close(a,decisions['maximum_primal_relative_violation'],'primal')
    close(b,decisions['maximum_qt_sdr_bound_violation'],'bound')
    stats=[a,b,sum(r['status']=='Inaccurate/Solved'for r in rows),len(rows)]
    need(numerical(stats)==(decisions['solver_primal_pass'],decisions['qt_sdr_bound_pass']),'numerical status')
    return stats


def reduce_native(sample):
    i=0
    need(sample['status']=='executed','native single-case record')
    out=dict(index=i,status=sample['status'],flags=[sample[v]for v in FLAGS])
    observed=[];stops=[];checks=[]
    for key in SCHEMES:
        v=values(sample[key])
        observed.append(v)
        if key in SCHEMES[:4]:
            q=sample['scheme_status'][key]
            d=sample['solver_diagnostics'][key]
            h=sample['history'][key]
            if key=='TwoStage':
                need(d==h['solver_diagnostics'],'two-stage diagnostics')
            record=first_stop(key,h,q['blocks'])
            stops.append(record)
            diag=original(d,q['numerical'])
            need(terminal(record)==q['converged'] and q['algorithm_success']==(terminal(record) and all(numerical(diag))),
                 'algorithm gates')
            close(v[1],(h if key!='TwoStage' else h['qt_rate'])[-1],'history endpoint')
        else:
            budget=int(key[2:])
            q=sample['reported_budget_endpoints'][key]
            r=q['receipt']
            n=min(budget,stops[0][0])
            need(r['executed_outer_iterations']==n and r['requested_outer_budget']==budget,'budget decision')
            need(r['evaluation']==sample[key] and r['solver_diagnostics']==sample['solver_diagnostics']['AO'][:n],'budget prefix')
            close(sample['history']['AO'][n],v[1],'AO trajectory endpoint')
            diag=original(r['solver_diagnostics'],q['numerical'])
            need(physical(v)==q['physical_constraint_pass'] and q['valid_budget_endpoint']==(physical(v) and all(numerical(diag))),
                 'budget gates')
        checks.append(diag)
    out.update(observations=observed,checks=checks,stops=stops)
    check(out,i)
    return out
