"""Reduce an original Monte Carlo checkpoint without altering its decisions."""
from pathlib import Path
import hashlib
import json
from instant import SCHEMES, FLAGS, TOL, REL, GRAD, GRID, physical, need, numerical, terminal, check, close, valid


def validate_contract(contract,count):
    parts={k:contract[k]for k in ('configuration','executed_source_hashes')}
    need(hashlib.sha256(json.dumps(parts,sort_keys=True,separators=(',',':')).encode()).hexdigest()==contract['sha256'],
         'checkpoint contract')
    cfg=parts['configuration']
    keys=dict(N=16,J=16,U=6,K=10,M=25,leo_height_m=550000,frequency_hz=12000000000,power_w=100,bandwidth_hz=200000000,
              temperature_k=235.3,satellite_gain_dbi=50,antenna_diameter_m=.5,nhu_sinr_db=3,kappa_satellite_db=12,kappa_ground_db=0,
              ris_hu_distance_m=400,hu_spacing_m_range=[10,20],subsurface_elements=[200,140],
              element_size_m=[.01,.01],subsurface_element_count=count)
    need(count in GRID and cfg['reported']==keys,'instantaneous input')
    need(cfg['paper_id']=='hotspot-satcom' and cfg['source_version']=='author_thesis','source')
    need(cfg['sweeps']==[dict(id='element_count',parameter='subsurface_element_count',values=GRID,U=6,kappa_satellite_db=12)],
         'aperture grid')
    t=cfg['tuned_not_reported']
    fixed=dict(seed=3309957,monte_carlo_realizations=1000,feed_center_spacing_m=50000,ground_receive_gain_dbi=0,
       initial_hu_sinr=.001,qt_max_iterations=200,ao_max_iterations=200,rgd_max_iterations=5000,
       relative_tolerance=REL,gradient_tolerance=GRAD,randomization_count=1000,hu_cluster_radius_m=10,
       physical_constraint_tolerance=TOL,solver_primal_relative_tolerance=TOL,qt_bound_tolerance=TOL,
       phase_method='author_Algorithm_3-2_RGD_minimize_negative_F')
    need(all(t[k]==v for k,v in fixed.items()),'iteration limits, geometry or thresholds')
    return dict(reported=keys,controls=fixed,contract_id=contract['sha256'])


def diagnostics(rows,tag):
    records=[]
    for r in rows:
        if 'active'in r:
            records.append(r['active'])
            phase=r['phase']
            attempts=phase['post_rounding_same_problem_attempts']
            need(attempts[-1]['accepted'] and not any(t['accepted'] for t in attempts[:-1]),'guard path')
            for t in attempts:
                if 'rounded_surrogate' in t:
                    need(t['all_candidates']==1000,'candidate count')
                    close(max(0,t['rounded_surrogate']-t['sdr_upper_bound']),t['bound_excess'],'SDP gap')
            close(phase['sdr_bound_max_violation'],attempts[-1]['bound_excess'],'accepted bound')
            need(phase['status']==attempts[-1]['status'],'accepted solver')
            records.append(phase)
        else:
            records.append(r)
    need(len(records)>0,'no subproblem diagnostic')
    e=[];g=[];warnings=0
    for v in records:
        need(v['status'] in ('optimal','optimal_inaccurate'),'accepted solver status')
        warnings+=int(v['status']=='optimal_inaccurate')
        e.append(v['constraint_max_relative_violation'])
        g.append(v.get('sdr_bound_max_violation',v.get('qt_bound_max_violation')))
    need(valid(e+g) and min(e+g)>=0,'finite and nonnegative solver diagnostics')
    out=[max(e),max(g),warnings,len(records)]
    need(tag['maximum_primal_relative_violation']==out[0] and tag['maximum_qt_sdr_bound_violation']==out[1],'retained maxima')
    need(tag['solver_primal_relative_tolerance']==tag['qt_bound_tolerance']==TOL,'solver limits')
    need((tag['solver_primal_pass'],tag['qt_sdr_bound_pass'])==numerical(out),'numerical decisions')
    return out


def first_stop(scheme,h,b):
    steps=0;gradient=0
    if scheme=='TwoStage':
        need(b==[h['termination']['phase'],h['termination']['QT']],'two-stage blocks')
        a=b[0]
        phase=h['phase_criterion']
        steps=len(phase)-1
        need(a['iteration_cap']==5000 and a['threshold']==GRAD and a['iterations']==steps and valid(phase),'phase stops')
        need(a['stop_rule']=='Riemannian_gradient_norm' and a['phase_method']=='author_Algorithm_3-2_RGD_minimize_negative_F','phase method')
        gradient=a['final_residual']
        need(a['converged']==(gradient<=GRAD),'gradient flag')
        h=h['qt_rate']
    else:
        need(len(b)==1,'single stop')
    a=b[-1]
    need(a['iteration_cap']==200 and a['threshold']==REL and a['iterations']==len(h)-1 and valid(h),'outer limits')
    need(a['stop_rule']=='signed_relative_objective_increase','stop rule')
    diffs=[y-x for x,y in zip(h,h[1:])]
    stepsizes=[v/max(abs(x),1e-12)for x,v in zip(h,diffs)]
    need(min(diffs)>=(-TOL if scheme=='AO' else -1e-6)-1e-12,'descent beyond allowance')
    close(stepsizes[-1],a['final_residual'],'retained signed relative improvement')
    need(a['converged']==(stepsizes[-1]<REL),'relative stop flag')
    return [len(diffs),stepsizes[-1],min(stepsizes[:-1],default=REL),min(diffs),gradient,steps]


def values(record):
    return [record['total_power'],record['hu_sum_rate'],*record['sinr']]


def reduce(sample,i):
    out=dict(index=i,status=sample['status'],flags=[sample[v]for v in FLAGS])
    if sample['status']=='failed':
        a=sample.get('failure_receipt') or {}
        out.update(block=a.get('block','unspecified'),partial=len(a.get('retained_history') or []))
        fail=a.get('phase_failure') or {}
        if fail.get('block')=='phase_SDP_post_1000_rounding_upper_gate':
            out.update(fixture=fail['fixture_sha256'],attempt=a['attempted_iteration'])
            need(out['attempt']==out['partial'],'iteration of phase failure')
            need(not any(t['accepted'] for t in fail['same_problem_numerical_attempts']),'no accepted attempt')
        check(out,i)
        return out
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
            diag=diagnostics(d,q['numerical'])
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
            diag=diagnostics(r['solver_diagnostics'],q['numerical'])
            need(physical(v)==q['physical_constraint_pass'] and q['valid_budget_endpoint']==(physical(v) and all(numerical(diag))),
                 'budget gates')
        checks.append(diag)
    out.update(observations=observed,checks=checks,stops=stops)
    check(out,i)
    return out
