"""Portable replay of the final-default Figure 10 grid, including non-winners."""
import argparse
import json
from pathlib import Path

import numpy as np

from grid_math import (HERE, SCHEMES, GATES, require, check_close, z, physical,
                       rate_gradient, criterion, inputs, fixed_designs, paired)

LANGS = ('python', 'matlab')


def read(p):
    def pairs(x):
        d = dict(x)
        require(len(d) == len(x), 'duplicate JSON field')
        return d
    def finite(s):
        v = float(s)
        require(np.isfinite(v), 'nonfinite JSON number')
        return v
    return json.loads(Path(p).read_text(encoding='utf8'), object_pairs_hook=pairs,
                      parse_float=finite, parse_constant=finite)


def verify_record(x, P, phases, r, lang):
    n, k = r['scheme'], r['start_id']
    require(n in SCHEMES and k in range(len(phases)) and set(r['checks']) == set(GATES), 'scope')
    if 'failure' in r:
        require(not any(r['checks'].values()) and 'state' not in r, 'failed start promoted')
        return
    s = r['state']
    V, p = z(s['W']), z(s['phi'])
    nr = n == 'NoRIS'
    require(s['no_ris'] is nr, 'RIS mode')
    _, value, actual = physical(x, p, V, nr)
    check_close(value, r['value'], 'saved value', 1e-9, 1e-10)
    for key in ('tx', 'min_nhu_slack', 'squared_modulus_error'):
        check_close(actual[key], r['final'][key], key, 1e-9, 1e-10)
    history = np.asarray(r['history'])
    stops = r['stops']
    require(history.ndim == 1 and 1 < len(history) <= 201
            and len(r['solver']) == len(history)-1 and np.min(np.diff(history)) >= -1e-6,
            'objective path')
    require(set(r['solver']) <= ({'CLARABEL','SCS'} if lang=='python' else {'SDPT3'}), 'backend')
    warning_ids = [w['step'] for w in r['warnings']]
    require(len(warning_ids) == len(set(warning_ids)) and all(1<=i<len(history) for i in warning_ids)
            and all(w['status'] in ('optimal_inaccurate','Inaccurate/Solved') for w in r['warnings']),
            'solver warning steps')
    check_close(value, history[-1], 'last objective', 1e-9, 1e-10)
    increments = np.diff(history)/np.maximum(abs(history[:-1]),1e-12)
    end = stops[-1]
    require(end['it']==len(increments) and end['threshold']==1e-4 and end['cap']==200
            and (len(increments)==200 or increments[-1]<1e-4)
            and np.all(increments[:-1]>=1e-4), 'relative stopping')
    check_close(end['residual'], increments[-1], 'last relative residual', 1e-10, 1e-10)
    require(end['reason']==('relative_improvement' if increments[-1]<1e-4 else 'configured_iteration_cap'),
            'outer reason')
    require(len(stops)==(1 if nr else 2 if n=='TwoStage' else len(history)), 'stop count')
    for stop in stops[:-1]:
        require(0<=stop['it']<=stop['cap']==100000 and stop['threshold']==1e-6
                and stop['backtracks']>=0 and stop['residual']>=0
                and (stop['residual']<=1e-6 or stop['it']==100000)
                and stop['reason']==('gradient_tolerance' if stop['residual']<=1e-6
                                     else 'configured_iteration_cap'), 'phase stopping')
    if nr:
        check_close(p, phases[k], 'unused phase', 2e-14, 0)
    else:
        grad = criterion(x, p, P)[1] if n=='TwoStage' else rate_gradient(x, p, V)[1]
        check_close(float(np.linalg.norm(grad)), stops[-2]['residual'], 'final gradient', 1e-9, 1e-9)
    d = r['diagnostics']
    flags = dict(physical_constraint_pass=actual['feasible'],
                 convergence_pass=bool(increments[-1] < 1e-4 and all(a['residual'] <= 1e-6 for a in stops[:-1])),
                 solver_primal_pass=0 <= d['reported_primal'] <= 1e-5,
                 qt_sdr_bound_pass=0 <= d['reported_bound'] <= 1e-5)
    require(flags==r['checks'] and d['max_unit_modulus_squared_error']<=1e-12
            and d['min_nhu_margin']>=-1e-5 and d['max_tx_power']<=100*(1+1e-5)
            and d['min_qt_lower_margin']>=-1e-5 and d['max_qt_bound_error']<=1e-5
            and d['max_gradient_error']<1e-8, 'retained numerical gates')


def verify_point(f, bank, sample_data):
    x,ph,P,_ = inputs(f)
    u,b = f['U'],f['satellite_db']
    chosen, observed, metrics = {}, {}, {}
    for lang in LANGS:
        data = bank[lang]
        records = data['records']
        require(data['same_case']==6*b//10+u and data['reference_used_in_design'] is False, 'case ID')
        for r in records:
            verify_record(x,P,ph,r,lang)
        sel = fixed_designs(records,u)
        require({n:r['start_id'] for n,r in sel.items()} == data['chosen'], 'selection')
        require({k:all(t['checks'][k] for t in records) for k in GATES} == data['gates'], 'all-start status')
        require(set(sample_data[lang]) == set(sel), 'MC coverage')
        for n,r in sel.items():
            chosen[lang,n] = r
            observed[lang,n] = sample_data[lang][n]
        metrics[lang] = dict(starts=len(records), passed=sum(all(r['checks'].values()) for r in records),
                             warnings=sum(len(r.get('warnings',[])) for r in records),
                             qt_steps=sum(len(r.get('solver',[])) for r in records),
                             phase_endpoints=sum(len(r.get('stops',[None]))-1 for r in records), designs={})
    results, series = paired(x,chosen,observed)
    for (lang,n),v in results.items():
        metrics[lang]['designs'][n] = v
    for n in SCHEMES:
        a,both = (metrics[lg]['designs'].get(n) for lg in LANGS)
        if a and both:
            c = series['matlab',n]-series['python',n]
            metrics['matlab']['designs'][n].update(paired_difference=float(c.mean()),
                paired_difference_se=float(c.std(ddof=1)/np.sqrt(1000)))
    return metrics


def point(folder):
    meta = read(folder/'summary.json')
    f = read(folder/'inputs.json')
    d = {l: read(folder/(l+'.json')) for l in LANGS}
    samples = {l: read(folder/(l+'-samples.json')) for l in LANGS}
    require(meta['index']==f['U']+6*f['satellite_db']//10 and meta['paper_pass'] is False, 'coordinate metadata')
    result = verify_point(f,d,samples)
    for lang in LANGS:
        for k in ('starts','passed','qt_steps','warnings','phase_endpoints'):
            require(meta['replay'][lang][k] == result[lang][k], 'count drift')
        for n,m in result[lang]['designs'].items():
            for k in ('selected_id','count','rate','se','empirical_ratio','sample_mean'):
                check_close(m[k],meta['replay'][lang]['designs'][n][k], 'metrics drift', 1e-9, 1e-11)
    return result


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    for folder in sorted(HERE.glob('case-??')):
        report = point(folder)
        print(folder.name, 'starts checked', sum(z0['starts'] for z0 in report.values()),
              'all gates', sum(z0['passed'] for z0 in report.values()),
              'rate samples', sum(1000*len(z0['designs']) for z0 in report.values()))
