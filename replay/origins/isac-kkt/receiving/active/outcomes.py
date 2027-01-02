"""Verify every matched start, endpoint and retention, then tabulate paired effects."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path

import numpy as np

from positions import BASE, PS, controls, references, rows, need, near
from direct import (direct, GUARD, MATERIAL, TOL, CHANGE, FLOOR, mask, stable, status,
                    probes, normal_test)
from audit_direct import csv_output, high_precision, write_all
from obstruction import BINARY, disallowed
from follow import ROLES, STOP, endpoint_name, search_name, CAP
from openings import propose


def summary_pair(a):
    return float(np.mean(a)), float(np.std(a, ddof=1)/math.sqrt(len(a)))


def parse_records(data, p):
    n = len(data)
    size = p.m*(p.m+p.k)
    def field(name):
        return np.array([float(r[name]) for r in data])
    def block(name):
        return np.stack([field(name+str(k)) for k in range(size)], axis=1)
    w = (block('real')+1j*block('imag')).reshape(n,p.m,p.m+p.k)
    a = np.zeros((n,6))
    a[:, :3] = np.stack([field(k) for k in ('x','y','z')], axis=1)
    return w, np.ones((n,36),complex), a


def proposals(i, root, endpoints, x, states):
    """Reproduce the direct-only interval decisions and the excluded-angle pairs."""
    records = disallowed(i, x, states)[0]
    need((root / 'tests'/f'walls-{i:03d}.csv').read_text(encoding='utf-8') == csv_output(records),
         'same diagnostic zeros')
    roots = {r['seed']:r for r in records if r['selected']}
    actual = [r for _,r in propose(direct(x), states)]
    need((endpoints / search_name(i)).read_text(encoding='utf-8') == csv_output(actual),
         'same physical interval selection')
    open_ = {r['seed']:r for r in actual if r['selected']}
    return roots, open_, actual


def verify(i, kind, root, x, states, choices, old):
    data = rows(root / endpoint_name(kind, i))
    ids = [int(r['seed']) for r in data]
    need(ids == sorted(choices) and all(int(r['id'])==i for r in data), 'matched endpoints')
    take = np.array(ids)-1
    raw = x.subset(take)
    new = direct(raw)
    w, t, a = (v[take].copy() for v in states)
    for n, (seed,r) in enumerate(zip(ids,data,strict=True)):
        point = choices[seed]
        param = 'position' if kind=='physical' else ('center' if kind=='band' else 'neighbor')
        index = int(r['start_axis'])
        need(index==point['axis'] and float(r['start_angle'])==point[param], 'start provenance')
        a[n,index-1] = point[param]
    init = new.channels(a)
    need(stable(new,init).all(), 'admissible physical initial mask')
    if kind!='physical':
        need(np.all(stable(raw,raw.channels(a))==(kind!='band')), 'old veto at initialization')
    initial = new.metrics(w, new.field(init,t))
    need(min(initial['overlap'])>FLOOR and min(initial['inv'])>0., 'valid starting pattern')
    terminal = parse_records(data, PS[i])
    d = status(new,terminal)
    full = mask(raw.channels(terminal[2]))
    # No old center test is used to decide eligibility here. Legacy probes
    # are present only to compare the old mask against the direct mask.
    prior = dict(rays=full, utility=d['utility'], side=d['side'])
    check, _ = probes(raw, new, terminal, prior, d)
    cert = normal_test(new, terminal[2], d)
    angles, weak = high_precision(i, raw, terminal, d)
    risky = {r['seed'] for r in angles if r['clearance']<=0. or not r['agrees']}
    risky.update(r['seed'] for r in weak if r['decimal_margin']<=0.)
    marked = [dict(method=kind, **r) for r in angles if r['seed'] in risky]
    result = {k:v.copy() for k,v in old.items()}
    accepted = np.zeros(x.size, dtype=bool)
    gain = d['utility']-old['utility'][take]
    for j, r in enumerate(data):
        seed = ids[j]
        near(float(r['initial']),initial['utility'][j],1.e-9)
        near(float(r['before']),old['utility'][seed-1],1.e-9)
        near(float(r['gain']),gain[j],1.e-9)
        near(float(r['score']),d['utility'][j],1.e-9)
        need(d['utility'][j] >= initial['utility'][j]-1.e-9 and int(r['exit']) in STOP.values()
             and 0<=int(r['steps'])<=CAP, 'monotone accepted steps and explicit exit')
        for k in ('rate','nmse','utility','A','B','T1','T2','c','w','rotation','ordinary',
                  'branch','slack','side'):
            near(float(r[k]),d[k][j],1.e-8)
        for k in ('moved','valid','old_valid','switch','old_switch','micro','old_micro',
                  'tick','old_tick','clear'):
            near(float(r[k]),float(check[k][j]),1.e-9)
        near(float(r['bridge']),float(min(abs(full[j,-2:]))),1.e-12)
        near(float(r['fit']),cert['fit'][j],1.e-8)
        near(float(r['charge']),cert['charge'][j],1.e-8)
        independent = cert['side'][j] <= TOL and max(check['micro'][j],check['tick'][j])<=CHANGE
        need(independent==int(r['independent']) and (seed not in risky)==int(r['safe']),
             'independent projection and clearance')
        take_new = gain[j]>MATERIAL and check['clear'][j] and independent and seed not in risky
        need(take_new==int(r['promote']), 'incumbent or checked endpoint')
        accepted[seed-1] = take_new
        if take_new:
            for k in result:
                result[k][seed-1] = d[k][j]
    need(np.all(result['utility']>=old['utility']), 'incumbent always retained')
    return result, accepted, data, gain, marked


def setting_summary(i, role, start, package, cost):
    after, adopted, data, gain, _ = package
    p = PS[i]
    stat = dict(id=i, role=role, m=p.m, users=p.k, dbm=p.dbm, channels=100, starts=len(data),
                initial_gain=sum(float(r['initial'])>float(r['before'])+MATERIAL for r in data),
                steps=sum(int(r['steps']) for r in data),
                tested=sum(int(r['trials']) for r in data),
                rejected=sum(int(r['blocked']) for r in data),
                near_bridge=sum(int(r['near_bridge']) for r in data),
                blocked_by_bridge=sum(int(r['exposed']) for r in data),
                taken_from_band=sum(int(r['selected_exposed']) for r in data),
                clear=sum(int(r['clear']) for r in data),
                ordinary=sum(float(r['ordinary'])<=TOL for r in data),
                unsafe=sum(1-int(r['safe']) for r in data),
                improved=int(np.sum(gain>MATERIAL)), promoted=int(np.sum(adopted)),
                opportunity=float(np.max(gain)), physical_interval_trials=cost)
    for name, code in STOP.items():
        stat['exit_'+name] = sum(int(r['exit'])==code for r in data)
    for k in ('utility', 'rate', 'nmse'):
        stat['old_'+k] = float(np.mean(start[k]))
        stat[k], stat[k+'_se'] = summary_pair(after[k])
        stat['delta_'+k], stat['delta_'+k+'_se'] = summary_pair(after[k]-start[k])
    need(np.max(abs(after['rate']-p.rho*after['nmse']-after['utility'])) < 1.e-9,
         'retained metric decomposition')
    stat['rate_down'] = int(np.sum(after['rate']<start['rate']-MATERIAL))
    stat['error_up'] = int(np.sum(after['nmse']>start['nmse']+MATERIAL))
    return stat


def difference(i, packages, a, b):
    a_state, a_used, a_rows, a_raw, _ = packages[a]
    b_state, b_used, b_rows, b_raw, _ = packages[b]
    need([r['seed'] for r in a_rows]==[r['seed'] for r in b_rows], 'paired channel ids')
    raw = a_raw-b_raw
    diff = a_state['utility']-b_state['utility']
    center, se = summary_pair(diff)
    start = np.array([float(x['initial'])-float(y['initial'])
                      for x,y in zip(a_rows,b_rows,strict=True)])
    if b=='legacy':
        need(np.max(abs(start))<1.e-10, 'identical old-permitted starting pose')
    return dict(id=i, a=a, b=b, paired=len(a_rows),
                max_start_gap=float(np.max(abs(start))),
                terminal_up=int(np.sum(raw>MATERIAL)), terminal_down=int(np.sum(raw< -MATERIAL)),
                max_terminal_gap=float(np.max(abs(raw))),
                switched=int(np.sum(a_used!=b_used)),
                kept_up=int(np.sum(diff>MATERIAL)), kept_down=int(np.sum(diff< -MATERIAL)),
                max_kept_gap=float(np.max(abs(diff))), kept_mean=center, kept_se=se)


def totals(items):
    count = ('channels','starts','initial_gain','steps','tested','rejected','near_bridge',
             'blocked_by_bridge','taken_from_band','clear','ordinary','unsafe','improved',
             'promoted','physical_interval_trials','exit_ordinary','exit_no_step',
             'exit_budget','exit_roundoff','rate_down','error_up')
    result = {k:sum(int(r[k]) for r in items) for k in count}
    for k in ('utility','rate','nmse'):
        result['mean_delta_'+k] = float(np.mean([r['delta_'+k] for r in items]))
    result['max_trial_gain'] = max(r['opportunity'] for r in items)
    return result


def compare_totals(items):
    result = {k:sum(int(r[k]) for r in items) for k in
              ('paired','terminal_up','terminal_down','switched','kept_up','kept_down')}
    for k in ('max_start_gap','max_terminal_gap','max_kept_gap'):
        result[k] = max(r[k] for r in items)
    result['kept_mean'] = float(np.mean([r['kept_mean'] for r in items]))
    return result


def evidence(root=BASE, endpoints=BASE):
    from plot_effects import svg
    table = references()[0]
    summary, contrasts, flags, demonstrations = [], [], [], []
    for i in BINARY:
        x, states = controls(i, root, table)
        old = status(direct(x), states)
        old = {k:old[k] for k in ('rate','nmse','utility')}
        roots, opened, plan = proposals(i, root, endpoints, x, states)
        packages = {}
        for role in ROLES:
            source = opened if role=='physical' else roots
            bundle = verify(i,role,endpoints,x,states,source,old)
            packages[role] = bundle
            flags.extend(bundle[4])
            cost = sum(r['tested'] for r in plan) if role=='physical' else 0
            summary.append(setting_summary(i,role,old,bundle,cost))
        for a,b in [('neighbor','legacy'),('band','neighbor')]:
            contrasts.append(difference(i, packages, a, b))
        for seed,r in roots.items():
            if r['gain'] <= MATERIAL:
                continue
            candidate = dict(id=i, seed=seed, axis=r['axis'], move=r['move'],
                             original=old['utility'][seed-1], zero_gain=r['gain'],
                             neighbor_gain=r['neighbor_gain'])
            for key in ROLES:
                scores = packages[key][0]
                candidate[key+'_delta'] = scores['utility'][seed-1]-candidate['original']
            demonstrations.append(candidate)
    report = dict(settings=len(BINARY), channels=100*len(BINARY), cap=CAP,
                  methods={k:totals([z for z in summary if z['role']==k]) for k in ROLES},
                  contrasts={k:compare_totals([z for z in contrasts if z['a']==k])
                             for k in ('neighbor','band')})
    fields = ['method','id','seed','column','b','numpy','decimal','clearance','agrees']
    products = {'comparison.csv':csv_output(summary),
                'paired.csv':csv_output(contrasts),
                'examples.csv':csv_output(demonstrations),
                'precision.csv':csv_output(flags, fields),
                'comparison.json':json.dumps(report,allow_nan=False,indent=2)+'\n',
                'effects.svg':svg(summary)}
    return report, products


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs',type=Path,default=BASE)
    parser.add_argument('--endpoints',type=Path,default=BASE)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    result, files=evidence(args.inputs,args.endpoints)
    if args.output:
        write_all(args.output,files)
    else:
        for filename,body in files.items():
            need((BASE / filename).read_text(encoding='utf-8')==body,
                 'local reference mismatch: '+filename)
    print(json.dumps(result, indent=2))
