"""Audit the public phase records and regenerate the comparison tables."""
import argparse
from collections import Counter
import csv
import io
import json
from pathlib import Path
from statistics import median

from search import (HERE, PROP, PROTOCOL, METHODS, COLUMNS, GRADIENT, AP_BLOCK,
                    BACKTRACKS, TOL, grid, channels, recover, probes, need, maximum, price)
import numpy as np

EPS = 1.e-6


def sheet(rows):
    stream = io.StringIO(newline='')
    w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow({k: format(v, '.14g') if isinstance(v, float) else v for k, v in r.items()})
    return stream.getvalue()


def stored(recs, tag, method):
    return json.loads((recs/f'{tag}-{method}.json').read_bytes())


def ref_data():
    with (PROP/'adjacent.csv').open(encoding='utf-8', newline='') as f:
        adj = {(a['case'],a['method']): a for a in csv.DictReader(f)
               if int(a['figure']) in (4,5) and a['method'] in METHODS}
    need(len(adj) == 72, 'all original comparisons')
    source = {}
    for file in sorted((PROP/'sphere/states').glob('multi-*.json')):
        for row in json.loads(file.read_bytes()):
            source[f"M{row['id']:03d}"] = row
    return adj, source


def endpoint(ch, method, rec):
    p = recover(ch, method, rec)
    need(abs(rec['gradient_inf']-maximum(p.grad)) < 1.e-7 and
         abs(rec['gradient_l2']-np.linalg.norm(p.grad)) < 1.e-7 and
         abs(rec['gap']-p.sol['gap']) < 1.e-7 and rec['dense_error'] < 1.e-6,
         'phase residual and upper interval')
    if p.ap:
        need(abs(rec['ap_max_block']-p.block_norm()) < 1.e-7, 'fixed-beam block gradient')
    balanced = (rec['gradient_inf'] <= GRADIENT and
                (not p.ap or rec['ap_max_block'] <= AP_BLOCK))
    need(rec['balanced'] == balanced, 'first-order diagnostic')
    return p


def history(item, name):
    cfg = item['settings']
    path = item['paths'][name]
    low = path['start']['value']
    accepted = [low]
    halves = 0
    last = None
    statuses = Counter()
    initial_gaps, gaps = [], []
    corrections = status_codes = attempts = adoptions = newton = 0
    mask = path['start']['active']
    changes = 0
    for row in path['trace']:
        z = dict(zip(COLUMNS, row, strict=True))
        stat = z['status']
        statuses[stat] += 1
        need(z['iteration'] == len(accepted) and z['halvings'] == halves < BACKTRACKS and
             0 < z['increment_max'] <= .60000001*(.5**halves), 'line search controls')
        halves += 1
        if z['lower'] is None:
            need(stat not in ('accept','reject','unclosed'), 'missing interval')
            continue
        gap = (z['upper']-z['lower'])/max(1.,z['upper'])
        closed = -1.e-9 <= gap <= TOL
        need(z['gt'] <= cfg['limit']+1.e-8 and z['max_power'] <= cfg['power']+1.e-7
             and z['lower'] > 0 and z['gradient_inf'] >= 0, 'step feasibility')
        need(abs(gap-z['gap']) < 1.e-12 and (stat=='unclosed') != closed, 'interval test')
        gaps.append(gap)
        corrected = z['initial_gap'] is not None
        old_gap = gap
        if z['face']:
            face = z['face']
            old_gap = (face['upper']-face['lower'])/max(1.,face['upper'])
            attempts += 1
            need(1 <= len(face['trials']) <= 2, 'power support choices')
            for trial in face['trials']:
                newton += trial['iterations']
                if trial['status']=='adopt':
                    need(abs(trial['value']-z['lower']) < 1.e-9 and
                         abs(trial['upper']-z['upper']) < 1.e-9 and gap < old_gap,
                         'power correction selection')
                    adoptions += 1
        initial_gaps.append(z['initial_gap'] if corrected else old_gap)
        corrections += int(corrected)
        status_codes += int(z['price_status'] != 0)
        if stat == 'accept':
            need(closed and z['lower'] > low, 'monotone accepted step')
            last, low, halves = z, z['lower'], 0
            accepted.append(low)
            changes += int(mask != z['active_mask'])
            mask = z['active_mask']
    stop = path['stop']
    need(len(accepted)-1 == path['accepted'] <= item['cap']
         and len(path['trace']) <= 2*item['cap'] and abs(path['end']['value']-low) < 1.e-10
         and stop in ('steps','gradient','no_direction','proposals','backtrack'), 'path length')
    need(path['end']['balanced'] == (stop=='gradient'), 'declared stop')
    if last:
        need(abs(path['end']['upper']-last['upper']) < 1.e-10 and
             path['end']['active']==last['active_mask'], 'last accepted step')
    if stop == 'steps':
        need(path['accepted'] == item['cap'], 'step cap')
    if stop == 'proposals':
        need(len(path['trace']) == 2*item['cap'], 'proposal cap')
    if stop == 'backtrack':
        need(halves == BACKTRACKS, 'backtrack cap')
    out = dict(seed=name, start=accepted[0], first_upper=path['start']['upper'],
               start_inf=path['start']['gradient_inf'], end=low, upper=path['end']['upper'],
               gain=low-accepted[0], end_inf=path['end']['gradient_inf'],
               gradient_pass=path['end']['balanced'], stop=stop, accepted=path['accepted'],
               attempts=len(path['trace']), rejected=statuses['reject'], unclosed=statuses['unclosed'],
               failed=len(path['trace'])-sum(statuses[k] for k in ('accept','reject','unclosed')),
               corrected=corrections, nonzero_price_status=status_codes,
               faces=attempts, adopted=adoptions, newton=newton,
               largest_initial_gap=max(initial_gaps,default=0.), largest_gap=max(gaps,default=0.),
               mask_changes=changes)
    for j in (8,32,64):
        out[f'after_{j}'] = accepted[min(j,len(accepted)-1)]
    return out


def directions(point, saved, key, where):
    """Check gradient and both sides by fresh power optimizations."""
    replay = probes(point)
    for mode, q in saved.items():
        z = replay[mode]
        need(abs(q['fixed']-z['fixed']) < 5.e-7 and
             abs(q['expected']-z['expected']) < 5.e-7 and q['absolute'] < 5.e-7,
             'recomputed angular slope')
        for p, test in zip(q['repriced'],z['repriced'],strict=True):
            need(p['size'] == test['size'], 'finite difference probes')
            rec = dict(**key, state=where, direction=mode, step=p['size'],
                       predicted=q['expected'], lagrangian=q['fixed'], error=q['absolute'],
                       left=None, right=None, low=None, high=None, miss=None, mask_changed=None,
                       closed=False, repeated=None)
            if 'low' in p:
                credible = p['plus']['closed'] and p['minus']['closed']
                miss = max(0., p['low']-q['expected'], q['expected']-p['high'])
                rec.update(left=p['left'], right=p['right'], low=p['low'], high=p['high'],
                           mask_changed=p['changed'], miss=miss, closed=credible)
            if 'low' in p and 'low' in test:
                # Recovered angle vectors can switch active sets in an inner solve.
                error = max(abs(p[side]['lower']-test[side]['lower']) for side in ('plus','minus'))
                rec['repeated'] = error
                need(error < 2.e-6*max(1.,point.g), 'physical slope probe mismatch')
            yield rec


def endpoint_table(folder):
    archive = folder.resolve() == (HERE/'records').resolve()
    if archive:
        adj, source = ref_data()
    norm = []
    steps, rows, gradients = [], [], []
    caps = set()
    retained = {}
    for f, tag, cfg in grid():
        ch = channels(cfg, 'sphere')[0][0]
        for method in METHODS:
            key = dict(figure=f, limit=cfg.limit, case=tag, method=method)
            rec = stored(folder, tag, method)
            need(rec['settings'] == cfg.fields() and rec['protocol'] == PROTOCOL and
                 rec['method'] == method and rec['case'] == tag and rec['figure'] == f and
                 tuple(rec['columns']) == COLUMNS, 'scope')
            caps.add(rec['cap'])
            paths, take = rec['paths'], rec['selected']
            prior = rec['retained_source']
            need((rec['previous'] is None) == (cfg.limit == .01), 'first constraint')
            if archive:
                ref = adj[tag,method]
                need(prior == ref['selected_phase'], 'neighbor source')
                if rec['previous']:
                    prev = rec['previous']
                    need(prev['name']==ref['prior_phase'] and
                         abs(prev['lower']-float(ref['trial'])) < 1.e-6, 'neighbor trial')
            expected = {'own'} | ({'neighbor'} if prior != tag else set())
            if method != 'AP-AO':
                expected.add('ap')
            need(set(paths) == expected, 'initial phases')
            initials, finals = {}, {}
            for name, path in paths.items():
                anchor = prior if name=='neighbor' else tag
                origin = 'AP-AO' if name=='ap' else method
                if archive:
                    angle = np.asarray(source[anchor]['methods'][origin]['angles'])
                else:
                    anchor_row = stored(folder,anchor,origin)
                    angle = np.asarray(anchor_row['paths']['own']['start']['angles'])
                need(maximum(np.exp(1j*angle)-np.exp(1j*np.array(path['start']['angles']))) < 1.e-9,
                     'source phase')
                initials[name] = endpoint(ch, method, path['start'])
                finals[name] = endpoint(ch, method, path['end'])
                steps.append(dict(**key, **history(rec,name)))
            a = initials['own']
            b = initials.get('neighbor',a)
            end = finals[take]
            need(maximum(end.grad-np.array(rec['selected_gradient'])) < 1.e-7,
                 'all terminal gradient components')
            need(set(rec['face_check'])=={'primary','selected'} and
                 all(v['scaled'] < 1.e-6 for v in rec['face_check'].values()),
                 'active-equation directional test')
            if (f,method) in retained:
                tag0,lower0,phase0 = retained[f,method]
                prev = rec['previous']
                need(prev['name']==tag0 and abs(prev['gap']-(prev['upper']-prev['lower'])/
                     max(1.,prev['upper']))<1.e-12 and -1.e-9<=prev['gap']<=TOL, 'prefix certificate')
                trial = price(ch,method,phase0)
                need(trial.sol['certified'] and abs(trial.g-prev['lower'])<1.e-6 and
                     abs(trial.sol['upper']-prev['upper'])<2.e-6*max(1.,trial.g), 'reprice prefix')
                own_start = paths['own']['start']['value']
                keep = prev['lower']>own_start+1.e-9*max(1.,own_start)
                need(prior==(tag0 if keep else tag) and b.g>=lower0-1.e-6*max(1.,lower0),
                     'retained phase selection')
                if keep:
                    need(abs(b.g-trial.g)<1.e-6, 'neighbor phase transfer')
            else:
                need(prior==tag and rec['previous'] is None, 'initial budget')
            retained[f,method] = prior,b.g,b.x.phase
            if archive:
                need(abs(a.g-float(ref['fresh'])) < 1.e-6 and
                     abs(b.g-float(ref['retained'])) < 1.e-6, 'original scores')
            if archive and 'ap' in initials:
                old = source[tag]['methods'][method[:-2]+'PA']
                need(abs(initials['ap'].g-old['value']) < 1.e-6, 'MR at adaptive phase')
            need(max(p.g for p in finals.values()) <= end.g+1.e-8, 'retained best')
            for point, name in ((a,'primary'),(end,'selected')):
                gradients.extend(directions(point,rec['probes'][name],key,name))
            chosen = paths[take]['end']
            own = paths['own']['end']
            no_ap = max(v.g for k,v in finals.items() if k!='ap')
            all_pass = [key_ for key_,path in paths.items() if path['end']['balanced']
                         and path['end']['value'] >= chosen['value']-EPS]
            before = max(v.g for v in initials.values())
            first_bound = max(v.sol['upper'] for v in initials.values())
            extra = initials.get('ap')
            value = end.g
            need(value >= before-1.e-8, 'dominated initializer')
            row = dict(**key, main=a.g, retained=b.g, retained_from=prior,
                       ap_seed=extra.g if extra else None,
                       primary_refined=own['value'], no_extra_ap=no_ap,
                       selected=value, winner=take, upper=end.sol['upper'], gap=end.sol['gap'],
                       over_main=value-a.g, over_retained=value-b.g,
                       phase_only=value-before, over_input_upper=value-first_bound,
                       relative=value/a.g-1., primary_inf=maximum(a.grad), selected_inf=maximum(end.grad),
                       primary_ap=a.block_norm(), selected_ap=end.block_norm(),
                       primary_pass=a.balanced(), selected_pass=chosen['balanced'],
                       stop=paths[take]['stop'], near_pass=' '.join(all_pass), gt=end.sol['gt'],
                       jacobian_max=max(v['scaled'] for v in rec['face_check'].values()))
            row.update({f'watts_{j+1}':float(v) for j,v in enumerate(end.sol['power'])})
            row.update({f'sinr_{j+1}':float(v) for j,v in enumerate(end.sol['sinr'])})
            rows.append(row)
            norm.extend(p.record()['dense_error'] for p in [*initials.values(),*finals.values()])
    need(len(caps)==1 and len(rows)==72, 'uniform cap')
    return rows, steps, gradients, max(norm), caps.pop()


def summarize(rows, paths, checks, dense_error, cap):
    out = dict(settings=len(rows), attempts=len(paths), cap=cap, max_recovered_error=dense_error)
    out['max_repeated_difference'] = max((r['repeated'] for r in checks if r['repeated'] is not None), default=None)
    out['max_face_jacobian'] = max(q['jacobian_max'] for q in rows)
    out['winners'] = dict(Counter(r['winner'] for r in rows))
    out['stops'] = dict(Counter(r['stop'] for r in paths))
    out['selected_stops'] = dict(Counter(r['stop'] for r in rows))
    out['counts'] = {k:sum(r[k] for r in paths) for k in ('attempts','accepted','rejected',
                     'unclosed','failed','corrected','nonzero_price_status','mask_changes',
                     'faces','adopted','newton')}
    out['near_passing'] = sum(bool(r['near_pass']) for r in rows)
    out['max_initial_gap'] = max(r['largest_initial_gap'] for r in paths)
    out['max_trial_gap'] = max(r['largest_gap'] for r in paths)
    out['max_selected_gap'] = max(r['gap'] for r in rows)
    out['max_selected_gt_ratio'] = max(r['gt']/r['limit'] for r in rows)
    out['max_selected_watts'] = max(max(r[f'watts_{j}'] for j in range(1,4)) for r in rows)
    out['directions'] = len(checks)//2
    out['max_fixed_error'] = max(r['error'] for r in checks)
    out['differences'] = {}
    for h in (.001,.0001):
        probes_h = [r for r in checks if r['step'] == h]
        good = [r for r in probes_h if r['closed']]
        same = [r for r in good if not r['mask_changed']]
        out['differences'][str(h)] = dict(total=len(probes_h), closed=len(good),
            same=len(same), changed=len(good)-len(same),
            stable_excesses=sum(q['miss']>1.e-5 for q in same),
            worst_stable=max((q['miss'] for q in same), default=None),
            worst=max((q['miss'] for q in good), default=None))
    out['by_method'] = []
    for f in (4,5):
        for method in METHODS:
            group = [q for q in rows if q['method']==method and q['figure']==f]
            need(len(group)==12, 'complete group')
            stats = dict(figure=f, method=method,
                         over_main=sum(q['over_main']>EPS for q in group),
                         own_over_main=sum(q['primary_refined']-q['main']>EPS for q in group),
                         extra_ap_helped=sum(q['selected']-q['no_extra_ap']>EPS for q in group),
                         neighbor_helped=sum(q['no_extra_ap']-q['primary_refined']>EPS for q in group),
                         any_near_pass=sum(bool(q['near_pass']) for q in group),
                         over_retained=sum(q['over_retained']>EPS for q in group),
                         above_input_bounds=sum(q['over_input_upper']>EPS for q in group),
                         median_percent=100*median(q['relative'] for q in group),
                         min_relative=min(q['relative'] for q in group),
                         max_relative=max(q['relative'] for q in group),
                         min_grad=min(q['selected_inf'] for q in group),
                         max_grad=max(q['selected_inf'] for q in group),
                         max_initial_grad=max(q['primary_inf'] for q in group),
                         first_order=sum(q['selected_pass'] for q in group))
            if method=='AP-AO':
                stats['max_block_before'] = max(q['primary_ap'] for q in group)
                stats['max_block_after'] = max(q['selected_ap'] for q in group)
            stats['budget'] = []
            for column in ('start','after_8','after_32','after_64'):
                misses = [max(0.,q['selected']-max(p[column] for p in paths
                           if p['method']==method and p['case']==q['case'])) for q in group]
                stats['budget'].append(dict(stage=column, within_micro=sum(x<=EPS for x in misses),
                                            worst=max(misses)))
            out['by_method'].append(stats)
    out['decreases'] = []
    for f in (4,5):
        for method in METHODS:
            group = [q for q in rows if q['method']==method and q['figure']==f]
            for a,b in zip(group,group[1:]):
                if b['selected'] < a['selected']-EPS:
                    out['decreases'].append([a['case'],b['case'],method,b['selected']-a['selected']])
    out['changed_ranking'] = []
    for _, tag, _ in grid():
        a,b,c = [q for q in rows if q['case']==tag]
        for s,t in ((a,b),(a,c),(b,c)):
            def sign(k):
                z = s[k]-t[k]
                return int(z>EPS)-int(z < -EPS)
            if sign('main') != sign('selected'):
                out['changed_ranking'].append([tag,s['method'],t['method'],sign('main'),sign('selected')])
    return out


def fixed_beam(ch, p, key, stage):
    """All-phase upper bound for each AP user, fixing the transmitted beam vectors."""
    from angles import ap_objective
    from moments import inner, norm2
    need(p.ap, 'AP beams only')
    beam = p.sol['v']
    rows = []
    for k in range(ch.u):
        a = inner(beam,ch.a[:,k,None])
        d = inner(beam,ch.d[:,k,None])
        response = np.concatenate((d[...,None], a[...,None]*ch.cascade[:,k,None,:]), axis=2)
        main = response[:,k].copy()
        response[:,k] = 0.
        other = np.vstack((response.reshape(-1,ch.m+1), np.r_[ch.gd[k],ch.g[k]]))
        constant = 1.+ch.gv[k]+np.sum(ch.white[:,k,None]*norm2(beam)+ch.rank*abs(a)**2)
        A = main.conj().T@main
        B = other.conj().T@other
        B[0,0] += constant
        v = np.r_[1.,p.x.phase[k]]
        den = np.vdot(v,B@v).real
        level = np.vdot(v,A@v).real/den
        value, gradient = ap_objective(ch,beam,k)(v[1:])
        need(abs(level-value) < 1.e-9 and abs(level-p.sol['sinr'][k]) < 1.e-8,
             'single-user quadratic ratio')
        H = (A-level*B)/constant
        H = .5*(H+H.conj().T)
        z = v.conj()*(H@v)
        derivative = 2.*constant*z[1:].imag/den
        error = maximum(derivative-gradient)
        need(error < 1.e-8, 'angular derivative sign')
        prices = z.real
        eig = float(np.linalg.eigvalsh(H-np.diag(prices))[-1])
        # Floating-point allowance. This is not interval arithmetic.
        pad = 1.e-12*max(1.,np.linalg.norm(H,np.inf))
        shift = max(0.,eig)+pad
        bound = float(level+max(0.,sum(prices)+(ch.m+1)*shift))
        rows.append(dict(**key,state=stage,user=k+1,achieved=float(level),upper=bound,
                         excess=bound-float(level),gradient_norm=float(np.linalg.norm(derivative)),
                         derivative_error=error,diagonal_shift=shift))
    return rows



def validate_balance(ch, initial, entry):
    """Only residual improvements may survive a direct AP/Newton finish."""
    from block_finish import BLOCK, CYCLES, MARGIN, check_curvature, residual
    first = endpoint(ch,'AP-AO',initial)
    angle_error = check_curvature(first)
    start = first.g
    need(abs(start-entry['initial']) < 1.e-8 and abs(first.block_norm()-entry['first_block']) < 1.e-8
         and angle_error < 1.e-6 and entry['hessian_error'] < 1.e-6, 'AP finish start')
    target = max(GRADIENT,BLOCK)
    r, level = residual(first), start
    accepted = probes = moves = 0
    fail = None
    need(len(entry['trace']) <= CYCLES, 'cycle count')
    for i, trial in enumerate(entry['trace']):
        need(fail is None and trial['index'] == i+1 and len(trial['local']) == 6, 'AP trials')
        for path in trial['local']:
            need(0 <= path['moves'] <= 3 and path['moves'] <= path['probes'] <= 30
                 and path['gain'] >= -1.e-10 and path['after'] >= 0, 'AP phase update')
            probes += path['probes']
            moves += path['moves']
        if trial.get('failure'):
            fail = 'power'
            continue
        value, upper = trial['value'], trial['upper']
        gap = (upper-value)/max(1.,upper)
        need(abs(gap-trial['gap']) < 1.e-12 and trial['watts'] <= ch.cfg.power+1.e-7 and
             trial['gt'] <= ch.cfg.limit+1.e-8, 'AP price gap or resources')
        ratio = max(trial['block']/BLOCK,trial['gradient_inf']/GRADIENT)
        if not -1.e-9 <= gap <= TOL:
            fail = 'unclosed'
        elif value < entry['initial']-MARGIN*max(1.,entry['initial']):
            fail = 'lower'
        elif ratio >= r:
            fail = 'residual'
        need(bool(trial.get('accepted')) == (fail is None), 'residual acceptance')
        if not fail:
            accepted += 1
            r, level = ratio, value
    final = entry['final']
    last = endpoint(ch,'AP-AO',final)
    stop = 'gradient' if r <= 1. else fail or 'cycles'
    need(stop==entry['stop'] and (stop!='cycles' or accepted==CYCLES)
         and abs(last.g-level) < 1.e-8 and abs(residual(last)-r)*target < 1.e-8
         and maximum(last.grad-np.array(entry['gradient'])) < 1.e-8, 'AP balance endpoint')
    return dict(start=start, initial_block=entry['first_block'], initial_inf=maximum(first.grad),
                iterations=len(entry['trace']), accepted=accepted, stop=stop, phase_probes=probes,
                phase_moves=moves, final=last.g, upper=last.sol['upper'], gap=last.sol['gap'],
                change=last.g-start, final_block=last.block_norm(), final_inf=maximum(last.grad),
                hessian_error=entry['hessian_error'])


def ap_diagnostics(folder):
    rows = []
    cases = [(f,tag,cfg,stored(folder,tag,'AP-AO')) for f,tag,cfg in grid()]
    wide = folder.parent/'wide.json'
    if wide.exists():
        from search import designs
        [cfg] = [p for f,x,p in designs() if f==6 and x==45]
        extra = json.loads(wide.read_bytes())
        need(extra['settings']==cfg.fields() and extra['case']=='M054' and extra['method']=='AP-AO'
             and extra['protocol']==PROTOCOL,
             'additional aperture')
        history(extra,'own')
        cases.append((6,'M054',cfg,extra))
    eqfile = folder.parent/'equilibria.json'
    balanced = []
    stages = ['primary','selected']
    entries = {}
    if eqfile.exists():
        raw = json.loads(eqfile.read_bytes())
        entries = {q['name']:q for q in raw}
        need(len(raw)==len(entries) and set(entries)=={tag for _,tag,_,_ in cases}, 'AP control set')
        stages.append('rebalanced')
    for f,tag,cfg,rec in cases:
        ch = channels(cfg,'sphere')[0][0]
        first = rec['paths']['own']['start']
        final = rec['paths'][rec['selected']]['end']
        controls = [('primary',first),('selected',final)]
        if entries:
            q = entries[tag]
            need(f == q['figure'], 'AP control figure')
            balanced.append(dict(figure=f,case=tag,**validate_balance(ch,final,q)))
            controls.append(('rebalanced',q['final']))
        for stage,point in controls:
            p = endpoint(ch,'AP-AO',point)
            rows.extend(fixed_beam(ch,p,dict(figure=f,case=tag),stage))
    stats = {}
    for stage in stages:
        q = [r for r in rows if r['state']==stage and r['figure'] in (4,5)]
        need(len(q)==144, 'all 6-user phase blocks')
        stats[stage] = dict(total=len(q),within_one_micro=sum(r['excess'] < 1.e-6 for r in q),
                            max_excess=max(r['excess'] for r in q),
                            max_angular=max(r['gradient_norm'] for r in q),
                            max_error=max(r['derivative_error'] for r in q))
    return rows,stats,balanced


def products(folder=HERE/'records'):
    rows, paths, grad, error, cap = endpoint_table(folder)
    blocks,stats,balanced = ap_diagnostics(folder)
    report = summarize(rows,paths,grad,error,cap)
    report['ap_blocks'] = stats
    products = {'results.csv':sheet(rows), 'paths.csv':sheet(paths), 'derivatives.csv':sheet(grad),
                'ap-blocks.csv':sheet(blocks), 'summary.json':report}
    if balanced:
        products['balance.csv'] = sheet(balanced)
        report['balance'] = dict(count=len(balanced), stops=dict(Counter(r['stop'] for r in balanced)),
                                 max_change=max(abs(r['change']) for r in balanced),
                                 max_hessian_error=max(r['hessian_error'] for r in balanced),
                                 max_block=max(r['final_block'] for r in balanced),
                                 max_inf=max(r['final_inf'] for r in balanced))
    import switches
    marks,trials,counts = switches.study(folder,grad)
    report['activity'] = counts
    if marks:
        products['switches.csv'] = sheet(marks)
        products['switch-trials.json'] = json.dumps(trials,separators=(',',':'),allow_nan=False)+'\n'
    return products


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--records', type=Path, default=HERE/'records')
    cli.add_argument('--out', type=Path, help='new destination for audited tables')
    args = cli.parse_args()
    data = products(args.records)
    if args.out:
        args.out.mkdir(parents=True)
        for filename, content in data.items():
            with (args.out/filename).open('x',encoding='utf-8',newline='\n') as file:
                if isinstance(content,str):
                    file.write(content)
                else:
                    json.dump(content,file,allow_nan=False,indent=2)
                    file.write('\n')
    print(json.dumps(data['summary.json'],allow_nan=False,indent=2))
