"""Independent setting and endpoint accounting for the elevation experiment.

Only Python's standard library is needed to reconstruct these summaries.
"""
from collections import Counter
import csv
import io
import json
import math
from statistics import median

TAGS = ('tilted', 'A', 'B')
COMPARISONS = (('A', 'tilted'), ('B', 'tilted'), ('B', 'A'))
MULTI = ('AP-NoRIS', 'MR-S-NoRIS', 'MR-TTS-NoRIS', 'AP-AO',
         'MR-S-PA', 'MR-TTS-PA', 'MR-S-TS', 'MR-TTS-TS')
SINGLE = ('AP-AO', 'MR-TTS-TS')
METRICS = ('minimum', 'sum_rate')
POWER_TOL = 2.e-7
VOTE_TOL = 1.e-7
BACKOFF = .999999


def need(ok, message):
    if not ok:
        raise ValueError(message)


def table(rows):
    out = io.StringIO(newline='')
    fields = list(rows[0])
    writer = csv.DictWriter(out, fieldnames=fields, lineterminator='\n')
    writer.writeheader()
    for row in rows:
        need(list(row) == fields, 'table columns')
        writer.writerow({k: format(v, '.13g') if isinstance(v, float) else v
                         for k, v in row.items()})
    return out.getvalue().encode()


def json_bytes(obj):
    return (json.dumps(obj, allow_nan=False, indent=2)+'\n').encode()


def rate(x):
    return math.fsum(math.log2(1.+z) for z in x)


def site_rows(info, native):
    need(info['heights_m'] == {'A': [6., 6.], 'B': [1.5, 6.]}, 'user and corner heights')
    need(info['leo_slots'] == 240 and info['other_sources'] == 1 and
         info['segments_per_site'] == 6291 and info['gt_segments'] == 241 and
         abs(info['gt_clearance_m']) < 1.e-8 and info['gt_min_projection_m'] > 0.,
         'GT tangent limit and segment counts')
    for tag in TAGS[1:]:
        fields = info['phase_controls'][tag]
        need(fields['rays'] == dict(direct=1440, protected=240, incident=36000, geo=150, final=150),
             'actual ray counts')
        errors = fields['max_abs_phase_rad']
        need(max(errors.values()) < .017 and errors['geo'] < .00013 and
             errors['final'] < 1.e-6, 'finite-length phase control')
    output = []
    for i, rec in enumerate(info['sites']):
        tag, user = TAGS[1+i//6], 1+i%6
        need((tag, user) == (rec['profile'], rec['user']), 'site')
        cosines = rec['ray_dot']
        checks = [rec[k+'_m'] for k in ('direct', 'incident', 'terminal', 'frame', 'support')]
        need(min(checks) > 0. and checks[-1] <= min(checks)+1.e-8, 'physical shell')
        need(len(rec['weights']) == len(cosines) == len(rec['leo_factor']) == 4 and
             abs(sum(rec['weights'])-1.) < 1.e-12 and min(rec['weights']) >= 0.
             and abs(math.hypot(*rec['normal'])-1.) < 1.e-12, 'angular witnesses')
        gap = rec['upper']-min(rec['leo_factor'])
        need(abs(gap) < 1.e-11 and abs(min(rec['leo_factor'])-rec['lower']) < 1.e-12 and
             min(rec['outgoing'], rec['smallest_incoming'], rec['smallest_outgoing'],
                 rec['lower'], rec['geo_factor']) > 0., 'positive angular optimum')
        hu, hp = info['heights_m'][tag]
        output.append(dict(profile=tag, user=user, user_m=hu, corner_m=hp, range_m=rec['range_m'],
                           lowest_user_leo_dot=min(cosines), obtuse=sum(v < 0. for v in cosines),
                           minimum_factor=rec['lower'], upper_factor=rec['upper'], difference=gap,
                           geo_factor=rec['geo_factor'], max_relative_shift=rec['max_factor_shift'],
                           direct_m=checks[0], incident_m=checks[1], terminal_m=checks[2],
                           frame_m=checks[3], support_m=checks[4]))
    need(len(output) == 12 and any(v['obtuse'] for v in output[6:]), 'site coverage')
    pair = info['B_vs_A']
    need(native['backoff'] == BACKOFF, 'same safety factor')
    need(pair['comparisons'] == 600 and len(pair['rows']) == 6 and
         all(q['user'] == i+1 and len(q['corner_rad']) == 4 and
             max(abs(z) for z in q['corner_rad']) <= q['max_abs_rad']+1.e-12 and
             q['max_abs_rad'] <= math.pi
             for i, q in enumerate(pair['rows'])) and abs(pair['rows'][2]['corner_rad'][1]) < 1.e-8
         and max(native['gauge_error_rad'], pair['max_residual_rad']) < 1.e-5,
         'relative phase under the change of height')
    for tag in TAGS[1:]:
        n = native[tag]
        need(n['arrays'] == [24]*5 and n['threshold_checks'] == 384*6 and
             min(n['padded_slack']) > 0. and n['geometry_error_m'] < 1.e-6 and
             n['certificate_error'] < 1.e-8 and n['factor_error'] < 1.e-8 and
             n['rate_error'] < 5.e-5 and min(n['min_clearance_m']) > 0. and
             n['pattern_error'] < 1.e-8 and
             n['obtuse'] == sum(v['obtuse'] for v in output if v['profile'] == tag), 'MATLAB replay')
    return output


def template(pos):
    """Independent order of the archived labels for the two factor values."""
    if pos < 24:
        db, lim = (20, 0)[pos//12], pos%12+1
        return 'M', (35 if db else 55)+lim-1, db, lim/100., 0., 4, 4
    k = pos-24
    db, lim = 20*(k//48), k%48//4+1
    rows, cols = ((6, 8), (4, 12))[k%2]
    return 'S', k, db, lim/100., (1.25, 2.5)[k%4//2], rows, cols


def verify_grid(row, pos, tag):
    shape, key, db, limit, lat, nr, nc = template(pos)
    multiple = shape == 'M'
    p = row['settings']
    expect = dict(leo_db=db, ground_db=10., limit=limit, single=lat, cells=25,
                  power=50. if multiple else 150., signed=True)
    if lat and nr == 4:
        expect['antenna_rows'] = 4
    need(row['id'] == key and p == expect and row['profile'] == tag and
         row['key'] == shape+f'{key:03d}' and row['attempts'] == 3, 'operating point')
    need(set(row['methods']) == set(MULTI if multiple else SINGLE), 'beam families')
    return nr, nc


def trial_check(row, label, m, totals):
    info = m.get('control')
    if info is None:
        need(label.endswith(('NoRIS', 'PA')), 'method without a phase search')
        totals['pa_power_steps'] += int(label.endswith('PA'))
        return '', ''
    t = info['trials']
    need([z['seed'] for z in t] == [0, 1, 2], 'initial phase order')
    for x in t:
        solved = x['failed'] == 0
        need(solved == (0. <= x['residual'] <= 1.e-6), 'phase tolerance')
        accepted = solved and x.get('relative', 0.) < 1.e-5 and x['max_power_gap'] <= POWER_TOL
        # In the historical protocol the final power bracket was closed
        # separately. The raised designs require it at every step.
        need(accepted == x['ok'] or (row['profile'] == 'tilted' and not x['ok']),
             'phase stop flag')
    winner = max(t, key=lambda z: (z['ok'], z['value']))
    need(all(winner[k] == info[k] for k in ('steps', 'calls', 'failed', 'residual', 'max_power_gap')),
         'winning diagnostics')
    prior = m.get('price_correction', {}).get('initial_value', m['value'])
    need(winner['seed'] == info['winner'] and abs(winner['value']-prior) < 1.e-8,
         'multistart selection')
    totals['starts'] += len(t)
    totals['unsettled'] += sum(not x['ok'] for x in t)
    totals['unsettled_selected'] += int(not winner['ok'])
    totals['phase_solutions'] += 1
    if label == 'AP-AO':
        totals['alternations'] += sum(x['outer'] for x in t)
        totals['max_final_ap_gradient'] = max(totals['max_final_ap_gradient'],
                                             info['endpoint_phase_gradient'])
        totals['ap_gap_maximum'] = max(totals['ap_gap_maximum'],
                                       max(x['max_power_gap'] for x in t))
        totals['ap_unclosed_starts'] += sum(x['max_power_gap'] > POWER_TOL for x in t)
    else:
        totals['mr_gap_maximum'] = max(totals['mr_gap_maximum'],
                                       max(x['max_power_gap'] for x in t))
        totals['mr_unclosed_starts'] += sum(x['max_power_gap'] > POWER_TOL for x in t)
    if row['profile'] != 'tilted':
        for rec, path in zip(t, row['history'][label], strict=True):
            gaps = path['gaps']
            values = path['values']
            need(len(gaps) == len(values) == rec.get('outer', 2)
                 and max(gaps) == rec['max_power_gap'] and min(gaps) >= -1.e-9
                 and max(gaps) <= POWER_TOL and min(values) > 0.
                 and values[-1] == rec['value'], 'fixed-phase brackets')
            totals['phase_power_steps'] += len(gaps)
            if label == 'AP-AO':
                need(len(values) >= 2 and len(values) <= 100 and
                     all(b >= a-1.1e-6*max(1., b) for a, b in zip(values, values[1:])),
                     'AP sequence')
                delta = abs(values[-1]-values[-2])/max(values[-2], 1.e-8)
                need(abs(delta-rec['relative']) < 1.e-11 and
                     (delta < 1.e-5 or len(values) == 100), 'AP stopping criterion')
                if rec is winner:
                    need(values == info['progress'], 'selected trajectory')
    return winner['seed'], int(winner['ok'])


def price_check(row, counts):
    lp = row['pricing']
    need(lp['iterations'] == lp['positive']+lp['zero'], 'LP accounting')
    counts['zero_lp_steps'] += lp['zero']
    counts['capped_lp_calls'] += len(lp['capped'])
    if row['profile'] == 'tilted':
        return
    for seed in row['direct_initialization'].values():
        need(seed['closed'] and -1.e-9 <= seed['gap'] <= POWER_TOL, 'direct seed')
        counts['initial_power_steps'] += 1
    for key, items in row['corrections'].items():
        for event in items:
            variants = event['records']
            chosen = variants[event['chosen']]
            need(not variants['initial']['closed'] and chosen['closed'] and
                 chosen['feasible'] >= variants['initial']['feasible']-1.e-8 and
                 max(x['feasible'] for x in variants.values()) <=
                 min(x['upper'] for x in variants.values())+1.e-8, 'price repairs')
            counts['repairs'] += 1
            if key == 'AP-AO':
                path = row['history'][key][event['seed']]
                need(path['values'][event['step']-1] == chosen['feasible'], 'AP repair')
                counts['ap_repairs'] += 1
                if event['chosen'] == 'balanced':
                    need(row['settings']['single'] and
                         set(event['witnesses']) == {'initial', 'balanced'}, 'repair witnesses')
                    for name, policy in event['witnesses'].items():
                        need(policy['value'] == variants[name]['feasible'] and
                             policy['upper'] == variants[name]['upper'] and
                             policy['certified'] == (name == 'balanced'), 'repaired endpoints')
                    left, right = 0., 1.
                    for j, trial in enumerate(event['sequence']):
                        r = float(j) if j < 2 else .5*(left+right)
                        a, b = trial['gt_load'], trial['power_load']
                        need(r == trial['gt_weight'] and trial['scatter'] < 2.e-11 and
                             abs(r*a+(1.-r)*b-1.) < 1.e-6 and
                             trial['feasible'] <= trial['upper']+1.e-8, 'single price step')
                        if a > b:
                            left = r
                        else:
                            right = r
                    need(trial['gap'] == chosen['gap'] and trial['feasible'] == chosen['feasible']
                         and trial['upper'] == chosen['upper'], 'last balanced step')
                    counts['balanced_repairs'] += 1


def endpoints(bank, tag, native):
    need(len(bank) == native['cases'] == 120 and native['endpoints'] == 384 and
         len(native['maxima']) == 7 and max(native['maxima']) < 5.e-4, 'native coverage')
    # Inflate the observed worst errors slightly to cover serialization and
    # elementary function rounding. This is not a propagation uncertainty set.
    individual, minimum, _, power, gt, _, _ = (v*(1.+1.e-9)+1.e-12 for v in native['maxima'])
    counts, out = Counter(), []
    for position, row in enumerate(bank):
        nr, nc = verify_grid(row, position, tag)
        price_check(row, counts)
        s = row['settings']
        for label in MULTI if not s['single'] else SINGLE:
            p = row['methods'][label]
            best, stopped = trial_check(row, label, p, counts)
            z = p['sinr']
            need(len(z) == 6 and min(z) > individual and min(z) == p['value'] and
                 len(p['power']) == (1 if s['single'] else 3), 'physical totals')
            gap = (p['upper']-min(z))/max(1., p['upper'])
            need(abs(gap-p['gap']) < 1.e-12 and p['certified'] and
                 -1.e-9 <= gap <= POWER_TOL, 'fixed-angle endpoint')
            peak, leak = max(p['power']), p['gt']
            ps = s['power']-BACKOFF*(peak+power)
            gs = s['limit']-BACKOFF*(leak+gt)
            need(0. < peak <= s['power']+1.e-7 and 0. <= leak <= s['limit']+1.e-8 and
                 min(ps, gs) > 0., 'power margins')
            out.append(dict(profile=tag, case=row['key'], method=label, leo_db=s['leo_db'],
                            gt_limit=s['limit'], per_sat_w=s['power'], satellites=len(p['power']),
                            latitude=s['single'],
                            rows=nr, columns=nc, selected=best, stop=stopped,
                            minimum=min(z), sum_rate=rate(z), fixed_upper=p['upper'], gap=gap,
                            peak_power_w=peak, gt=leak, backed_power_slack_w=ps, backed_gt_slack=gs,
                            minimum_lower=BACKOFF*(min(z)-minimum), minimum_upper=min(z)+minimum,
                            sum_rate_lower=rate(BACKOFF*(a-individual) for a in z),
                            sum_rate_upper=rate(a+individual for a in z),
                            **{f'sinr_{k+1}': v for k, v in enumerate(z)}))
    need(len(out) == 384 and counts['starts'] == 792 and counts['phase_solutions'] == 264,
         '120 configurations per height')
    if tag != 'tilted':
        need(counts['phase_power_steps'] == counts['alternations']+864 and
             counts['initial_power_steps'] == 264, 'AP and MR power calls')
    stats = {k: counts[k] for k in ('starts', 'phase_solutions', 'alternations', 'unsettled',
             'unsettled_selected', 'zero_lp_steps', 'capped_lp_calls')}
    for key in ('ap_gap_maximum', 'ap_unclosed_starts', 'mr_gap_maximum', 'mr_unclosed_starts'):
        stats[key] = counts[key]
    stats['missed'] = [
        dict(case=row['key'], method=name, selected=m['control']['winner'],
             seeds=[x['seed'] for x in m['control']['trials'] if not x['ok']])
        for row in bank for name, m in row['methods'].items()
        if 'control' in m and not all(x['ok'] for x in m['control']['trials'])
    ]
    if tag != 'tilted':
        need(counts['pa_power_steps'] == 48, 'MR on the selected AP phases')
        stats['balanced_repairs'] = counts['balanced_repairs']
        need(native['intermediate_policies'] == 2*counts['balanced_repairs'] and
             max(native['intermediate_maxima']) < 5.e-4 and
             native['intermediate_rate_error'] < 5.e-5, 'MATLAB intermediate policy replay')
        for key in ('phase_power_steps', 'initial_power_steps', 'pa_power_steps', 'repairs', 'ap_repairs'):
            stats[key] = counts[key]
    stats.update(endpoints=len(out), max_final_ap_gradient=counts['max_final_ap_gradient'],
                 power_margin=min(v['backed_power_slack_w'] for v in out),
                 gt_margin=min(v['backed_gt_slack'] for v in out),
                 worst_relative_gap=max(v['gap'] for v in out))
    return out, stats


def votes(lhs, rhs):
    values = {}
    for metric in METRICS:
        a = lhs[metric]
        b = rhs[metric]
        change = a/b-1.
        lo = lhs[metric+'_lower']-rhs[metric+'_upper']
        hi = lhs[metric+'_upper']-rhs[metric+'_lower']
        values[metric+'_left'] = a
        values[metric+'_right'] = b
        values[metric+'_percent'] = 100.*change
        values[metric+'_vote'] = 'higher' if change > VOTE_TOL else 'lower' if change < -VOTE_TOL else 'tie'
        values[metric+'_floor'] = lo
        values[metric+'_ceiling'] = hi
        values[metric+'_check'] = 'higher' if lo > 0. else 'lower' if hi < 0. else 'overlap'
    return values


def height_pairs(points):
    items = []
    for a, b in COMPARISONS:
        for x, y in zip(points[a], points[b], strict=True):
            labels = ('case', 'method', 'leo_db', 'gt_limit', 'satellites', 'latitude', 'rows', 'columns')
            need(all(x[k] == y[k] for k in labels), 'matched geometry')
            items.append(dict(left=a, right=b, **{k: x[k] for k in labels}, **votes(x, y)))
    return items


def architecture(points):
    items = []
    for tag in TAGS:
        pool = points[tag]
        for a in pool:
            if a['latitude'] or a['method'] not in SINGLE:
                continue
            for lat in (1.25, 2.5):
                candidates = [b for b in pool if b['latitude'] == lat and
                              all(a[k] == b[k] for k in ('method', 'leo_db', 'gt_limit'))]
                need([b['rows'] for b in candidates] == [6, 4], 'two single-spacecraft apertures')
                best = max(candidates, key=lambda b: b['minimum'])
                for b in candidates:
                    need(b['rows']*b['columns'] == 3*a['rows']*a['columns'] == 48 and
                         b['per_sat_w'] == 3*a['per_sat_w'] == 150., 'equal resources')
                    items.append(dict(profile=tag, multi=a['case'], single=b['case'], latitude=lat,
                                      rows=b['rows'], columns=b['columns'], method=a['method'],
                                      leo_db=a['leo_db'], gt_limit=a['gt_limit'],
                                      best_minimum=int(b is best), **votes(a, b)))
    need(len(items) == 576, 'all architecture pairs')
    old = {(z['multi'], z['single'], z['method']): z for z in items if z['profile'] == 'tilted'}
    for z in items:
        ref = old[z['multi'], z['single'], z['method']]
        for metric in METRICS:
            for label, suffix in [('vote', '_flip'), ('check', '_separated_flip')]:
                key = metric+'_'+label
                z[metric+suffix] = int({ref[key], z[key]} == {'higher', 'lower'})
    return items


def tally(items):
    result = dict(total=len(items))
    for key in METRICS:
        labels = Counter(row[key+'_vote'] for row in items)
        safe = Counter(row[key+'_check'] for row in items)
        values = [row[key+'_percent'] for row in items]
        result[key] = dict(higher=labels['higher'], tie=labels['tie'], lower=labels['lower'],
                           separated_higher=safe['higher'], separated_lower=safe['lower'],
                           unresolved=safe['overlap'], smallest_percent=min(values),
                           median_percent=median(values), largest_percent=max(values))
        if key+'_flip' in items[0]:
            result[key]['flips'] = sum(z[key+'_flip'] for z in items)
            result[key]['separated_flips'] = sum(z[key+'_separated_flip'] for z in items)
    return result


def summary(info, native, banks):
    sites = site_rows(info, native)
    points, stats = {}, {}
    for tag in TAGS:
        points[tag], stats[tag] = endpoints(banks[tag], tag, native[tag])
    pair = height_pairs(points)
    arch = architecture(points)
    change, cooperation = {}, {}
    for a, b in COMPARISONS:
        subset = [x for x in pair if x['left'] == a and x['right'] == b]
        groups = {'all': tally(subset)}
        for key in ('M', 'S'):
            samples = [z for z in subset if z['case'].startswith(key)]
            groups[key] = tally(samples)
            for method in MULTI if key == 'M' else SINGLE:
                groups[key+' '+method] = tally([q for q in samples if q['method'] == method])
        change[a+' over '+b] = groups
    for tag in TAGS:
        family = [i for i in arch if i['profile'] == tag]
        cooperation[tag] = dict(all=tally(family),
                                near=tally([i for i in family if i['latitude'] == 1.25]),
                                far=tally([i for i in family if i['latitude'] == 2.5]),
                                stronger=tally([i for i in family if i['best_minimum']]))
    for tag in TAGS[1:]:
        stop = [z for z in sites if z['profile'] == tag]
        stats[tag].update(obtuse_rays=sum(z['obtuse'] for z in stop),
                          hull_clearance=min(z['support_m'] for z in stop),
                          frame_clearance=min(z['frame_m'] for z in stop),
                          worst_certificate=max(abs(z['difference']) for z in stop),
                          max_factor_shift=max(z['max_relative_shift'] for z in stop))
    report = dict(new_cases=240, new_endpoints=768, control_cases=120, control_endpoints=384,
                  backoff=BACKOFF, relative_tie=VOTE_TOL, profiles=stats,
                  effects=change, cooperation=cooperation)
    return {'summary.json': json_bytes(report), 'sites.csv': table(sites),
            'performance.csv': table([x for tag in TAGS for x in points[tag]]),
            'height-effects.csv': table(pair), 'architecture.csv': table(arch)}
