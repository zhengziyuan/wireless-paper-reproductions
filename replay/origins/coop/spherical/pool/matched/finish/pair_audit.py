"""Reconstruct all matched controls, compare independent architecture pairs."""
from collections import Counter
import json
import math
from statistics import median
from terminal_angles import (AP, FAST, HERE, MATCHED, METHODS, POLICY, STEPS,
                             BACKTRACKS, MAX_ANGLES, MAX_BLOCKS, Path, channels,
                             check_metrics, differential_test, need, np, recover,
                             selected, short, tight, write)
from audit_finish import fixed_beam_bounds, trace
from close_angles import Channel, decode, fields, finite, maximum, AP_BLOCK, GRADIENT
from matched import SAFETY
from matched_report import validate
from transfer import ROOT, input_rows, load
from score import name

DROP = 1.e-7


def rate(row):
    return math.fsum(math.log2(1.+x) for x in row['sinr'])


def strict(rec, method, cfg):
    """One scaling of powers. The noise and external interference are unchanged."""
    raw, _ = fields(cfg, 'sphere')
    direct = [Channel(cfg, d, raw) for d in (False, True)]
    corr, _ = finite(cfg)
    scaled = dict(rec, coeff=SAFETY*np.asarray(rec['coeff']))
    a, upper, watts, gt = decode(scaled, {method: scaled}, method, cfg, direct, corr)
    w, t = float(cfg.power-max(watts)), float(cfg.limit-gt)
    fraction = a/np.asarray(rec['sinr'])
    need(min(w, t) > 0. and min(fraction) >= SAFETY-1.e-9 and max(fraction) <= 1.+1.e-9
         and abs(upper-rec['upper']) < 1.e-8 and 0. < min(a) <= upper, 'scaled physical design')
    return float(min(a)), rate({'sinr': a}), w, t


def check_update(entry, update, cfg, ch, method):
    src = entry['endpoint']
    p = recover(ch, method, src)
    need(tight(p) and p.balanced() == (update is None), 'same early exit')
    if update is None:
        return src
    rec = update['endpoint']
    trace(update, src, rec)
    need(0 <= update['angles'] <= MAX_ANGLES and 0 <= update['blocks'] <= MAX_BLOCKS
         and (method == AP or update['blocks'] == 0) and update['replay'] < 1.e-8,
         'equal caps')
    need(update['counts']['calls'] <= BACKTRACKS*(update['angles']+update['blocks']),
         'backtracking cap')
    need(update['counts'].get('local_tests', 0) <= 6*3*10*update['blocks'],
         'fixed beam tests')
    need(abs(update['initial']['value']-p.g) < 1.e-8
         and abs(update['initial']['gradient']-maximum(p.grad)) < 2.e-10, 'source')
    pre = differential_test(p)
    need(max(abs(v-update['before'][k]) for k, v in pre.items()) < 1.e-8,
         'prior shift check')
    return rec


def check_roles(families=MATCHED, folder=HERE, lineage=True, export=None):
    """Rebuild selected controls before computing rates, ratios or plot points."""
    cfgs, sets, roles = selected(families)
    report = json.loads((folder/'updates.json').read_bytes())
    updates = {(q['case'], q['method']): q for q in report['updates']}
    need(report['policy'] == POLICY and report['roles'] == 240
         and len(updates) == len(report['updates']) and updates.keys() <= roles.keys(),
         'policy or repeated index')
    observed = Counter()
    peak = Counter()
    proposals = input_rows('joint') if lineage else None
    original = proposals['finite'] if lineage else load(ROOT)
    summaries, display = {}, {}
    if export is not None:
        export.mkdir(parents=True, exist_ok=False)
    for group in sets:
        if lineage:
            # Recover the offer labels and the original 60/84 selection, with
            # no use of the unequal-budget library of optimized joint controls.
            records = validate(group, cfgs, proposals)
            need(len(records) == 24, 'first-stage provenance')
        packet = []
        cached = {}
        for item in group['points']:
            key, m = pair = item['case'], item['method']
            cfg = cfgs[key]
            if key not in cached:
                cached[key] = channels(cfg)[0]
            ch = cached[key]
            old = item['endpoint']
            source = original[key]['methods'][m]
            update = updates.get(pair)
            rec = check_update(item, update, cfg, ch, m)
            nominal_error = max(check_metrics(cfg, {m: v}) for v in (old, rec))
            original_error = check_metrics(cfg, {m: source})
            point = recover(ch, m, rec)
            diff = differential_test(point)
            gradient = maximum(point.grad)
            block = point.block_norm()
            need(tight(point) and point.balanced() and diff['maximum'] <= GRADIENT
                 and (block is None or block <= AP_BLOCK), 'terminal angular criteria')
            if update is not None:
                need(max(abs(v-update['after'][k]) for k, v in diff.items()) < 1.e-8,
                     'final shift check')
            if point.ap:
                bound, _, _ = fixed_beam_bounds(point)
                peak['ap_fixed_beam_bound'] = max(peak['ap_fixed_beam_bound'], bound)
            for label, value in [('source_error', original_error),
                                 ('metric_error', nominal_error), ('gradient', gradient),
                                 ('ap_block', block or 0.), ('shift_error', diff['shift']),
                                 ('hessian_error', diff.get('curvature', 0.))]:
                peak[label] = max(peak[label], value)
            safe, safe_sum, reserve_w, reserve_gt = strict(rec, m, cfg)
            union = max(item['upper'], rec['upper'])
            gap = (union-safe)/max(1., union)
            need(0. <= gap <= 2.e-7 and safe <= rec['value']+1.e-9
                 and rec['value'] >= old['value']-3.e-12*max(1., old['value']),
                 'extended finite menu')
            before = item['design']['steps']
            cnt = update['counts'] if update else {}
            display.setdefault(cfg, dict(id=int(key[1:]), methods={}))['methods'][m] = rec
            row = dict(case=key, method=m, family=group['id'], first=60, second=84,
                       local_cap=STEPS, local_trial_cap=2*STEPS,
                       local_trials=before['tried'], local_accepted=len(before['path']),
                       local_exit=before['exit'], start_pass=int(update is None),
                       selected_stage=item['chosen'][0], selected_case=item['chosen'][1],
                       selected_method=item['chosen'][2], last_slots=1,
                       angle_cap=MAX_ANGLES, block_cap=MAX_BLOCKS if m == AP else 0,
                       angle_steps=update['angles'] if update else 0,
                       block_steps=update['blocks'] if update else 0,
                       block_tests=cnt.get('local_tests', 0), trial_cap_per_step=BACKTRACKS,
                       last_trials=cnt.get('calls', 0),
                       last_accepted=len(update['path']) if update else 0,
                       newton_steps=cnt.get('newton_steps', 0),
                       general=cnt.get('general', 0), unclosed=cnt.get('no_interval', 0),
                       last_exit=update['exit'] if update else 'passed_at_entry',
                       all_trials=before['tried']+cnt.get('calls', 0), final_pass=1,
                       three_start=source['value'], three_start_sum=rate(source),
                       previous=old['value'], previous_sum=rate(old),
                       final=rec['value'], sum_rate=rate(rec),
                       change=rec['value']-old['value'], initial_upper=item['upper'],
                       fixed_upper=rec['upper'], menu_upper=union, strict_lower=safe,
                       strict_sum=safe_sum, menu_gap=gap, reserve_w=reserve_w, reserve_gt=reserve_gt,
                       gradient=rec['control']['gradient'], block=rec['control']['block'],
                       original_gradient=old['control']['gradient'],
                       original_block=old['control']['block'])
            summaries[pair] = row
            observed['terminals'] += 1
            observed['initial_pass'] += row['start_pass']
            observed['updated'] += int(update is not None)
            observed['coordinates'] += point.grad.size
            if export is not None:
                # The two MATLAB slots hold pre-finish and post-finish
                # controls. Selection scores stay in their original fields.
                packet.append(dict(case=key, method=m, design=dict(
                    first=item['design']['first'], endpoint=short(old)),
                    final=item['final'], endpoint=short(rec)))
        if export is not None:
            base = {k: group[k] for k in ('id', 'settings', 'cases', 'attempts')}
            write(export/f"family-{group['id']:02d}.json", dict(
                base, points=packet, profile='matched-angle-replay',
                endpoint_slots=['selected_after_84', 'final_after_local']))
    need(observed['terminals'] == 240 and observed['updated'] == len(updates)
         and len(display) == 120, 'all controls')
    return cfgs, sets, summaries, display, dict(coverage=dict(observed), maxima=dict(peak))


def signs(r):
    return 1 if r > 1. else -1 if r < 1. else 0


def compare_pairs(cfgs, summaries):
    """Derive the 192 pairs from physical fields, without a plot index."""
    def tag(key, method):
        q = cfgs[key]
        return (q.leo_db, q.ground_db, q.limit, q.cells, method)

    multi = {}
    for key, method in summaries:
        if not cfgs[key].single:
            t = tag(key, method)
            need(t not in multi, 'unique reference architecture')
            multi[t] = key
    need(len(multi) == 48, 'two methods for 24 multi settings')
    rows = []
    for key, method in summaries:
        cfg = cfgs[key]
        if not cfg.single:
            continue
        mate = multi[tag(key, method)]
        ref = cfgs[mate]
        need(3*ref.power == cfg.power == 150. and cfg.counts[2] == 3*ref.counts[2] == 48
             and cfg.limit == ref.limit and cfg.ground_db == ref.ground_db == 10,
             'antenna, budget and interference match')
        a, b = summaries[mate, method], summaries[key, method]
        x, y = a['final'], b['final']
        lo = a['strict_lower']/b['menu_upper']
        hi = a['menu_upper']/b['strict_lower']
        order = 1 if lo > 1. else -1 if hi < 1. else 0
        need(0. < lo <= x/y <= hi and (not order or order == signs(x/y)), 'ratio enclosure')
        r = a['sum_rate']/b['sum_rate']
        safe = a['strict_sum']/b['strict_sum']
        rows.append(dict(multi=mate, single=key, method=name(method),
                         latitude=cfg.single, rows=cfg.antenna_shape[0], leo_db=cfg.leo_db,
                         limit=cfg.limit, three_start=a['three_start']/b['three_start'],
                         previous=a['previous']/b['previous'], multi_final=x, single_final=y,
                         minimum_ratio=x/y, ratio_low=lo, ratio_high=hi, order=order,
                         three_start_sum=a['three_start_sum']/b['three_start_sum'],
                         previous_sum=a['previous_sum']/b['previous_sum'],
                         sum_multi=a['sum_rate'], sum_single=b['sum_rate'], sum_ratio=r,
                         sum_order=signs(r), strict_sum_ratio=safe,
                         pre_trials_multi=a['local_trials'], pre_trials_single=b['local_trials'],
                         last_trials_multi=a['last_trials'], last_trials_single=b['last_trials']))
    rows.sort(key=lambda r: tuple(r[k] for k in ('leo_db', 'method', 'latitude', 'rows', 'limit')))
    need(len(rows) == 192, 'all geometry pairs')
    return rows


def comparisons(cfgs, sets, summaries):
    """Report all ordered threshold pairs for both metrics, including tiny drops."""
    trials = []
    for group in sets:
        for m in METHODS:
            for i, first in enumerate(group['cases']):
                a = summaries[first, m]
                for j, second in enumerate(group['cases'][i+1:], i+1):
                    b = summaries[second, m]
                    scale = cfgs[second].limit/cfgs[first].limit
                    x = b['final']-a['final']
                    y = b['sum_rate']-a['sum_rate']
                    # The older menus are common; the final local opportunity
                    # can supply a different extra command at each threshold.
                    need(a['previous'] <= b['initial_upper']+1.e-8 and
                         b['previous'] <= scale*a['initial_upper']+1.e-8, 'shared menu')
                    trials.append(dict(family=group['id'], method=m, low=first, high=second,
                                       lower_limit=cfgs[first].limit,
                                       upper_limit=cfgs[second].limit, adjacent=int(j == i+1),
                                       previous_diff=b['previous']-a['previous'], diff=x,
                                       sum_diff=y, min_drop=int(x < -DROP*max(1., a['final'])),
                                       sum_drop=int(y < -DROP*max(1., a['sum_rate'])),
                                       low_minus_upper=a['strict_lower']-b['menu_upper'],
                                       high_minus_scaled=b['strict_lower']-scale*a['menu_upper']))
    need(len(trials) == 1320 and sum(t['adjacent'] for t in trials) == 220,
         'all comparable controls')
    return trials


def ratio_steps(pairs):
    """Monotone component values need not imply a monotone ratio."""
    data = []
    for a, b in zip(pairs, pairs[1:]):
        if any(a[k] != b[k] for k in ('leo_db', 'method', 'rows', 'latitude')):
            continue
        need(abs(b['limit']-a['limit']-.01) < 1.e-12, 'paired thresholds')
        data.append(dict(label=a['method'], low_multi=a['multi'], high_multi=b['multi'],
                         low_single=a['single'], high_single=b['single'],
                         leo_db=a['leo_db'], latitude=a['latitude'], rows=a['rows'],
                         low=a['limit'], high=b['limit'],
                         ratio_step=b['minimum_ratio']-a['minimum_ratio'],
                         sum_ratio_step=b['sum_ratio']-a['sum_ratio'],
                         crossing=int(a['order'] != b['order']),
                         sum_crossing=int(a['sum_order'] != b['sum_order'])))
    need(len(data) == 176, '16 setting sequences')
    return data


def describe(result, summaries, pairs, trials, steps):
    rows = list(summaries.values())
    totals = {k: sum(r[k] for r in rows) for k in (
        'first', 'second', 'local_trials', 'local_accepted', 'angle_steps', 'block_steps',
        'block_tests', 'last_trials', 'last_accepted', 'newton_steps', 'general',
        'unclosed', 'all_trials', 'final_pass')}
    result.update(totals=totals,
                  updated_by_method=dict(Counter(r['method'] for r in rows if not r['start_pass'])),
                  last_exits=dict(Counter(r['last_exit'] for r in rows)),
                  safety=SAFETY, min_power_margin=min(r['reserve_w'] for r in rows),
                  min_gt_margin=min(r['reserve_gt'] for r in rows),
                  max_strict_gap=max(r['menu_gap'] for r in rows),
                  max_menu_gap=max(abs(r['menu_upper']-r['final'])/max(1., r['menu_upper'])
                                   for r in rows),
                  min_change=min(r['change'] for r in rows),
                  max_change=max(r['change'] for r in rows),
                  exceeds_prior_menu=sum(r['strict_lower'] > r['initial_upper'] +
                                         1.e-9*max(1., r['initial_upper']) for r in rows),
                  slight_decreases=[(r['case'], r['method'], r['change'])
                                    for r in rows if r['change'] < 0.])
    result['ratios'] = dict(total=len(pairs),
        undecided=sum(not r['order'] for r in pairs),
        changed_from_previous=sum(signs(r['previous']) != signs(r['minimum_ratio']) for r in pairs),
        changed_from_three_start=sum(signs(r['three_start']) != signs(r['minimum_ratio']) for r in pairs),
        sum_changed_from_previous=sum(signs(r['previous_sum']) != r['sum_order'] for r in pairs),
        sum_changed_from_three_start=sum(signs(r['three_start_sum']) != r['sum_order'] for r in pairs),
        strict_sum_disagreements=sum(signs(r['strict_sum_ratio']) != r['sum_order'] for r in pairs),
        min_ratio_decreases=sum(r['ratio_step'] < 0. for r in steps),
        sum_ratio_decreases=sum(r['sum_ratio_step'] < 0. for r in steps),
        crossings=sum(r['crossing'] for r in steps), sum_crossings=sum(r['sum_crossing'] for r in steps))
    for latitude in (1.25, 2.5):
        q = [r for r in pairs if r['latitude'] == latitude]
        need(len(q) == 96, 'latitude coverage')
        values = [r['minimum_ratio'] for r in q]
        result['ratios'][str(latitude)] = dict(
            multi=sum(r['order'] > 0 for r in q), single=sum(r['order'] < 0 for r in q),
            median=median(values), low=min(values), high=max(values),
            sum_multi=sum(r['sum_order'] > 0 for r in q),
            sum_single=sum(r['sum_order'] < 0 for r in q))
    example, = [r for r in pairs if r['multi'] == 'M045' and r['single'] == 'S088'
                and r['method'] == name(FAST)]
    result['M045_S088'] = example
    result['thresholds'] = {}
    for key, test in [('all', trials), ('adjacent', [t for t in trials if t['adjacent']])]:
        result['thresholds'][key] = dict(tests=len(test),
            raw_min_drops=sum(t['diff'] < 0. for t in test),
            raw_sum_drops=sum(t['sum_diff'] < 0. for t in test),
            min_drops=sum(t['min_drop'] for t in test), sum_drops=sum(t['sum_drop'] for t in test),
            smallest_min_step=min(t['diff'] for t in test),
            smallest_sum_step=min(t['sum_diff'] for t in test),
            low_minus_upper=max(t['low_minus_upper'] for t in test),
            high_minus_scaled=max(t['high_minus_scaled'] for t in test))
    return result
