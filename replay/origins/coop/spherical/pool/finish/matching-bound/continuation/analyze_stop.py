"""Check each stored MR-TTS command and compare budgets on all 120 settings."""
import argparse
import csv
import io
import json
import math
from pathlib import Path

import numpy as np
from freeze_sign import (CASES, HERE, MODEL, FAST, GROUP, channel, source, capture, screen,
                         cost, maxabs, need, commands, passes, pending, read, record)
from probe_sign import physical_check, probes


def table(rows):
    s = io.StringIO()
    out = csv.DictWriter(s, fieldnames=tuple(rows[0]), lineterminator='\n')
    out.writeheader()
    for row in rows:
        out.writerow({k: format(v, '.16g') if isinstance(v, float) else v
                      for k, v in row.items()})
    return s.getvalue()


def rows(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def archive():
    """Historical inputs appear only after both phases of the search."""
    cfg, first, _ = source()
    family = MODEL.parent.parent / 'matched'
    paired = {}
    for path in sorted(family.glob('family-*.json')):
        for entry in json.loads(path.read_bytes())['points']:
            if entry['method'] == FAST:
                need(entry['case'] not in paired, 'duplicate historical matched case')
                paired[entry['case']] = entry['endpoint']
    for entry in json.loads((family / 'finish/updates.json').read_bytes())['updates']:
        if entry['method'] == FAST:
            paired[entry['case']] = entry['endpoint']
    signed = {}
    for path in sorted((MODEL / 'refinements').glob('proof-*.json')):
        for entry in json.loads(path.read_bytes()):
            need(entry['id'] not in signed, 'duplicate historical sign case')
            signed[entry['id']] = entry['search']
    old = {r['case']: r for r in rows(MODEL / 'signs.csv')}
    strict = {r['case']: r for r in rows(MODEL / 'interval/roles.csv')}
    need(set(paired) == set(signed) == set(old) == set(strict) == set(CASES), 'full archive')
    return {k: (cfg[k], first[k]['methods'][FAST], paired[k], signed[k], old[k], strict[k])
            for k in CASES}


def better(names, pool):
    """Strict comparison of measured, equally backed-off minima. First wins ties."""
    return max(names, key=lambda label: pool[label]['lower'])


def qualified(names, pool):
    """Best sign command also meeting the stationarity gate, when one exists."""
    names = list(names)
    tested = [k for k in names if passes(pool[k])]
    if not tested:
        return dict(qualified=None, qualified_loss=None, qualified_grad=None)
    k = better(tested, pool)
    loss = pool[better(names, pool)]['lower'] - pool[k]['lower']
    return dict(qualified=k, qualified_loss=loss, qualified_grad=pool[k]['grad'])


def code(mask, kind):
    return ('r' if kind == 'returned' else 'b') + format(mask, '02d')


def save_commands(pool, run, prefix=''):
    choices = []
    for kind, cmd in commands(run):
        name = prefix + code(run['mask'], kind)
        need(name not in pool, 'duplicate control')
        pool[name] = cmd
        choices.append(name)
    return choices


def field_checks(f, tag, label, x):
    err = physical_check(f, x)
    fresh = capture(f, np.asarray(x['angles']))
    diff = max(abs(x['beta'] - fresh['beta']), abs(x['legacy'] - fresh['legacy']),
               abs(x['bound'] - fresh['bound']), maxabs(np.asarray(x['coeff']) - fresh['coeff']))
    need(diff < 1.e-6 and abs(x['lower'] - fresh['lower']) <= 2.e-8 and
         x['streams'] == fresh['streams'] and x['active'] == fresh['active'] and
         abs(x['grad'] - fresh['grad']) < 1.e-8 and
         abs(x['gradient_error'] - fresh['gradient_error']) < 1.e-8 and
         passes(fresh) == passes(x),
         'reprice discrepancy for ' + tag + ' ' + label)
    rays = [dict(id=tag, label=label, **q) for q in probes(f, x)]
    prices = np.asarray(x['price'])
    row = dict(id=tag, label=label, passed=int(passes(x)), regular=int(x['regular']),
               beta=x['beta'], physical=x['nominal'], dual=x['dual'],
               dual_minus_beta=x['dual'] - x['beta'], bound=x['bound'], near=x['near'],
               lower=x['lower'], rate=x['rate'], spread=x['spread'],
               weakest=x['weakest'], tie1e9=x['tie1e9'],
               **{f'sinr{i+1}': v for i, v in enumerate(x['sinr'])},
               peak_W=max(x['watts']), GT=x['gt'], margin_W=x['margin_W'],
               margin_GT=x['margin_GT'], streams=x['streams'], active=x['active'],
               price_GT=float(prices[0]), condition=x['condition'], face_error=x['face_error'],
               inactive_gap=x['inactive_gap'], price_error=x['price_error'],
               grad=x['grad'], legacy=x['legacy'], gradient_error=x['gradient_error'],
               axis=x['axis'], max_field_error=err, reprice_error=diff)
    return row, rays


def earlier(f, a, b, signed, ref):
    old = {}
    for kind, data, power in [('pool', a, 'coeff'), ('matched', b, 'coeff'),
                               ('signed', signed, 'powers')]:
        key = 'original' if kind == 'pool' else kind
        x = f.at(data['angles']).physical(data[power])
        need(abs(x['lower'] - float(ref[key])) < 2.e-8 and
             abs(x['rate'] - float(ref[key + '_rate'])) < 2.e-8, 'retained archive control')
        old[kind] = x
    need(abs(max(x['lower'] for x in old.values()) - float(ref['lower'])) < 2.e-8,
         'previous common lower bound')
    # The prior signed search stored a control only for the overall winner.
    x = capture(f, np.asarray(signed['angles']))
    need(abs(x['beta'] - signed['nominal']) < 2.e-8 and
         maxabs(np.asarray(x['coeff']) - signed['powers']) < 1.e-6 and
         abs(x['legacy'] - signed['gradient']) < 1.e-8, 'old winner reproducibility')
    return old, x



def compare_stage(tag, pool, h, extra):
    mask = h['mask']
    start = code(mask, h['seed'])
    seed = pool[start]
    new = save_commands(pool, h, start + '-')
    extra[start] = new
    top = better([start] + new, pool)
    x, y = h['returned'], pool[top]
    need(abs(h['initial'] - seed['beta']) < 1.e-8 and
         abs(h['best'] - record(h)['beta']) < 1.e-8 and
         h['best'] + 1.e-8 >= max(x['beta'], h['initial']),
         'extra-step initialization and best trial')
    delta = max(pool[k]['near'] for k in new) - seed['dual']
    return dict(id=tag, seed=start, mask=mask, status=h['status'], iters=h['iterations'],
                calls=h['calls'], message=h['message'], returned_pass=int(passes(x)),
                before=seed['beta'], returned=x['beta'], best_nominal=h['best'],
                before_grad=seed['grad'], returned_grad=x['grad'],
                returned_delta=x['beta'] - seed['beta'], reported_error=h['reported'] - x['beta'],
                nominal_floor_delta=delta, old_lower=seed['lower'], kept=top, lower=y['lower'],
                kept_delta=y['lower'] - seed['lower'], kept_grad=y['grad'], kept_pass=int(passes(y)))


def compare_start(tag, rank, h, hist, variants, extended, pool):
    mask = h['mask']
    same = mask == hist['code']
    returned = variants[0]
    x = pool[returned]
    after = pool[extended.get(returned, variants)[0]]
    additions = [u for label in variants for u in extended.get(label, [])]
    before = better(variants, pool)
    kept = better(variants + additions, pool)
    r = pool[kept]
    # Compare best reserved control, optimizer-returned control and highest
    # nominal objective independently. They need not be the same command.
    return dict(id=tag, rank=rank, mask=mask, old_mask=hist['code'],
                old_status=hist['status'], status=h['status'], old_iters=hist['iterations'],
                iters=h['iterations'], old_calls=hist['calls'], calls=h['calls'],
                old_initial=hist['initial'], initial=h['initial'],
                old_reported=hist['final'], reported=h['reported'], returned=x['beta'],
                old_best=hist['best'], best=h['best'],
                historical_delta=h['best'] - hist['best'] if same else None,
                reported_error=h['reported'] - x['beta'], trial_advantage=h['best'] - x['beta'],
                returned_grad=x['grad'], returned_pass=int(passes(x)),
                returned_lower=x['lower'], trial_grad=record(h)['grad'],
                start_lower=pool[before]['lower'], extra_runs=sum(k in extended for k in variants),
                post_grad=after['grad'], post_pass=int(passes(after)), post_returned=after['beta'],
                nominal_delta=after['beta'] - x['beta'], kept=kept, lower=r['lower'],
                kept_delta=r['lower'] - pool[before]['lower'], kept_grad=r['grad'],
                kept_pass=int(passes(r)), weakest=r['weakest'],
                **qualified(variants + additions, pool), message=h['message'])


def one_case(item, extra, historical, products):
    tag = item['id']
    cfg, a, b, signed, ref, strict = historical
    f = channel(cfg)
    # Recompute the *entire* sign screen, not only the winners.
    scores, _ = screen(f.ch)
    need(maxabs(np.asarray(scores) - item['scores']) < 2.e-8, 'sign screen replay')
    top = sorted(range(64), key=lambda i: (-item['scores'][i], i))[:3]
    need([h['mask'] for h in item['runs']] == top and len(signed['starts']) == 3,
         'selection by three highest scores')
    old, old_winner = earlier(f, a, b, signed, ref)
    order = list(old)
    prior = better(order, old)
    pool = {}
    variants = {}
    for h in item['runs']:
        need(abs(h['initial'] - item['scores'][h['mask']]) <= 1.e-10 and
             abs(h['best'] - record(h)['beta']) < 1.e-8 and
             h['best'] + 1.e-8 >= max(h['initial'], h['returned']['beta']),
             'initial and best price')
        variants[h['mask']] = save_commands(pool, h)
    base = list(pool)
    need(item['winner'] == max(item['runs'], key=lambda h: h['best'])['mask'],
         'best evaluated trial')
    first = next(record(h) for h in item['runs'] if h['mask'] == item['winner'])
    need(extra['id'] == tag and
         [(i, k) for i, k, _ in pending(item)] == [(h['mask'], h['seed']) for h in extra['runs']],
         'one continuation per failing distinct command within a start')
    extended = {}
    for h in extra['runs']:
        products['extensions'].append(compare_stage(tag, pool, h, extended))
    for rank, (h, hist) in enumerate(zip(item['runs'], signed['starts']), 1):
        products['starts'].append(compare_start(tag, rank, h, hist, variants[h['mask']],
                                                 extended, pool))

    for label, cmd in [('old-sign', old_winner), *pool.items()]:
        state, rays = field_checks(f, tag, label, cmd)
        products['controls'].append(state)
        products['probes'].extend(rays)
    fresh_name = better(base, pool)
    long_name = better(pool, pool)
    lo, hi = pool[fresh_name], pool[long_name]
    # Keep older families and all nominal records. Auxiliary diagnostic probes
    # never enter the candidate menu, even if one happens to score higher.
    full = dict(**old, **pool)
    pre = better(order + base, full)
    final = better(full, full)
    y = full[final]
    analytic = float(ref['upper'])
    rounded = float(strict['upper'])
    need(y['lower'] <= min(analytic, rounded) + 2.e-8, 'global comparisons')
    replay_phase = maxabs(np.exp(1j*np.asarray(signed['angles'])) -
                          np.exp(1j*np.asarray(first['angles'])))
    replay_power = maxabs(np.asarray(signed['powers']) - first['coeff'])
    all_counts = cost('freeze', [item])
    add_counts = cost('extra', [extra])
    robust_change = (max(q['near'] for q in pool.values()) - max(pool[k]['dual'] for k in base))
    return dict(id=tag, leo_dB=cfg.leo_db, limit=cfg.limit, latitude=cfg.single,
                rows=cfg.antenna_shape[0], sats=f.ch.j, budget_W=cfg.power,
                archive_mask=signed['code'], replay_mask=item['winner'],
                archive_beta=signed['nominal'], replay_beta=first['beta'],
                replay_delta=first['beta'] - signed['nominal'],
                phase_delta=replay_phase, coeff_delta=replay_power,
                archive_grad=old_winner['grad'], replay_grad=first['grad'],
                replay_lower=first['lower'], legacy_pool=old['pool']['lower'],
                legacy_matched=old['matched']['lower'], legacy_signed=old['signed']['lower'],
                before=fresh_name, before_lower=lo['lower'], before_grad=lo['grad'],
                after=long_name, after_lower=hi['lower'], after_grad=hi['grad'],
                after_pass=int(passes(hi)), after_weakest=hi['weakest'], after_rate=hi['rate'],
                **qualified(pool, pool),
                before_weakest=lo['weakest'], before_rate=lo['rate'],
                delta=hi['lower'] - lo['lower'], pct=100. * (hi['lower'] / lo['lower'] - 1.),
                nominal_floor_delta=robust_change, prev=prior, prev_lower=old[prior]['lower'],
                pre_lower=full[pre]['lower'], retained=final, lower=y['lower'],
                retained_delta=y['lower'] - full[pre]['lower'], weakest=y['weakest'],
                rate=y['rate'], margin_W=y['margin_W'], margin_GT=y['margin_GT'],
                float_upper=analytic, float_gap_pct=100. * (analytic / y['lower'] - 1.),
                interval_lower=float(strict['lower']), interval_upper=rounded,
                runs=all_counts['runs'], calls=all_counts['calls'],
                additional=add_counts['runs'], extra_calls=add_counts['calls'])


def pairs(cases):
    by_id = {x['id']: x for x in cases}
    bounds = {(r['multi'], r['single']): r for r in rows(MODEL / 'interval/ratios.csv')}
    out = []
    for r in rows(MODEL / 'refined.csv'):
        m, s = r['multi'], r['single']
        a, b = by_id[m], by_id[s]
        need(a['limit'] == b['limit'] and a['leo_dB'] == b['leo_dB'] and
             a['sats'] == 3 and b['sats'] == 1 and
             int(r['rows']) == b['rows'] and float(r['latitude']) == b['latitude'],
             'paired physical settings')
        q = bounds.pop((m, s))
        before = a['before_lower'] / b['before_lower']
        after = a['after_lower'] / b['after_lower']
        combined = a['lower'] / b['lower']
        ratio_low = a['lower'] / b['float_upper']
        ratio_high = a['float_upper'] / b['lower']
        need(ratio_low <= combined <= ratio_high, 'architecture envelope')
        out.append(dict(multi=m, single=s, leo_dB=b['leo_dB'], limit=b['limit'],
                        latitude=b['latitude'], rows=b['rows'],
                        old_signed=float(r['signs_only']), baseline=before, extended=after,
                        retained=combined, change=after-before, decision_flip=int(
                            (before > 1.) != (after > 1.)), float_low=ratio_low, float_high=ratio_high,
                        interval_low=float(q['ratio_lower']), interval_high=float(q['ratio_upper']),
                        proven_winner=q['winner']))
    need(not bounds and len(out) == 96, 'complete matched comparison')
    return out


def maximum(data, key):
    return max((abs(x[key]) for x in data if x[key] is not None), default=0.)


def stats(tables, frozen, extra):
    runs = tables['starts']
    states = tables['controls']
    rays = tables['probes']
    later = tables['extensions']
    settings = tables['cases']
    comp = tables['architecture']
    stat = dict(freeze=cost('freeze', frozen), extra=cost('extra', extra))
    counts = []
    for status in sorted(set(x['status'] for x in runs)):
        r = [x for x in runs if x['status'] == status]
        counts.append(dict(status=status, n=len(r),
                           passed=sum(x['returned_pass'] for x in r),
                           after_passed=sum(x['post_pass'] for x in r),
                           worst=maximum(r, 'returned_grad'),
                           worst_after=maximum(r, 'post_grad')))
    stat['status'] = counts
    stat['historical'] = dict(
        same_masks=sum(x['mask'] == x['old_mask'] for x in runs),
        same_counts=sum((x['status'], x['calls'], x['iters']) ==
                        (x['old_status'], x['old_calls'], x['old_iters']) for x in runs),
        max_abs_best=maximum(runs, 'historical_delta'),
        same_winner=sum(x['archive_mask'] == x['replay_mask'] for x in settings),
        max_beta=maximum(settings, 'replay_delta'), max_phase=maximum(settings, 'phase_delta'),
        max_coeff=maximum(settings, 'coeff_delta'))
    stat['starts'] = dict(
        returned_pass=sum(x['returned_pass'] for x in runs),
        after_pass=sum(x['post_pass'] for x in runs),
        kept_pass=sum(x['kept_pass'] for x in runs),
        qualified=sum(x['qualified'] is not None for x in runs),
        worst_qualified_loss=maximum(runs, 'qualified_loss'),
        max_reported=maximum(runs, 'reported_error'),
        max_trial_advantage=maximum(runs, 'trial_advantage'),
        max_angular_after=maximum(runs, 'post_grad'),
        positive_over_1em10=sum(x['kept_delta'] > 1.e-10 for x in runs),
        positive_over_1em8=sum(x['kept_delta'] > 1.e-8 for x in runs),
        max_reserved_delta=maximum(runs, 'kept_delta'),
        peak=max(runs, key=lambda x: x['kept_delta'])['id'])
    stat['extensions'] = dict(
        terminal_backtracks=sum(x['returned_delta'] < 0. for x in later),
        terminal_worst=min((x['returned_delta'] for x in later), default=0.),
        gain_over_price_1e10=sum(x['nominal_floor_delta'] > 1.e-10 for x in later),
        max_reported=maximum(later, 'reported_error'),
        worst_post=maximum(later, 'returned_grad'))
    stat['physical'] = dict(
        controls=len(states), sinrs=6*len(states),
        min_margin_W=min(x['margin_W'] for x in states),
        min_margin_GT=min(x['margin_GT'] for x in states),
        max_spread=maximum(states, 'spread'), max_residual=maximum(states, 'face_error'),
        max_fix_gap=maximum(states, 'dual_minus_beta'), max_condition=maximum(states, 'condition'),
        max_price_error=maximum(states, 'price_error'),
        max_gradient_error=maximum(states, 'gradient_error'),
        max_field_error=maximum(states, 'max_field_error'),
        max_reprice_error=maximum(states, 'reprice_error'),
        basis_regular=sum(x['regular'] for x in states),
        active_multiple=sum(x['active'] > 1 for x in states))
    stat['directions'] = dict(rays=len(rays), switches=sum(r['switched'] for r in rays),
                              max_error=maximum(rays, 'h_error'),
                              max_half_error=maximum(rays, 'half_error'),
                              max_rich=maximum(rays, 'rich_error'),
                              max_price_width=maximum(rays, 'inner_width'),
                              best_increment=max(x['probe_delta'] for x in rays),
                              calls=4 * len(rays))
    for title, block in [('all', settings), ('multi', settings[:24]), ('single', settings[24:])]:
        stat[title] = dict(cases=len(block), before=maximum(block, 'before_grad'),
                           after=maximum(block, 'after_grad'),
                           extended=sum(x['additional'] > 0 for x in block),
                           after_pass=sum(x['after_pass'] for x in block),
                           qualified=sum(x['qualified'] is not None for x in block),
                           worst_qualified_loss=maximum(block, 'qualified_loss'),
                           above_1em10=sum(x['delta'] > 1.e-10 for x in block),
                           above_1em8=sum(x['delta'] > 1.e-8 for x in block),
                           gain_over_price_1e10=sum(x['nominal_floor_delta'] > 1.e-10
                                                   for x in block),
                           max_reserved_gain=maximum(block, 'delta'),
                           max_combined_gain=maximum(block, 'retained_delta'),
                           max_pct=maximum(block, 'pct'),
                           max_float_gap_pct=maximum(block, 'float_gap_pct'),
                           before_gap_pct=max(100. * (x['float_upper']/x['pre_lower'] - 1.)
                                              for x in block),
                           changed_weakest=sum(x['before_weakest'] != x['after_weakest']
                                               for x in block),
                           peak=max(block, key=lambda x: x['delta'])['id'])
    stat['architecture'] = dict(pairs=len(comp), max_abs_delta=maximum(comp, 'change'),
                                before_max=maximum(comp, 'baseline'),
                                after_max=maximum(comp, 'extended'),
                                flips=sum(x['decision_flip'] for x in comp))
    stat['audit_reprices'] = (64 + 1) * len(CASES) + len(states) + 4 * len(rays)
    return stat


def assemble(folder):
    from plot_stops import svg
    index = range(0, len(CASES), GROUP)
    frozen = [x for k in index for x in read(folder, 'freeze', k)]
    extra = [x for k in index for x in read(folder, 'extra', k)]
    old = archive()
    products = dict(starts=[], extensions=[], controls=[], probes=[])
    products['cases'] = [one_case(x, y, old[x['id']], products) for x, y in zip(frozen, extra)]
    products['architecture'] = pairs(products['cases'])
    stat = stats(products, frozen, extra)
    texts = {k + '.csv': table(v) for k, v in products.items()}
    texts['statistics.json'] = json.dumps(stat, indent=2, allow_nan=False) + '\n'
    texts['stops.svg'] = svg(list(csv.DictReader(io.StringIO(texts['starts.csv']))), stat)
    return texts, stat


def close(x, y, tol):
    if x == y:
        return True
    try:
        return math.isclose(float(x), float(y), rel_tol=tol, abs_tol=tol)
    except (TypeError, ValueError):
        return False


def check_tree(a, b):
    if isinstance(a, dict):
        need(a.keys() == b.keys(), 'summary keys')
        for key in a:
            check_tree(a[key], b[key])
    elif isinstance(a, list):
        need(len(a) == len(b), 'summary length')
        for x, y in zip(a, b):
            check_tree(x, y)
    else:
        need(close(a, b, 3.e-7), 'summary value')


def verify(folder, products):
    from plot_stops import svg
    for name, data in products.items():
        path = folder / name
        if name.endswith('.csv'):
            expected = rows(path)
            fresh = list(csv.DictReader(io.StringIO(data)))
            need(len(expected) == len(fresh), 'table size')
            for i, (a, b) in enumerate(zip(expected, fresh)):
                need(a.keys() == b.keys(), 'columns')
                for k in a:
                    tol = 3.e-7 if name == 'probes.csv' or k in (
                        'reprice_error', 'max_field_error') else 1.e-11
                    need(close(a[k], b[k], tol), f'{name} record {i+1}, column {k}')
        elif name == 'stops.svg':
            saved = svg(rows(folder / 'starts.csv'), json.loads((folder / 'statistics.json').read_bytes()))
            need(saved == path.read_text(encoding='utf-8'), 'SVG from the saved data')
        elif name == 'statistics.json':
            check_tree(json.loads(path.read_bytes()), json.loads(data))
        else:
            raise ValueError(name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=HERE, help='folder containing both phases')
    parser.add_argument('--save', action='store_true', help='create new tables here instead of verifying')
    a = parser.parse_args()
    if a.save:
        need(a.root.resolve() != HERE, 'choose a fresh output folder')
    products, report = assemble(a.root)
    if a.save:
        need(not any((a.root / name).exists() for name in products), 'output exists')
        for name, text in products.items():
            with (a.root / name).open('x', encoding='utf-8', newline='') as f:
                f.write(text)
    else:
        verify(a.root, products)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
