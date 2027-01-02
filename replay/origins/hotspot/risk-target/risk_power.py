"""Two-sided power and rate comparisons at preassigned conditional outage caps.

Start only from the published physical model, slot assignment, directions, and
old numerical powers. Tolerances are checked at every user of every slot.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

import numpy as np

HOME = Path(__file__).resolve().parent
HOT = HOME.parent
sys.path.insert(0, str(HOT))
from coverage_probability import probability, unpack
from shared_model import P, HIGH, config, model, link
from tail_study import input_set, STAT
from tail_design import Sharing, TARGET

EXPERIMENTS = (('Individual', 'reliability'), ('Frame', 'frame-risk'))
LEVELS = (('goal', .0999), ('limit', .10))
# Negative displacement for a feasible point, positive for an exclusion witness.
P_PAD, F_PAD = 2e-10, 2.5e-10
F_GUARD, F_TOL = 2e-10, 2e-12
N = 1000


def require(test, message):
    if not test:
        raise ValueError(message)


def margins(power, risk, eps, side):
    """The sign check is per link, never just the worst link at the upper end."""
    require(side in (-1, 1), 'unknown end')
    require(np.isfinite(power).all() and min(power) > 0, 'powers')
    excess = side * (math.fsum(power) - P)
    require(.9 * P_PAD < excess < 1.1 * P_PAD, 'budget side')
    gaps = side * (risk - eps)
    require(np.isfinite(gaps).all() and min(gaps) > F_GUARD and max(gaps) < 2 * F_PAD,
            'each conditional probability must be on the specified side')


def inspect(f, p, hot_channel):
    w = f.expand(p)
    active = np.asarray(f.ids)
    records = [probability(mu, v, w, i, HIGH, details=True)
               for i, mu, v in zip(f.ids, f.mu, f.var, strict=True)]
    miss = np.array([r['value'] for r in records])
    tail = max(r['tail'] for r in records)
    error = max(r['delta'] for r in records)
    require(tail < 1.01e-12 and error < 2e-11, 'probability integration')
    y = np.abs(f.mu @ w) ** 2 + f.var @ (np.abs(w) ** 2)
    useful = y[np.arange(len(active)), active].copy()
    y[np.arange(len(active)), active] = 0
    moments = useful / (1 + y.sum(axis=1))
    require(max(abs(moments - f.check(p))) < 1e-10, 'moment numerator')
    watts = float(np.sum(np.abs(w) ** 2))
    require(abs(watts - math.fsum(p)) < 1e-11, 'directions or power scaling')
    # The conditional design never sees these fading samples.
    power = np.abs(hot_channel @ w) ** 2
    indices = np.arange(16 - f.k)
    signal = power[:, indices, indices + f.k].copy()
    power[:, indices, indices + f.k] = 0.
    samples = np.log2(1 + signal / (1 + power.sum(axis=2)))
    require(np.isfinite(samples).all() and samples.shape == (N, len(indices)), 'physical rates')
    return dict(p=p, miss=miss, moments=moments, watts=watts, rates=samples,
                tail=tail, order=max(r['order'] for r in records), delta=error)


def displace(f, initial, epsilon, side):
    """Warm Newton solve on a perturbed full-power hyperplane. No fading draws."""
    total = P + side * P_PAD
    risk = epsilon + side * F_PAD
    x = initial[:-1].copy()
    for step in range(9):
        p = np.r_[x, total - math.fsum(x)]
        require(min(p) > 0 and np.isfinite(p).all(), 'displaced trial left the positive simplex')
        values, grad = f.evaluate(p, order=64)
        err = values - risk
        if np.max(np.abs(err)) < F_TOL:
            return p, step
        if step < 8:
            jacobian = grad[:, :-1] - grad[:, [-1]]
            x -= np.linalg.solve(jacobian, err)
    raise ValueError('displaced root not resolved within the fixed local budget')


def endpoints(f, old, eps, H):
    ends = []
    for sign in (-1, 1):
        p, steps = displace(f, old['p'], eps, sign)
        v = inspect(f, p, H)
        margins(p, v['miss'], eps, sign)
        require(sign * (v['watts'] - P) > .8 * P_PAD, 'beam-level budget')
        if sign < 0:
            require(min(v['moments']) > HIGH, 'moment protection at feasible end')
        v['steps'] = steps
        ends.append(v)
    lo, hi = ends
    a, b = lo['p'], hi['p']
    require(b[-1] > a[-1], 'empty bracket')
    require(min(a[:-1] - (a[-1] / b[-1]) * b[:-1]) > -1e-11, 'protected/hotspot ratios')
    require(np.min(hi['rates'] - lo['rates']) > -1e-11, 'slot rate comparison')
    return lo, hi


def detail(tables, level, key, f, eps, old, lo, hi):
    root, a, b = old['p'][-1], lo['p'][-1], hi['p'][-1]
    values = (old, lo, hi)
    def mean_rate(s):
        return float(s['rates'].sum(axis=1).mean())
    row = dict(**key, active=len(f.ids), eps=eps,
               H_old=root, H_lo=a, H_hi=b, H_width=b-a,
               watts_lo=lo['watts'], watts_hi=hi['watts'],
               old_max=max(old['miss']), lo_max=max(lo['miss']), hi_min=min(hi['miss']),
               lo_margin=eps-max(lo['miss']), hi_margin=min(hi['miss'])-eps,
               min_moment=min(lo['moments']), mean_old=mean_rate(old),
               mean_lo=mean_rate(lo), mean_hi=mean_rate(hi),
               steps_lo=lo['steps'], steps_hi=hi['steps'],
               max_order=max(z['order'] for z in values),
               max_tail=max(z['tail'] for z in values), max_delta=max(z['delta'] for z in values))
    tables[level + '-slots'].append(row)
    for j, user in enumerate(f.ids):
        tables[level + '-links'].append(dict(
            **key, user=user, eps=eps,
            P_old=old['p'][j], P_lo=lo['p'][j], P_hi=hi['p'][j],
            F_old=old['miss'][j], F_lo=lo['miss'][j], F_hi=hi['miss'][j],
            moment_old=old['moments'][j], moment_lo=lo['moments'][j], moment_hi=hi['moments'][j]))


def policy(tables, scene, method, rule, q, data, law, channels):
    u, d = q['U'], q['db']
    k, count = 16-u, len(q['slots'])
    coef = 1 if rule == 'Individual' else k
    key = dict(scene=scene, db=d, U=u, method=method, rule=rule)
    require(q['chance'] == TARGET / coef, 'old root setting')
    require(sorted(j for i in q['slots'] for j in q['trials'][i]['active']) == list(range(k)),
            'the schedule must serve each protected user once')
    labels = ('old', 'goal_lo', 'goal_hi', 'limit_lo', 'limit_hi')
    bank = {name: np.zeros(N) for name in labels}
    cdf = {name: np.zeros(k) for name in labels}
    hpow = {name: [] for name in labels}
    for slot, trial in enumerate(q['slots']):
        row = q['trials'][trial]
        ids, source = row['active'], row['source']
        _, record, allowed = data[source]
        require(set(ids) <= set(allowed) and record['db'] == d and record['U'] == u
                and abs(record['target'] - HIGH) < 1e-13, 'source directions')
        design = record['designs'][method]
        f = Sharing(law, ids, k, unpack(design['W']))
        H, G, B = channels
        actual = H[:, k:].copy()
        if method != 'NoRIS':
            phase = unpack(design['phase']).reshape(-1)
            require(len(phase) == 25 and np.max(abs(abs(phase)-1)) < 1e-9, 'phase amplitudes')
            actual += (B * phase) @ G
        start = row['attempts'][method]
        p = np.asarray(start['p'], dtype=float)
        require(start['solved'] and len(p) == len(ids)+1 and min(p) > 0 and
                abs(math.fsum(p) - P) < 1e-7, 'reference powers')
        old = inspect(f, p, actual)
        require(min(old['moments']) > HIGH and
                max(abs(old['miss'] - q['chance'])) < 2e-8 and
                max(abs(old['miss'] - start['miss'])) < 2e-10, 'old root mismatch')
        states = dict(old=old)
        for level, total in LEVELS:
            eps = total / coef
            lo, hi = endpoints(f, old, eps, actual)
            states[level + '_lo'] = lo
            states[level + '_hi'] = hi
            detail(tables, level, dict(**key, slot=slot, trial=trial, source=source),
                   f, eps, old, lo, hi)
        require(states['goal_hi']['p'][-1] < states['limit_lo']['p'][-1],
                'unresolved separation of the two power ranges')
        for label, state in states.items():
            bank[label] += state['rates'].sum(axis=1) / count
            cdf[label][ids] = state['miss']
            hpow[label].append(state['p'][-1])
    require(max(abs(bank['old'] - q['rates'][method]['samples'])) < 1e-7, 'paired draws')
    require(max(abs(cdf['old'] - q['rates'][method]['conditional'])) < 2e-10, 'old CDF')
    summarise_frame(tables, key, count, k, coef, bank, cdf, hpow)


def summarise_frame(tables, key, count, k, coef, bank, cdf, hpow):
    row = dict(**key, K=k, slots=count, draws=N)
    for name in bank:
        row[name + '_H'] = math.fsum(hpow[name]) / count
        row[name + '_rate'] = float(bank[name].mean())
        row[name + '_se'] = float(bank[name].std(ddof=1) / np.sqrt(N))
        row[name + '_max'] = max(cdf[name])
        row[name + '_sum'] = math.fsum(cdf[name])
        row[name + '_any'] = 1 - math.prod(1-x for x in cdf[name])
    oldrisk = cdf['old']
    risk = max(oldrisk) if coef == 1 else math.fsum(oldrisk)
    require(max(oldrisk) < .1 / coef and risk < .1, 'old acceptance')
    row.update(old_test=risk, old_links_over=int(np.count_nonzero(oldrisk > TARGET / coef)),
               old_over_goal=int(risk > TARGET), old_pass_10=int(risk < .1))
    for level, total in LEVELS:
        low, high = level + '_lo', level + '_hi'
        risks = row[low + ('_max' if coef == 1 else '_sum')]
        require(risks < total, 'frame allocation')
        row[level + '_test'] = risks
        row[level + '_H_width'] = row[high + '_H'] - row[low + '_H']
        row[level + '_rate_width'] = row[high + '_rate'] - row[low + '_rate']
    for label, first, second in (('goal_minus_old', 'goal_lo', 'old'),
                                  ('limit_minus_goal', 'limit_lo', 'goal_lo')):
        diff = bank[first] - bank[second]
        row[label] = float(diff.mean())
        row[label + '_se'] = float(diff.std(ddof=1) / np.sqrt(N))
    # Algebraic separation of the two suprema on these same frozen draws.
    row['gain_lb'] = row['limit_lo_rate'] - row['goal_hi_rate']
    row['gain_ub'] = row['limit_hi_rate'] - row['goal_lo_rate']
    require(row['gain_lb'] > 0 and row['gain_lb'] <= row['gain_ub'], 'rate separation')
    require(row['limit_lo_rate'] >= row['old_rate'] - 1e-10, 'looser reference')
    tables['frames'].append(row)


def totals(tables):
    frames = tables['frames']
    result = {}
    for rule, _ in EXPERIMENTS:
        pick = [r for r in frames if r['rule'] == rule]
        def span(name):
            a = [float(r[name]) for r in pick]
            return [min(a), max(a)]
        data = dict(policies=len(pick), slots=sum(r['slots'] for r in pick),
                    links=sum(r['K'] for r in pick), accepted=sum(r['old_pass_10'] for r in pick),
                    old_test_over=sum(r['old_over_goal'] for r in pick),
                    old_links_over=sum(r['old_links_over'] for r in pick))
        for name in ('old_test', 'goal_test', 'limit_test', 'goal_minus_old', 'limit_minus_goal',
                     'gain_lb', 'gain_ub', 'goal_rate_width', 'limit_rate_width'):
            data[name] = span(name)
        for level, _ in LEVELS:
            slots = [r for r in tables[level+'-slots'] if r['rule'] == rule]
            links = [r for r in tables[level+'-links'] if r['rule'] == rule]
            require(len(slots) == data['slots'] and len(links) == data['links'], 'missing records')
            data[level] = dict(max_width_W=float(max(s['H_width'] for s in slots)),
                min_feasible_margin=float(min(s['lo_margin'] for s in slots)),
                min_exclusion_margin=float(min(s['hi_margin'] for s in slots)),
                min_feasible_moment=float(min(s['min_moment'] for s in slots)),
                max_steps=max(max(s['steps_hi'], s['steps_lo']) for s in slots),
                max_order=max(s['max_order'] for s in slots),
                max_quad_delta=float(max(s['max_delta'] for s in slots)),
                max_tail=float(max(s['max_tail'] for s in slots)))
        result[rule] = data
    return result


def compute(scenes=range(18)):
    require(P == 100 and abs(HIGH-10**.3) < 1e-14 and TARGET == LEVELS[0][1], 'model constants')
    tables = {s: [] for s in ('frames', 'goal-links', 'goal-slots', 'limit-links', 'limit-slots')}
    scenes = list(scenes)
    require(len(set(scenes)) == len(scenes) and scenes and set(scenes) <= set(range(18)), 'scenes')
    for scene in scenes:
        u, db = scene % 6 + 1, 10 * (scene // 6)
        data = input_set(scene)
        cfg = config(db, u)
        law = model(cfg)
        channels = link(cfg, 0, N)[:3]
        for rule, group in EXPERIMENTS:
            q = json.loads((HOT / group / f'design-{scene:02}.json').read_bytes())
            require(q['db'] == db and q['scene'] == scene and q['U'] == u and
                    q['source'] == [x[0] for x in data] and q['target'] == HIGH, 'scene metadata')
            for method in STAT:
                policy(tables, scene, method, rule, q, data, law, channels)
    require(len(tables['frames']) == 6 * len(scenes), 'missing methods')
    return tables, totals(tables)


def decoded(row):
    # enforces finite binary64 values before writing table rows
    result = {}
    for col, x in row.items():
        if isinstance(x, (float, np.floating)):
            require(math.isfinite(x), col)
            x = format(float(x), '.17g')
        result[col] = x
    return result


def save(folder, tables, stats):
    folder.mkdir(parents=True, exist_ok=False)
    for name, rows in tables.items():
        with (folder / (name + '.csv')).open('x', encoding='utf-8', newline='') as handle:
            out = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator='\n')
            out.writeheader()
            out.writerows(decoded(r) for r in rows)
    with (folder / 'summary.json').open('x', encoding='utf-8', newline='\n') as handle:
        handle.write(json.dumps(stats, indent=2, allow_nan=False) + '\n')


def compare(tables, stats, folder=HOME):
    """Recompute independently of these tables, then test saved cells."""
    differences = {}
    for name, actual in tables.items():
        with (folder / (name+'.csv')).open(encoding='utf-8', newline='') as f:
            expected = list(csv.DictReader(f))
        require(len(expected) == len(actual), name+' row count')
        worst = 0.
        for x, y in zip(actual, expected, strict=True):
            require(list(x) == list(y), name+' columns')
            for field, value in x.items():
                if isinstance(value, (float, np.floating)):
                    err = abs(float(value)-float(y[field]))
                    tol = 2e-11 if field in ('F_old', 'F_lo', 'F_hi', 'lo_margin', 'hi_margin') else 2e-9
                    require(err < tol, name+' '+field)
                    worst = max(worst, err)
                else:
                    require(str(value) == y[field], name+' '+field)
        differences[name] = worst
    def same(a, b):
        if isinstance(a, dict):
            require(set(a) == set(b), 'summary keys')
            for name in a:
                same(a[name], b[name])
        elif isinstance(a, list):
            for p, q in zip(a, b, strict=True):
                same(p, q)
        elif isinstance(a, float):
            require(abs(a-b) < 2e-9, 'summary number')
        else:
            require(a == b, 'summary count')
    same(stats, json.loads((folder/'summary.json').read_bytes()))
    return differences


def test_signs():
    """An upper point missing only the worst user cannot exclude higher power."""
    v = np.array([.2, .2]) + F_PAD
    p = np.array([20., 40., 40.+P_PAD])
    margins(p, v, .2, 1)
    for power, risk in [(p, np.array([v[0], .2-F_PAD])), (p, np.full(2, .2)),
                        (p-2*P_PAD, v), (p, np.array([np.nan, v[1]]))]:
        try:
            margins(power, risk, .2, 1)
        except ValueError:
            continue
        raise AssertionError('invalid upper end accepted')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--scene', type=int, choices=range(18), help='one setting, e.g. 12 for case 13')
    mode.add_argument('--all', action='store_true', help='all settings')
    mode.add_argument('--check', action='store_true', help='all settings and comparison with the release')
    parser.add_argument('--out', type=Path, help='new results directory')
    args = parser.parse_args()
    test_signs()
    selected = range(18) if args.all or args.check else [12 if args.scene is None else args.scene]
    data, stats = compute(selected)
    if args.out:
        save(args.out, data, stats)
    if args.check:
        print('Maximum table differences', compare(data, stats))
    print(json.dumps(stats, indent=2, allow_nan=False))
