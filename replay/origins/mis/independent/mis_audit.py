"""Audit the independent MATLAB optimizer with a separate dense NumPy implementation."""
from collections import Counter
from math import prod
from pathlib import Path
import json

import numpy as np

HERE = Path(__file__).resolve().parent
CONFIG = HERE.parents[2]/'strict/validation/mis-communications-20261229/configurations.json'
LABELS = ('fixed', 'users', 'splits', 'map')


def need(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def code(m, n, k):
    if not prod(n) or m == n:
        n = (0, 0)
    return f'{m[0]}x{m[1]}-{n[0]}x{n[1]}-{k}'


def links(record, swap):
    m = record['first']
    n = record['second']
    if swap:
        m, n = m[::-1], n[::-1]
    k = record['K']
    total = m
    if record['figure'] == 10:
        a = round(prod(m)**.5) if not prod(n) else round((prod(m)+prod(n))**.5)
        need(a*a == prod(m)+prod(n) == record['SMS_elements'], 'total cell count')
        total = [a, a]
    return code(m, n, k), code(m, (0, 0), k), code(total, (0, 0), k)


def groups(config):
    out = {name: {} for name in LABELS}
    for g in (7, 8, 11, 10, 9):
        for r in config:
            if r['figure'] != g:
                continue
            for swap in (False, True):
                z, a, b = links(r, swap)
                out['fixed'][a] = out['fixed'][b] = True
                if z in out['users'] or a == z:
                    continue
                which = {9: 'map', 10: 'splits'}.get(g, 'users')
                out[which][z] = True
    need([len(v) for v in out.values()] == [127, 75, 72, 585], 'group counts')
    need(len({k for v in out.values() for k in v}) == 859, 'distinct problems')
    return {k: list(v) for k, v in out.items()}


def load(name, root=HERE):
    bank = {}
    for path in sorted((root/'states').glob(name+'-*.json')):
        block = read(path)
        need(not bank.keys() & block.keys(), 'repeated geometry')
        bank.update(block)
    return bank


def complex_vector(x):
    pairs = np.asarray(x).reshape(-1, 2)
    z = pairs[:, 0]+1j*pairs[:, 1]
    need(np.all(np.abs(abs(z)-1.) < 1.e-11), 'phase modulus')
    return z


def direct(q):
    """Build each illuminated aperture explicitly and evaluate every scheduled ray."""
    m, n, k = q['first'], q['second'], q['users']
    r, c = m
    h, w = n
    M, N = prod(m), prod(n)
    phi, theta = complex_vector(q['phi']), complex_vector(q['theta'])
    need(len(phi) == M and len(theta) == N, 'phase count')
    ids = np.arange(M).reshape(m)
    if N:
        ix = np.asarray([ids[i:i+h, j:j+w].ravel() for i in range(r-h+1) for j in range(c-w+1)])
    else:
        ix = np.empty((1, 0), int)
    phases = np.tile(phi, (len(ix), 1))
    phases[np.arange(len(ix))[:, None], ix] *= theta
    angle = np.linspace(-np.pi/3, np.pi/3, k)
    az = np.column_stack([np.sin(angle), np.cos(angle)])
    coords = np.indices(m).reshape(2, M)
    A = np.exp((1j*np.pi/np.sqrt(2))*(az@coords))
    values = A@phases.T
    scores = .01*abs(values)**2
    best = scores.max(axis=1)
    rec = q['certificate']
    where = np.asarray(rec['schedule'])
    u = np.arange(k)
    need(where.shape == (k,) and (where >= 0).all() and (where < len(ix)).all(), 'displacements')
    contributions = A*phases[where]
    J = -2*k/M**2*(contributions*values[u, where, None].conj()).imag
    J = np.column_stack([J, J[u[:, None], ix[where]]])
    scaled = k/M**2 * abs(values[u, where])**2
    p = np.asarray(rec['multipliers'])
    need(p.shape == (k,) and np.min(p) >= -1.e-12 and abs(p.sum()-1.) < 1.e-10, 'weights')
    norm = np.linalg.norm(p@J)
    slack = p@(scaled-scaled.min())
    need(rec['passed'] == (rec['gradient'] <= 1.e-5 and rec['slack'] <= 1.e-6), 'certificate flag')
    if rec['passed']:
        need(norm <= 1.0001e-5 and slack <= 1.0001e-6, 'stationarity replay')
    e = [max(abs(best-q['per_user'])), abs(float(best.min())-q['score']),
         max(abs(best-scores[u, where])), abs(min(scaled)-rec['last']),
         abs(norm-rec['gradient']), abs(slack-rec['slack']),
         max(abs(J[:, :M].sum(axis=1))), np.max(abs(abs(phases)-1.))]
    need(max(e) < 1.e-8 and np.isfinite(e).all(), 'dense field or gradient')
    need(q['score'] <= .01*M*M+1.e-8, 'coherent ceiling')
    ties = np.sum(abs(scores-best[:, None]) < 1.e-9, axis=1) > 1
    return dict(errors=[float(a) for a in e], power_tests=int(scores.size),
                tied_users=int(sum(ties)), tied_weight=float(p[ties].sum()))



def trials(q, opt, fixed):
    """Audit shortlist membership, predeclared budgets and all trial outcomes."""
    m, n, k = q['first'], q['second'], q['users']
    M, N = prod(m), prod(n)
    s = q['screening']
    seed = 20261130+(((m[0]*67+m[1])*67+n[0])*67+n[1])*37+k+opt['seed_offset']
    need(s['seed'] == seed and s['count'] == opt['starts'] and s['block'] == opt['block'], 'seed or count')
    need(s['rounds'] == opt['rounds'] == len(s['mean_path'])-1, 'screening rounds')
    levels = [j for j in (200, 300, 768, 2400, 4800, 6000) if j <= opt['starts']]
    need(s['prefix_counts'] == levels and levels[-1] == opt['starts'], 'screening budgets')
    for field in ('prefix_best', 'prefix_mean', 'prefix_variance', 'peak_mean', 'peak_sd'):
        val = s[field]
        need(len(val) == len(levels) and min(val) >= 0 and np.isfinite(val).all(), field)
    need(all(x <= y+1.e-10 for x, y in zip(s['prefix_mean'], s['prefix_best'])), 'prefix means')
    need(all(m <= s['best']+1.e-10 for m in s['peak_mean']), 'resampled peak ceiling')
    need(min(np.diff(s['peak_mean'])) >= -1.e-10, 'expected maxima')
    for count, mean, var, best in zip(levels, s['prefix_mean'], s['prefix_variance'], s['prefix_best']):
        need(var <= count/(count-1)*mean*(best-mean)+1.e-9, 'bounded variance')
    need(0 <= s['initial_best'] <= s['best'] and 0 <= s['median'] <= s['best'], 'screening envelope')
    need(s['prefix_best'] == sorted(s['prefix_best']) and s['prefix_best'][-1] == s['best'], 'nested starts')
    need(min(s['mean_path']) >= 0 and max(s['mean_path']) <= s['best']+1.e-8, 'screening means')
    ids = s['shortlist']
    need(len(ids) == opt['top'] == len(set(ids)) and min(ids) >= 0 and max(ids) < s['count'], 'shortlist')
    rows = q['refinement']
    need([z['start'] for z in rows] == ids+([-1] if N else []), 'refinement order')
    factor = .01*M**2/k
    first = [v['first']*factor for v in rows[:len(ids)]]
    need(abs(first[0]-s['best']) < 1.e-8 and np.all(np.diff(first) < 1.e-8), 'initial rank')
    if N:
        value = fixed[code(m, (0, 0), k)]['score']
        need(abs(value-s['fixed']) < 1.e-8 and abs(value-rows[-1]['first']*factor) < 1.e-8, 'fixed start')
        need(q['score']+1.e-8 >= value, 'fixed fallback')
    for r in rows:
        need(r['score']+1.e-8 >= factor*r['first'] >= 0 and r['score'] <= .01*M**2+1.e-8, 'ascent')
        need(r['passed'] == (r['gradient'] <= 1.e-5 and r['slack'] <= 1.e-6), 'trial flag')
        need(r['reason'] in ('outer_budget', 'no_increase', 'tolerance'), 'stop label')
        if r['reason'] == 'tolerance':
            need(r['passed'], 'tolerance claim')
        if r['reason'] == 'outer_budget':
            need(r['steps'] == opt['outer'], 'outer cap')
        t = r['steps']
        need(0 < t <= opt['outer'] and t <= r['dual_steps'] <= t*opt['inner'], 'iteration budgets')
        need(0 <= r['inner_stops'] <= t and 0 <= r['rejected'] <= 10*t, 'limited inner solves')
        need(0 <= r['corrections'] <= r['proposals'] <= t//12, 'corrections')
        need(r['proposals'] <= r['systems'] <= r['proposals']*opt['corrector'], 'Newton cap')
        need(t+2 <= r['scans'] <= t+2+10*t+r['systems'], 'exact scans')
    [winner] = [r for r in rows if r['start'] == q['selected']]
    need(abs(winner['score']-q['score']) < 1.e-8 and
         max(r['score'] for r in rows) <= q['score']+1.e-8, 'best physical objective')
    cert = q['certificate']
    for key in ('steps', 'gradient', 'slack', 'passed', 'scans', 'systems', 'proposals',
                'corrections', 'rejected', 'dual_steps', 'max_inner_gap', 'first'):
        need(winner[key] == cert[key], 'winning '+key)
    need(winner['reason'] == cert['return_reason'] and winner['inner_stops'] == cert['dual_stops'],
         'selected diagnostics')


def summarize(states, opt, fixed):
    selected = [q['certificate'] for q in states]
    refined = [r for q in states for r in q['refinement']]
    for q in states:
        trials(q, opt, fixed)
    delta = [direct(q) for q in states]
    budget = ('steps', 'scans', 'dual_steps', 'inner_stops', 'proposals', 'corrections',
              'systems', 'rejected')
    return dict(
        items=len(states), directions=sum(q['users'] for q in states),
        snr_tests=sum(d['power_tests'] for d in delta), tied_users=sum(d['tied_users'] for d in delta),
        weighted_ties=sum(d['tied_weight'] > 1.e-9 for d in delta),
        starts=opt['starts']*len(states), refined=len(refined),
        trial_passes=sum(r['passed'] for r in refined),
        trial_reasons=dict(Counter(r['reason'] for r in refined)),
        totals={key: sum(r[key] for r in refined) for key in budget},
        selected_passes=sum(r['passed'] for r in selected),
        selected_reasons=dict(Counter(r['return_reason'] for r in selected)),
        selected_control=sum(q['selected'] == -1 for q in states),
        selected_failures=[q['code'] for q in states if not q['certificate']['passed']],
        max_gradient=max(r['gradient'] for r in selected), max_slack=max(r['slack'] for r in selected),
        max_trial_gradient=max(r['gradient'] for r in refined),
        max_trial_slack=max(r['slack'] for r in refined),
        max_inner_gap=max(r['max_inner_gap'] for r in refined),
        improved_prefix=sum(q['screening']['best'] > q['screening']['prefix_best'][2]+1.e-8 for q in states),
        peak_99_percent={str(p): sum(q['screening']['prefix_best'][j] >= .99*q['screening']['best']
                                     for q in states)
                         for j, p in enumerate(states[0]['screening']['prefix_counts'])},
        improved_screen=sum(q['score'] > q['screening']['best']+1.e-8 for q in states),
        max_errors=np.max([d['errors'] for d in delta], axis=0).tolist())



def panel_rows(config, states, bounds):
    """Preserve every allocation and each mapping of the aperture axes."""
    for swap, axis in enumerate(('columns', 'rows')):
        for row in config:
            case, stationary, total = links(row, swap)
            q, b, c = states[case], states[stationary], states[total]
            k = row['K']
            m, n = row['first'], row['second']
            d = prod(np.subtract(m, n)+1) if prod(n) else 1
            need(row['patterns'] == d and row['scheduling_entries'] == k*d, 'offsets in manifest')
            need(prod(m) == prod(q['first']) and k == q['users'], 'dimensions')
            need(q['score'] >= b['score']-1.e-8, 'feasible stationary competitor')
            ratio = q['score']/b['score']
            same_cap = bounds[stationary]['upper']
            size_cap = bounds[total]['upper']
            # A fixed geometry plus at most N unit replacements per ray.
            cap = .01*min(prod(m), (same_cap/.01)**.5+2*prod(n))**2
            if d == 1:
                cap = same_cap
            need(q['score'] <= cap+1.e-8, 'movable envelope')
            if d == 1:
                need(case == stationary and ratio == 1., 'fixed equivalent')
            if row['figure'] == 11:
                need(abs(row['dynamic_snr']-.01*prod(m)**2) < 1.e-10, 'dynamic ceiling')
            yield dict(figure=row['figure'], point=row['point'], axis=axis, case=case,
                       stationary=stationary, total_control=total, users=k, scheme=row['scheme'],
                       first_rows=m[0], first_cols=m[1], second_rows=n[0], second_cols=n[1],
                       score=q['score'], same_base=b['score'], size_base=c['score'],
                       same_ratio=ratio, size_ratio=q['score']/c['score'],
                       same_upper=same_cap, size_upper=size_cap, movable_upper=cap,
                       above_same=int(q['score'] > same_cap+1.e-6),
                       above_size=int(q['score'] > size_cap+1.e-6),
                       passed=int(q['certificate']['passed']),
                       same_passed=int(b['certificate']['passed']),
                       size_passed=int(c['certificate']['passed']))


def prefix_rows(states):
    """One row per nested screening budget. All values precede local refinement."""
    for name, q in states.items():
        r = q['screening']
        for j, p in enumerate(r['prefix_counts']):
            yield dict(case=name, starts=p, peak=r['prefix_best'][j],
                       fraction=r['prefix_best'][j]/r['best'], mean=r['prefix_mean'][j],
                       variance=r['prefix_variance'][j], resampled_mean=r['peak_mean'][j],
                       resampled_sd=r['peak_sd'][j])


def table(rows):
    import csv
    import io
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({k: format(v, '.14g') if isinstance(v, float) else v for k, v in row.items()})
    return buf.getvalue()


def continuations(root, expected, states, opt):
    follow = read(root/'continued'/'cases.json')
    controls = set()
    failures = set()
    for keys in expected.values():
        passed = [k for k in keys if states[k]['certificate']['passed']]
        controls.update((passed[0], passed[-1]))
        failures.update(set(keys)-set(passed))
    need(len(controls) == 8 and set(follow) == controls | failures, 'continuation coverage')
    for key, q in follow.items():
        old = states[key]
        need(all(q[field] == old[field] for field in ('code', 'first', 'second', 'users')), 'paired problem')
        need(q['previous_pass'] == old['certificate']['passed'], 'control flag')
        need(abs(q['screening']['best']-old['score']) < 1.e-8 and q['screening']['count'] == 0, 'no new starts')
        path = q['stages']
        need(1 <= len(path) <= 3 and [s['limit'] for s in path] == [240, 720, 1440][:len(path)], 'stages')
        value = old['score']
        passed = False
        for s in path:
            need(not passed and s['power'] >= value-1.e-8, 'continuation ascent')
            need(1 <= s['steps'] <= s['limit'] and s['dual_steps'] <= s['steps']*opt['inner'], 'budgets')
            passed = s['gradient'] <= 1.e-5 and s['slack'] <= 1.e-6
            need(passed == s['passed'], 'checkpoint diagnostics')
            value = s['power']
        need(abs(q['score']-value) < 1.e-8, 'continuation endpoint')
        need(passed == q['certificate']['passed'] and (passed or len(path) == 3), 'stopping test')
        direct(q)
    return follow


def balanced(root=HERE):
    """Return every primary solution passing both tolerances plus any targeted corrections."""
    bank = {k: v for label in LABELS for k, v in load(label, root).items()}
    metric = read(root/'metric'/'cases.json')
    for name, q in bank.items():
        if not q['certificate']['passed']:
            follow = metric[name]
            need(follow['certificate']['passed'] and follow['score'] >= q['score']-1.e-8, 'correction')
            bank[name] = follow
    return bank


def metric_check(root, states, joined):
    from statistics import median
    metrics = read(root/'metric'/'cases.json')
    need(set(metrics) == set(joined), 'paired local methods')
    active = []
    for key, q in metrics.items():
        before = states[key]
        need(all(q[v] == before[v] for v in ('code', 'first', 'second', 'users')), 'metric geometry')
        need(abs(q['screening']['best']-before['score']) < 1.e-8 and q['screening']['count'] == 0,
             'common starting state')
        need(q['score'] >= before['score']-1.e-8 and 1 <= q['steps'] <= 240, 'metric ascent')
        need(0 <= q['accepted'] <= q['steps'] and q['dual_solves'] <= 3*q['steps'], 'metric budget')
        need(q['dual_steps'] <= q['dual_solves']*(4*q['users']+16), 'quadratic budget')
        need(q['trial_scans'] <= 15*q['steps'], 'metric scans')
        if before['certificate']['passed']:
            need(q['steps'] == 1 and q['accepted'] == 0 and abs(q['score']-before['score']) < 1.e-8,
                 'passing control')
        else:
            active.append(q)
        direct(q)
    merged = balanced(root)
    need(len(merged) == 859 and all(v['certificate']['passed'] for v in merged.values()), 'balanced set')
    shift = [q['score']/q['screening']['best']-1 for q in active]
    first = [joined[q['code']]['stages'][0] for q in active]
    info = dict(corrected=len(active), controls=len(metrics)-len(active),
                passes=sum(q['certificate']['passed'] for q in active),
                ordinary_first_passes=sum(q['passed'] for q in first),
                ordinary_first_steps=sum(q['steps'] for q in first),
                peak_steps=max(q['steps'] for q in active),
                totals={k: sum(q[k] for q in active) for k in
                        ('steps', 'accepted', 'dual_solves', 'dual_steps', 'missed_gaps', 'trial_scans')},
                largest_dual_gap=max(q['max_gap'] for q in active),
                median_relative_gain=median(shift), peak_relative_gain=max(shift),
                largest_gradient=max(q['certificate']['gradient'] for q in merged.values()),
                largest_slack=max(q['certificate']['slack'] for q in merged.values()))
    return merged, info


def highlights(summary, states, rows, bounds, joined):
    """Summarize physical advantages separately from local solver quality."""
    from statistics import median
    fixed = [r for r in states.values() if not prod(r['second'])]
    movable = [r for r in states.values() if prod(r['second'])]
    need((len(fixed), len(movable)) == (127, 732), 'population')
    fields = ('items', 'directions', 'snr_tests', 'tied_users', 'weighted_ties', 'starts',
              'refined', 'trial_passes', 'selected_passes', 'selected_control')
    total = {name: sum(s[name] for s in summary.values()) for name in fields}
    total['max_gradient'] = max(s['max_gradient'] for s in summary.values())
    total['max_slack'] = max(s['max_slack'] for s in summary.values())
    envelope = [bounds[q['code']]['upper']/q['score'] for q in fixed]
    stationary = dict(count=len(fixed), median_upper_ratio=median(envelope),
                      worst_upper_ratio=max(envelope),
                      tightened=sum(b['upper']+1.e-6 < b['uniform'] for b in bounds.values()))
    comparison = []
    for q in movable:
        b = code(q['first'], (0, 0), q['users'])
        comparison.append((q['score'], states[b]['score'], bounds[b]['upper']))
    physical = dict(count=len(movable),
                    better_run=sum(s > v+1.e-6 for s, v, _ in comparison),
                    better_upper=sum(s > u+1.e-6 for s, _, u in comparison),
                    median_run_ratio=median(s/v for s, v, _ in comparison),
                    median_upper_ratio=median(s/u for s, _, u in comparison))
    budgets = {}
    for label, cases in (('stationary', fixed), ('movable', movable)):
        pool = [q['screening'] for q in cases]
        budgets[label] = [dict(starts=p,
                               median_fraction=median(q['prefix_best'][i]/q['best'] for q in pool),
                               retained_99=sum(q['prefix_best'][i] >= .99*q['best'] for q in pool),
                               median_relative_sd=median(q['peak_sd'][i]/q['best'] for q in pool))
                          for i, p in enumerate(pool[0]['prefix_counts'])]
    follow = {}
    for previous, label in ((False, 'missed'), (True, 'controls')):
        pool = [q for q in joined.values() if q['previous_pass'] == previous]
        delta = [q['score']/q['screening']['best']-1 for q in pool] or [0.]
        follow[label] = dict(count=len(pool), passes=sum(q['certificate']['passed'] for q in pool),
                             steps=sum(s['steps'] for q in pool for s in q['stages']),
                             median_relative_change=median(delta), largest_relative_change=max(delta),
                             missed=[q['code'] for q in pool if not q['certificate']['passed']])
    panels = {}
    for axis in ('columns', 'rows'):
        panels[axis] = {}
        for fig in (7, 8, 9, 10, 11):
            part = [r for r in rows if r['axis'] == axis and r['figure'] == fig]
            move = [r for r in part if r['case'] != r['stationary']]
            panels[axis][str(fig)] = dict(rows=len(part), moving=len(move),
                better_same=sum(r['score'] > r['same_base']+1.e-6 for r in move),
                better_size=sum(r['score'] > r['size_base']+1.e-6 for r in move),
                above_same=sum(r['above_same'] for r in move), above_size=sum(r['above_size'] for r in move),
                passed=sum(r['passed'] for r in move))
    return dict(total=total, stationary=stationary, movable=physical,
                budgets=budgets, followed=follow, figures=panels)


def compute(root=HERE, config=CONFIG):
    manifest = read(config)
    expected = groups(manifest)
    opt = read(root/'options.json')
    states = {}
    summary = {}
    for label in LABELS:
        block = load(label, root)
        need(list(block) == expected[label], 'manifest order for '+label)
        for ident, q in block.items():
            need(ident == q['code'] == code(q['first'], q['second'], q['users']), 'geometry')
        states.update(block)
        summary[label] = summarize(list(block.values()), opt, states)
    need(len(states) == 859, 'distinct settings')
    joined = continuations(root, expected, states, opt)
    from mis_upper import verify as stationary_bounds
    bounds = stationary_bounds(root)
    rows = list(panel_rows(manifest, states, bounds))
    coverage = Counter(r['figure'] for r in rows)
    need(dict(coverage) == {7: 2, 8: 2, 9: 1200, 10: 216, 11: 96}, 'axis coverage')
    need({r[k] for r in rows for k in ('case', 'stationary', 'total_control')} == set(states),
         'every solved state appears')
    findings = highlights(summary, states, rows, bounds, joined)
    merged, info = metric_check(root, states, joined)
    updated = list(panel_rows(manifest, merged, bounds))
    need(all(r['passed'] and r['same_passed'] and r['size_passed'] for r in updated), 'balanced panels')
    info['above_same'] = sum(q['score'] > bounds[code(q['first'], (0, 0), q['users'])]['upper']+1.e-6
                             for q in merged.values() if prod(q['second']))
    findings['metric'] = info
    return summary, table(rows), table(list(prefix_rows(states))), findings, table(updated)


def verify(root=HERE, config=CONFIG):
    summary, data, prefixes, findings, revised = compute(root, config)
    need((root/'balanced.csv').read_text('utf8') == revised, 'conditional correction table')
    need(read(root/'findings.json') == findings, 'interpretation')
    report = read(root/'summary.json')
    for name, q in summary.items():
        ref = report[name]
        need(max(q['max_errors']) < 1.e-8 and max(ref['max_errors']) < 1.e-8, 'audit accuracy')
        # The round-off in a dense matrix product depends on the local BLAS.
        need({**q, 'max_errors': ref['max_errors']} == ref, 'summary for '+name)
    need((root/'pairs.csv').read_text('utf8') == data, 'paired results')
    need((root/'budgets.csv').read_text('utf8') == prefixes, 'nested budgets')
    return summary


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2, allow_nan=False))
