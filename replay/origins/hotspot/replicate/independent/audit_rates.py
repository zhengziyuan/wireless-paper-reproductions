"""Independent summaries from complete draws, starts and saved beam samples."""
from collections import Counter
import json
import math
from statistics import stdev
from xml.etree import ElementTree as ET

from cold_data import CSV_COUNTS, SVGS, need, parse

POLICIES = ('Direct', 'Random', 'AO20', 'Trust', 'Alternating', 'Joint')
ACTIVE = ('Direct', 'Random', 'Trust', 'Alternating', 'Joint', 'Normalized')
FIXED = ('NoRIS', 'TwoStage', 'AO')
UNIT = 'bit/s/Hz'
N = 1000


def mean_se(values):
    return math.fsum(values)/len(values), stdev(values)/math.sqrt(len(values))


def paired(a, b):
    return mean_se([x-y for x, y in zip(a, b, strict=True)])


def near(a, b, eps=1.e-8):
    return abs(a-b) <= eps and math.isfinite(a) and math.isfinite(b)


def beam_error(record):
    need(set(record) == {'real', 'imag'} and
         all(len(matrix) == 16 and all(len(row) == 16 for row in matrix)
             for matrix in record.values()), 'transmit beam shape')
    power = math.fsum(x*x for matrix in record.values() for row in matrix for x in row)
    need(near(power, 100., 1.e-7), 'beam power')
    return abs(power-100.)


def settings():
    """Map each plotted label to a physical draw-bank index. The last aperture reuses 16."""
    for p, db in (('4a', 10), ('4b', 20)):
        for u in range(1, 7):
            yield p, u, 'users', (0 if p == '4a' else 6)+u-1, u, db, 28000
    for j in range(9):
        yield '8a', 3*j, 'dB', 12+j, 6, 3*j, 28000
    for j in range(8):
        yield '8b', 3*j, 'dB', 21+j, 1, 3*j, 28000
    for j in range(1, 8):
        yield '9', j*4000, 'elements/cell', 28+j if j < 7 else 16, 6, 12, j*4000


def coverage(cases):
    return [dict(case=j, panel=q['panel'], index=q['index'], n=q['n'],
                 **q['description'], **q['admission']) for j, q in enumerate(cases)]


def statistical_users(fields):
    rows = []
    for j, q in enumerate(fields):
        u = q['U']
        for method in FIXED:
            rates = q['designs'][method]['mc']['users']
            need(len(rates) == 16, 'all users retained')
            for receiver in range(17-u, 17):
                value = rates[receiver-1]
                rows.append(dict(record=j, profile=q['profile'], rician_db=q['db'], users=u,
                                 method=method, hotspot=receiver-16+u, receiver=receiver,
                                 sample_mean=value, unit=UNIT, below_1e_7=value < 1.e-7))
    return rows


def instant(cases, rows):
    counters = {k: Counter() for k in ACTIVE}
    margins, errors, beams, needs = [], [], [], []
    need(len(cases) == 35, 'instantaneous cases')
    for i, q in enumerate(cases):
        gate = q['admission']
        need(gate['admitted'] == q['n'] == N and gate['excluded'] == [] and
             gate['max_upper'] < 100. and gate['min_dual_slack'] > 0., 'instantaneous admission')
        needs.append(gate['max_upper'])
        need(set(q['methods']) == set(ACTIVE) and set(q['raw']) == {*ACTIVE, 'AO20'}, 'strategies')
        for key, values in q['raw'].items():
            need(len(values) == N and min(values) >= -1.e-8, 'draw population')
            m, se = mean_se(values)
            if key == 'AO20':
                continue
            p = q['methods'][key]
            need(near(m, p['mean']['mean']) and near(se, p['mean']['se'])
                 and near(math.fsum(p['user']), m, 1.1e-7), f'population stats {i} {key}')
            pending = p['limited'] + p['blocked']
            need(p['stops']+len(pending) == N and len(pending) == len(set(pending))
                 and all(0 <= a < N for a in pending), 'stop accounting')
            counters[key].update(stopped=p['stops'], blocked=len(p['blocked']), limited=len(p['limited']))
            margins.append(p['min_margin'])
            errors.append(p['max_error'])
            need([t['draw'] for t in p['samples']] == [0, 17], 'sample IDs')
            for t in p['samples']:
                beams.append(beam_error(t['beam']))
                need(near(math.fsum(t['rates']), values[t['draw']], 1.1e-7), 'sample sum')
    need(min(margins) >= -1.e-8 and max(errors) < 1.e-7 and len(beams) == 420, 'physical check')
    for panel, x, unit, record, u, db, elements in settings():
        q = cases[record]
        a = q['description']
        if panel == '9' and elements == 28000:
            key = ('8a', 4)
        else:
            key = (panel, u if panel in ('4a', '4b') else db//3 if unit == 'dB' else x//4000)
        need((q['panel'], q['index']) == key, 'panel map')
        need((a['users'], a['cells'], a['watts'], a['gain'], a['bandwidth'], a['source_layout'])
             == (u, 25, 100., 1.e5, 2.e8, u+5), 'layout and units')
        need(near(10*math.log10(a['ratio']), db) and near(10*math.log10(a['threshold']), 3.)
             and near(a['amplitude'], elements/1.e5), 'Rician factor, target and voltage')
        for method in POLICIES:
            mean, se = mean_se(q['raw'][method])
            rows[f'fig0{panel[0]}.csv'].append(dict(
                panel=panel, x=x, x_unit=unit, method=method, mean=mean, se=se, y_unit=UNIT, n=N,
                stopped=None if method == 'AO20' else q['methods'][method]['stops'], record=record))
        for method, base in (('Alternating', 'Trust'), ('Alternating', 'AO20'), ('Joint', 'Alternating')):
            delta, se = paired(q['raw'][method], q['raw'][base])
            rows['instant-pairs.csv'].append(dict(panel=panel, x=x, x_unit=unit, method=method, base=base,
                                                  change=delta, se=se, y_unit=UNIT, n=N, record=record))
    return dict(settings=len(cases), channel_draws=N*len(cases), sum_rates=N*len(cases)*(len(ACTIVE)+1),
                max_protected_only_watts=max(needs), minimum_margin=min(margins),
                max_power_error=max(errors), saved_beams=len(beams), max_beam_error=max(beams),
                decisions=counters)


def quantile_rows(panel, method, values):
    rates = sorted(values)
    for percent in range(101):
        rank = max(1, math.ceil(len(rates)*percent/100))
        yield dict(panel=panel, method=method, percent=percent, rank=rank, rate=rates[rank-1],
                   unit=UNIT, n=len(rates), minimum_for_zero=True)


def distributions(cases, users, rows):
    for i, title in ((5, '10 dB'), (11, '20 dB')):
        q = users[i]
        need(set(q) == {*ACTIVE, 'AO20'}, 'user return sets')
        for k, values in q.items():
            need(len(values) == N and all(len(r) == 6 for r in values), 'user return shape')
            totals = cases[i]['raw'][k]
            need(all(near(math.fsum(y), total, 1.1e-7) for y, total in zip(values, totals, strict=True)),
                 'six-user total')
        for k in POLICIES:
            v = q[k]
            rates = [r for draw in v for r in draw]
            need(min(rates) >= -1.e-8, 'negative rate')
            rows['fig07.csv'].extend(quantile_rows(title, k, (max(r, 0.) for r in rates)))
            if i == 11:
                rows['fig05.csv'].extend(quantile_rows('5', k, cases[i]['raw'][k]))
                for u, column in enumerate(zip(*v, strict=True), start=1):
                    m, se = mean_se(column)
                    rows['fig06.csv'].append(dict(user=u, method=k, mean=m, se=se, y_unit=UNIT,
                        silent_share=sum(x < 1.e-7 for x in column)/N, cutoff=1.e-7, n=N, record=i))


def trajectory(cases, clock, rows):
    q = cases[11]
    need(len(clock['trace']) == len(clock['trace_se']) == 121
         and sum(clock['step_histogram']) == N and 0 <= clock['stops120'] <= N, '120-step trial')
    for k in ('Direct', 'Random', 'Alternating', 'Joint'):
        y = q['methods'][k]['mean_path']
        if k == 'Alternating':
            need(len(y) == 101 and all(near(m, clock['trace'][i], 2.e-7) for i, m in enumerate(y)),
                 'common AO path')
            need(near(y[20], mean_se(q['raw']['AO20'])[0], 2.e-7), '20-cycle endpoint')
            y = clock['trace']
        else:
            need(len(y) == 601, '600-step trial')
        need(all(b+1.e-10 >= a for a, b in zip(y, y[1:])), 'monotone means')
        for j in range(121):
            rows['fig02.csv'].append(dict(step=j, method=k, mean=y[j], unit=UNIT, n=N,
                                        se=clock['trace_se'][j] if k == 'Alternating' else None))


def clock_rows(duration):
    logs = duration['trials']
    need([g['users'] for g in logs] == list(range(1, 7)), 'clock U order')
    out = []
    for u, g in enumerate(logs, 1):
        need(g['n'] == N and len(g['records']) == 6, 'timing coverage')
        for j, trial in enumerate(g['records']):
            repeat, slot = divmod(j, 2)
            expected = ('Trust', 'Alternating')[(repeat+slot+u) % 2]
            need((trial['repeat'], trial['order'], trial['method']) == (repeat, slot, expected),
                 'paired timing order')
            need(0. < trial['phase'] <= trial['total'] and trial['elapsed'] > 0.
                 and 0. <= trial['max_difference'] < 2.e-7, 'clock and score')
        for k in ('Trust', 'Alternating'):
            trials = [r for r in g['records'] if r['method'] == k]
            for part in ('total', 'phase', 'elapsed'):
                v = [r[part] * 1000. / g['n'] for r in trials]
                out.append(dict(users=u, method=k, component=part, runs=len(v), mean=math.fsum(v)/len(v),
                                minimum=min(v), maximum=max(v), unit='ms/channel'))
    return out


def check_clock_svg(raw, times):
    """Read the drawn y ticks. Check all 36 markers and their min/max whiskers."""
    svg = ET.fromstring(raw)
    labels = svg.findall('.//{*}text')
    # Three larger circles in the legend have no timing value.
    circles = [p for p in svg.findall('.//{*}circle') if p.get('r') == '3.45']
    bars = [p for p in svg.findall('.//{*}path') if p.get('stroke-width') == '1.5']
    need(len(circles) == len(bars) == len(times) == 36, 'timing symbols')
    colors = {'total': '#006f60', 'phase': '#b3482a', 'elapsed': '#315995'}
    for t in times:
        left = 76 if t['method'] == 'Trust' else 641
        ys = [(float(a.text), float(a.get('y'))-4.) for a in labels if
              float(a.get('x')) == left-13 and a.get('text-anchor') == 'end']
        (lo, iy), (hi, fy) = min(ys), max(ys)
        need(lo == 0. and hi > lo and iy > fy, 'timing ticks')
        def y(value):
            return iy+(fy-iy)*(value-lo)/(hi-lo)
        color = colors[t['component']]
        x = left+461.*(t['users']-1)/5 + 6*(list(colors).index(t['component'])-1)
        found = [c for c in circles if c.get('stroke') == color and near(float(c.get('cx')), x, .0051)]
        need(len(found) == 1 and near(float(found[0].get('cy')), y(t['mean']), .0051), 'clock mean')
        bar = f"M{x:.2f} {y(t['minimum']):.2f}L{x:.2f} {y(t['maximum']):.2f}"
        need(sum(p.get('stroke') == color and p.get('d') == bar for p in bars) == 1, 'clock range')


def fixed(fields, limits, guard, rows):
    need(len(fields) == 19 and len(limits) == 18 and len(guard['derivatives']) == 18
         and len(guard['test']) == 12, 'statistical workload')
    tau = min([.5]+[v['bounds'][0]['lower'] for v in limits])
    need(tau == guard['common'], 'common target')
    for j, rec in enumerate(limits):
        need((rec['U'], rec['db']) == (j % 6+1, j//6*10), 'statistical grid')
        for w, b in zip((50, 100, None), rec['bounds'], strict=True):
            need(b['watts'] == w and 0. < b['lower'] < b['upper'] and b['minimum_slack'] > 0.,
                 'power bracket')
    beam_errors, margins, power_errors, scores = [], [], [], []
    stopped = Counter()
    selected = Counter()
    pos = 0
    for profile in ('common', 'requested'):
        for a in limits:
            db, u = a['db'], a['U']
            bound, gate = a['bounds'][1], a['profiles'][profile]
            target = tau if profile == 'common' else 10**.3
            ok = bool(gate['feasible'])
            need(near(gate['target'], target, 1.e-10) and bound['upper']-bound['lower'] < 1.e-7,
                 'target or bracket width')
            need(target <= bound['lower'] if ok else target > bound['upper'], 'admission result')
            need(ok == (profile == 'common' or (db, u) == (20, 6)), 'simultaneous availability')
            if profile == 'common':
                need(gate['required'] <= 50.+1.e-6, 'common protected demand')
            if ok:
                q = fields[pos]
                need((q['profile'], q['db'], q['U'], q['starts']) == (profile, db, u, 50)
                     and near(q['target'], target), 'statistical condition')
                d = q['designs']
                need(set(d) == set(FIXED), 'fixed policies')
                for method, base in (('AO', 'TwoStage'), ('AO', 'NoRIS'), ('TwoStage', 'NoRIS')):
                    mean, se = paired(d[method]['mc']['samples'], d[base]['mc']['samples'])
                    rows['statistical-pairs.csv'].append(dict(
                        profile=profile, rician_db=db, users=u, policy=method, reference=base,
                        mean_difference=mean, paired_se=se, n=N, unit=UNIT))
            for method in FIXED:
                line = dict(profile=profile, rician_db=db, users=u, target=gate['target'],
                            lower=bound['lower'], upper=bound['upper'], feasible=ok, method=method,
                            moment=None, mc=None, se=None, unit=UNIT, peak_outage=None, stops=None,
                            chosen_stopped=None, starts=None, n=None, record=None)
                if ok:
                    p = d[method]
                    tests = p['trials']
                    mc = p['mc']
                    need([r['seed'] for r in tests] == list(range(50)), 'seed population')
                    winner = max(range(50), key=lambda j: tests[j]['score'])
                    need(p['index'] == winner and tests[winner]['score'] == p['score'], 'selection')
                    count = sum(r['stopped'] for r in tests)
                    stopped[method] += count
                    selected[method] += tests[winner]['stopped']
                    power_errors += [t['power_error'] for t in tests]
                    margins += [t['protection_margin'] for t in tests]
                    beam_errors.append(beam_error(p['W']))
                    need(len(p['sinr']) == 16 and min(p['sinr'][:-u]) >= target-1.e-8, 'fixed protection')
                    scores.append(abs(math.fsum(math.log2(1+x) for x in p['sinr'][-u:])-p['score']))
                    need(len(mc['samples']) == N and len(mc['outage']) == 16-u and
                         all(0. <= x <= 1. for x in mc['outage']), 'evaluation bank')
                    m, se = mean_se(mc['samples'])
                    need(near(m, mc['mean']) and near(se, mc['se']) and near(m, math.fsum(mc['users'][-u:])),
                         'fixed sample statistics')
                    line.update(moment=p['score'], mc=m, se=se, peak_outage=max(mc['outage']), stops=count,
                                chosen_stopped=tests[winner]['stopped'], starts=50, n=N, record=pos)
                rows['fig10.csv'].append(line)
            pos += int(ok)
    rows['statistical-users.csv'] = statistical_users(fields)
    need(pos == 19 and len(margins) == 2850 and min(margins) >= -1.e-8 and max(power_errors) < 1.e-7
         and len(beam_errors) == 57 and max(scores) < 1.e-8, 'statistical requirements')
    return dict(settings=pos, intervals=54, common_target=tau, trials=len(margins), saved_beams=57,
                rate_samples=57*N, max_beam_error=max(beam_errors), minimum_margin=min(margins),
                max_trial_power_error=max(power_errors), max_score_error=max(scores),
                stopped=stopped, selected_stopped=selected, case13_upper=limits[12]['bounds'][1]['upper'])


def verify_table(name, raw, expected):
    reported = parse(raw)
    need(len(reported) == len(expected) == CSV_COUNTS[name], f'{name} sample count')
    numeric = 0
    for i, (row, want) in enumerate(zip(reported, expected, strict=True), start=1):
        need(set(row) == set(want), f'{name} columns at row {i}')
        for key, value in want.items():
            actual = row[key]
            if isinstance(value, float):
                # The released table writer prints eleven significant digits.
                ok = math.isclose(float(actual), value, rel_tol=5.1e-11, abs_tol=1.e-12)
                numeric += 1
            else:
                ok = actual == ('' if value is None else str(value))
            need(ok, f'{name} row {i} {key}: found {actual}, expected {value}')
    return numeric


def examine(bank):
    rows = {k: [] for k in CSV_COUNTS}
    cases = [json.loads(bank[f'transferred/case-{i:02}.json']) for i in range(35)]
    users = {i: json.loads(bank[f'transferred/users-{i:02}.json']) for i in (5, 11)}
    fields = [json.loads(bank[f'common-fields/field-{j:02}.json']) for j in range(19)]
    limits = [a for d in (0, 10, 20) for a in json.loads(bank[f'common-limit-{d}.json'])]
    guard = json.loads(bank['common-guard.json'])
    stats = fixed(fields, limits, guard, rows)
    inst = instant(cases, rows)
    distributions(cases, users, rows)
    duration = json.loads(bank['duration.json'])
    rows['fig03.csv'] = clock_rows(duration)
    trajectory(cases, duration['trials'][-1], rows)
    need(coverage(cases) == json.loads(bank['instant-admission.json']), 'admission table')
    cells = sum(verify_table(k, bank['figures/'+k], values) for k, values in rows.items())
    for svg in SVGS:
        xml = ET.fromstring(bank['figures/'+svg])
        need(xml.tag.endswith('svg') and 'ONLY' not in ''.join(xml.itertext()), svg)
    check_clock_svg(bank['figures/fig03.svg'], rows['fig03.csv'])
    return dict(instant=inst, statistical=stats, individual_rates=2*7*N*6,
                table_rows=sum(CSV_COUNTS.values()), numeric_cells=cells,
                markers_in_clock_chart=36, clock_residual=max(
                    r['max_difference'] for t in duration['trials'] for r in t['records']))
