"""Reallocate the preceding feasible phase design when a budget increases."""
from collections import defaultdict
import json
import numpy as np

from experiment import pack
from geometry import Setup, need
from moments import Channel
from power import Problem, solve
from replay import HERE, iter_bank, replay
from sweep import mapping

EPS = 1.e-6


def grid():
    groups = defaultdict(list)
    for g, ordinal, series, i, key in mapping():
        if key not in ('AP-AO', 'MR-S-TS', 'MR-TTS-TS'):
            continue
        if g in (2, 3, 4, 5) or (g == 11 and series.startswith('S_')):
            groups[g, series, key.rsplit('-', 1)[0]+'-Joint'].append((ordinal, i))
    for label, seq in groups.items():
        yield label, [i for _, i in sorted(seq)]


def only_budget(x, y, field):
    a, b = dict(x), dict(y)
    need(a.pop(field) < b.pop(field) and a == b, 'increasing single budget')


def design(current, origin, method):
    ch = Channel(Setup(**current['settings']))
    theta = origin['methods'][method]['angles']
    phase = np.exp(1j*np.asarray(theta))
    x = ch.moments(phase)
    mr = None if method == 'AP-Joint' else x.mr('TTS' in method)
    z = solve(Problem(x, mr))
    return pack(method, z, None, None)


def generate(root=HERE):
    output = {}
    for lane in ('base', 'signed'):
        data = list(iter_bank(lane, root))
        comparisons = []
        for (g, series, method), ids in grid():
            origin = ids[0]
            previous = data[origin]['methods'][method]['value']
            for a, b in zip(ids, ids[1:]):
                x, y = data[a], data[b]
                only_budget(x['settings'], y['settings'], 'power' if g <= 3 else 'limit')
                fresh = y['methods'][method]
                trial = design(y, data[origin], method)
                use = trial['certified'] and trial['value'] > fresh['value']+1.e-8
                incumbent = trial if use else fresh
                step = dict(figure=g, series=series, key=method, first=a, second=b, source=origin,
                            previous=previous, local=fresh['value'], reallocated=trial['value'],
                            local_loss=x['methods'][method]['value']-fresh['value'],
                            gap=trial['gap'], used=use, value=incumbent['value'])
                if use:
                    step['witness'] = trial
                else:
                    origin = b
                previous = incumbent['value']
                comparisons.append(step)
        output[lane] = dict(records=comparisons,
                            local_declines=sum(r['local_loss'] > EPS for r in comparisons),
                            final_declines=sum(r['previous']-r['value'] > EPS for r in comparisons),
                            replacements=sum(r['used'] for r in comparisons),
                            improvements=sum(r['value']-r['local'] > EPS for r in comparisons),
                            maximum_gain=max(r['value']-r['local'] for r in comparisons),
                            max_gap=max(r['gap'] for r in comparisons))
    verify(root, output)
    return output


def verify(root=HERE, table=None):
    if table is None:
        table = json.loads((root/'budget.json').read_bytes())
    max_delta = 0.
    controls = 0
    for lane in ('base', 'signed'):
        data = list(iter_bank(lane, root))
        seg = table[lane]
        need(len(seg['records']) == 220 and seg['final_declines'] == 0, 'comparison count')
        todo = iter(seg['records'])
        for (g, series, method), ids in grid():
            origin = ids[0]
            previous = data[origin]['methods'][method]['value']
            for a, b in zip(ids, ids[1:]):
                row = next(todo)
                need([row[k] for k in ('figure', 'series', 'key', 'first', 'second', 'source')]
                     == [g, series, method, a, b, origin], 'grid and phase source')
                current = data[b]
                local = current['methods'][method]
                need(abs(previous-row['previous']) < 1.e-9 and
                     abs(local['value']-row['local']) < 1.e-9, 'original solutions')
                if row['used']:
                    angles = data[origin]['methods'][method]['angles']
                    z = dict(row['witness'], angles=angles)
                    endpoint = dict(settings=current['settings'], methods={method:z})
                    delta = replay(endpoint)[0][1]
                    need(z['certified'] and abs(z['value']-row['reallocated']) < 1.e-9, 'new budget witness')
                    max_delta = max(max_delta, delta)
                    controls += 1
                else:
                    z = local
                    origin = b
                need(abs(row['value']-z['value']) < 1.e-9 and
                     row['value'] >= max(previous, row['local'])-EPS, 'retained feasible lower value')
                previous = z['value']
        need(next(todo, None) is None, 'all budget pairs')
    return dict(comparisons=440, replacements=controls, max_delta=max_delta)


if __name__ == '__main__':
    values = generate()
    print(verify(table=values))
    for k, v in values.items():
        print(k, {n: t for n, t in v.items() if n != 'records'})
