"""Optional increasing-budget control with a physically feasible phase candidate.

All inputs are new signed-direction designs. The twelve primary panels remain
unchanged. Each extra candidate requires a fresh power solve and dense replay.
"""
from collections import Counter
import argparse
import csv
import io
import math
from pathlib import Path
import numpy as np

from clean_model import HERE, METHODS, designs, need
from clean_table import states, table
from geometry import links
from moments import Channel, norm2
from power import Problem, solve
from replay import independent


def phases(record, method):
    if method.endswith('NoRIS'):
        return None
    name = 'AP-AO' if method.endswith('-PA') else method
    return np.exp(1j*np.asarray(record['methods'][name]['angles']))


def candidate(ch, method, phase):
    state = ch.moments(ch.default if phase is None else phase)
    ap = method.startswith('AP')
    mr = None if ap else state.mr('TTS' in method)
    out = solve(Problem(state, mr))
    weights = norm2(out['v']) if ap else out['v']
    r, upper, watts, gt, _ = independent(state, out['t']/state.offset, out['rho'], weights, method)
    delta = max(np.max(abs(r-out['sinr'])), abs(upper-out['upper']),
                np.max(abs(watts-out['power'])), abs(gt-out['gt']))
    need(delta < 1.e-6, 'carried phase replay')
    need(max(watts) <= ch.cfg.power+1.e-7 and gt <= ch.cfg.limit+1.e-8, 'carried phase feasibility')
    return dict(trial=float(min(r)), trial_bound=float(upper), trial_gap=float(out['gap']),
                trial_certified=int(out['certified']), trial_watts=float(max(watts)),
                trial_gt=float(gt), dense_error=float(delta))


def study(root=HERE):
    bank, _ = states(root)
    rows = []
    choices = Counter()
    for fig in (2, 3, 4, 5):
        grid = sorted((x, c) for g, x, c in designs() if g == fig)
        saved = {}
        for x, cfg in grid:
            row = bank[cfg]
            base = f"M{row['id']:03d}"
            data = links(cfg)
            channels = [Channel(cfg, direct, data) for direct in (False, True)]
            for method in METHODS:
                fresh = row['methods'][method]['value']
                record = dict(figure=fig, x=x, case=base, method=method, fresh=fresh)
                current = base, phases(row, method), fresh
                if method in saved:
                    previous, phase, level = saved[method]
                    trial = candidate(channels[method.endswith('NoRIS')], method, phase)
                    if trial['trial'] > fresh+1.e-9*max(1., fresh):
                        current = previous, phase, trial['trial']
                        choices[method] += 1
                    need(current[2] >= level-1.e-6*max(1., level), 'relaxed budget')
                else:
                    previous = ''
                    trial = dict(trial='', trial_bound='', trial_gap='', trial_certified='',
                                 trial_watts='', trial_gt='', dense_error='')
                saved[method] = current
                rows.append(dict(**record, previous_phase=previous, **trial, selected_phase=current[0],
                                 retained=current[2], gain=current[2]-fresh))
    tests = [r for r in rows if r['previous_phase']]
    need(len(rows) == 472 and len(tests) == 440, 'all adjacent controls')
    stats = dict(rows=len(rows), extra_designs=len(tests), carried=dict(choices),
                 maximum_improvement=max(r['gain'] for r in rows),
                 maximum_dense_error=max(r['dense_error'] for r in tests),
                 unclosed=sum(not r['trial_certified'] for r in tests))
    return table(rows), stats


def verify(root=HERE):
    expected = list(csv.DictReader(io.StringIO((root/'continuation.csv').read_text('utf8'))))
    text, stats = study(root)
    measured = list(csv.DictReader(io.StringIO(text)))
    need(len(expected) == len(measured), 'ordered phase path')
    max_change = 0.
    for saved, new in zip(expected, measured):
        need(all(saved[k] == new[k] for k in ('case', 'figure', 'x', 'method')), 'phase path key')
        baseline, value = float(saved['fresh']), float(saved['retained'])
        need(math.isclose(baseline, float(new['fresh']), rel_tol=1.e-11), 'same initial design')
        need(math.isclose(value-baseline, float(saved['gain']), abs_tol=1.e-10), 'reported phase gain')
        if saved['previous_phase']:
            trial = float(saved['trial'])
            take = trial > baseline+1.e-9*max(1., baseline)
            source = saved['previous_phase'] if take else saved['case']
            need(saved['selected_phase'] == source, 'stored policy')
            need(math.isclose(value, trial if take else baseline, rel_tol=1.e-10), 'retained score')
            need(float(saved['dense_error']) < 1.e-6 and float(saved['trial_gap']) <= 2.e-7,
                 'saved power replay')
        max_change = max(max_change, abs(value-float(new['retained']))/max(1., value))
    need(max_change < 1.e-5, 'retained score across power solves')
    return dict(maximum_relative_drift=max_change, **stats)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--new', type=Path, help='fresh run directory with completed states')
    folder = cli.parse_args().new
    if folder is None:
        print(verify())
    else:
        text, scores = study(folder)
        with (folder/'continuation.csv').open('x', encoding='utf8', newline='\n') as file:
            file.write(text)
        print(scores)
