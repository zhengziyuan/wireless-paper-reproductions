"""Validate the paired resource path and draw both retained and fresh values."""
import argparse
from collections import defaultdict
import csv
from dataclasses import replace
from pathlib import Path
import sys
from statistics import median

import numpy as np

from propagate import COOP, HERE, channels, fields, need
from wave_report import case, emit, records
from wave_budget import candidate, phases
from grouped_time import GROUPS, MIN_SECONDS, group
from clean_model import designs
from panels import strategies

sys.path.insert(0, str(COOP/'continuation'))
from plot_continuation import METHODS, close, figure, grid


def same_channel(lower, higher, f):
    """Explicit physical equality at both ends of an increasing-budget step."""
    name = 'power' if f < 4 else 'limit'
    need(getattr(lower, name) < getattr(higher, name), 'increasing resource')
    need(replace(lower, **{name: getattr(higher, name)}) == higher, 'all other parameters fixed')
    x, a = fields(lower, 'sphere')
    y, b = fields(higher, 'sphere')
    need(np.array_equal(a, b), 'starting correction')
    for key in x:
        if key == 'gain':
            need(all(np.array_equal(x[key][k], y[key][k]) for k in x[key]), 'constant gains')
        else:
            need(np.array_equal(x[key], y[key]), 'constant propagation')


def rows(f):
    with f.open(encoding='utf8', newline='') as fp:
        return list(csv.DictReader(fp))


def products(root=HERE):
    src = [r for r in rows(root/'curves.csv') if int(r['figure']) in range(2, 6)]
    fresh = {(int(r['figure']), float(r['x']), r['scheme']): r for r in src}
    extra = rows(root/'adjacent.csv')
    trials = {(int(r['figure']), float(r['x']), r['method']): r for r in extra}
    expected = {(f, x, m) for f in range(2, 6) for x in grid(f) for m in METHODS}
    need(len(src) == len(extra) == len(expected) == 472 and set(fresh) == set(trials) == expected,
         'paired figure cells')
    controls = sum(1 for r in extra if r['prior_phase'])
    need(controls == 440, 'transition coverage')
    schedules = {(f, x): cfg for f, x, cfg in designs() if f in range(2, 6)}
    plots = {}
    for f in range(2, 6):
        panels, curves = defaultdict(list), []
        prior = None
        for x in grid(f):
            cfg = schedules[f, x]
            if prior is not None:
                same_channel(prior, cfg, f)
            for method in METHODS:
                r, t = fresh[f, x, method], trials[f, x, method]
                group = panels[f, method]
                fresh_min = min(float(r[f'sinr_{i+1}']) for i in range(6))
                kept_min = min(float(t[f'sinr_{i+1}']) for i in range(6))
                need(close(r['watts'], cfg.power) and close(r['limit'], cfg.limit) and
                     close(r['leo_db'], cfg.leo_db) and close(r['ground_db'], cfg.ground_db),
                     'physical grid')
                need(r['case'] == t['case'] and close(r['minimum'], fresh_min) and
                     close(t['fresh'], fresh_min) and close(t['retained'], kept_min)
                     and close(t['gain'], kept_min-fresh_min), 'six-user scores')
                need(0 < fresh_min <= kept_min+1.e-10, 'nondecreasing selection')
                if not group:
                    need(not t['prior_phase'] and not t['trial'], 'starting budget')
                    take = False
                else:
                    prev = group[-1]
                    need(t['prior_phase'] == prev['phase'] and int(t['passed']) == 1 and
                         abs(float(t['gap'])) <= 2.e-7 and float(t['dense_error']) < 1.e-6, 'prior phase')
                    need(float(t['maximum_power']) <= cfg.power+1.e-7 and
                         float(t['gt']) <= cfg.limit+1.e-8, 'feasible budgets')
                    need(kept_min >= prev['kept']-1.e-6*max(1., prev['kept']), 'resource monotonicity')
                    take = float(t['trial']) > fresh_min+1.e-9*max(1., fresh_min)
                need(close(kept_min, t['trial'] if take else fresh_min), 'selected score')
                need(t['selected_phase'] == (t['prior_phase'] if take else t['case']), 'selected phase')
                group.append(dict(x=x, fresh=fresh_min, kept=kept_min, phase=t['selected_phase'],
                                  gain=float(t['gain']), take=take))
                curves.append(dict(x=x, value=kept_min, scheme=method, leo_db=cfg.leo_db))
            prior = cfg
        sheet = strategies(f, curves).replace('SIGNED DIRECTIONS', 'SPHERICAL RIS LINK · EXTRA POWER STEP')
        note = ('AO alternates beams and phases. PA reuses the adaptive phases. '
                'TS designs phases in two stages. Each direct baseline omits the RIS.')
        need(sheet.count(note) == 2, 'caption and description')
        sheet = sheet.replace(note, 'Compare a fresh solve with a new power allocation at the last retained phase. PA may retain an earlier AP phase.')
        plots[f'retained-{f:02d}.svg'] = sheet
        overlay = figure(panels, f)
        overlay = overlay.replace('Six users    /    Minimum only    /    Linear units',
                                  'Spherical terminal link   /   Minimum of six users   /   Linear')
        plots[f'adjacent-{f:02d}.svg'] = overlay
    return plots


def incremental_cost(root=HERE):
    """One timed operation replays the 440 extra power steps, including dense checks."""
    bank, _ = records(root, 'sphere')
    by_name = {case(cfg, row): cfg for cfg, row in bank.items()}
    work, expected = [], []
    for row in rows(root/'adjacent.csv'):
        if not row['prior_phase']:
            continue
        cfg, old = (by_name[row[k]] for k in ('case', 'prior_phase'))
        m = row['method']
        work.append((channels(cfg, 'sphere')[0][m.endswith('NoRIS')], m, phases(bank[old], m)))
        expected.append(float(row['trial']))
    need(len(work) == len(expected) == 440, 'full incremental benchmark')

    def operation(validate=False):
        count, total = 0, 0.
        for i, args in enumerate(work):
            p, _ = candidate(*args)
            if validate:
                need(abs(p['trial']-expected[i]) < 1.e-6*max(1., expected[i]), 'power trial drift')
            count += p['passed']
            total += p['trial']
        return dict(certified=count == len(work), value=total)

    warm = operation(True)
    need(warm['certified'], 'benchmark warm-up')
    batches = [group(operation, warm['value']) for _ in range(GROUPS)]
    return dict(operation='440 extra power steps with dense replay', steps=len(work), warmups=1,
                target_s=MIN_SECONDS, batches=batches,
                wall_median_s=median(row['per_call'][0] for row in batches),
                cpu_median_s=median(row['per_call'][1] for row in batches))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--root', type=Path, default=HERE)
    cli.add_argument('--out', type=Path, required=True)
    cli.add_argument('--measure', action='store_true')
    args = cli.parse_args()
    files = products(args.root)
    if args.measure:
        files['adjacent-clocks.json'] = incremental_cost(args.root)
    emit(args.out, files)
