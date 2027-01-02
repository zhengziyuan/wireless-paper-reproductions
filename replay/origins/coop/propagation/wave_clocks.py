"""Interleaved signed, spherical and multistart clocks using the same timed scopes."""
import argparse
import os
from pathlib import Path
import sys
import time

import numpy as np
import scipy

from propagate import HERE, fields, need
from wave_prices import certify
from wave_report import emit
from angles import adaptive, two_stage
from clean_table import read, table
from clean_timing import layouts, verify
from experiment import multistart
from grouped_time import GROUPS, MIN_SECONDS, TIMED, group, kernels
from moments import Channel
from panels import timing
from power import Problem, solve

LANES = ('signed_one', 'sphere_one', 'sphere_three')


def spherical(cfg, count):
    raw, rotation = fields(cfg, 'sphere')
    direct, ch = [Channel(cfg, flag, raw) for flag in (True, False)]
    no = direct.moments(direct.default)
    start = Channel(cfg, False, dict(raw, r=raw['r']*rotation))

    def allocate(x, tts=None):
        problem = Problem(x, None if tts is None else x.mr(tts))
        return certify(problem, solve(problem))

    first = allocate(no)

    def angular(operation, tts):
        sol, p, _ = multistart(lambda z: operation(z*rotation), start, count)
        if not sol['certified']:
            x = ch.moments(p)
            sol = certify(Problem(x, None if tts is None else x.mr(tts)), sol)
        return sol, p

    def ap(p):
        return adaptive(ch, first, p)

    _, phase = angular(ap, None)
    state = ch.moments(phase)

    def matched(tts):
        base = allocate(no, tts)
        def stage(p):
            return two_stage(ch, tts, base, p)
        return lambda: allocate(state, tts), lambda: angular(stage, tts)[0]

    operations = {'AP-NoRIS': lambda: allocate(no), 'AP-AO': lambda: angular(ap, None)[0]}
    for tts, label in ((False, 'MR-S'), (True, 'MR-TTS')):
        operations[label+'-PA'], operations[label+'-TS'] = matched(tts)
    need(set(operations) == set(TIMED), 'clock kernels')
    return operations


def measured():
    """Warm each kernel once. Rotate the layout, method and lane order."""
    bench, logs = {}, {}
    for lane in LANES:
        bench[lane] = []
        data = []
        for cfg in layouts():
            ops = kernels(cfg) if lane == 'signed_one' else spherical(cfg, 1 if lane == 'sphere_one' else 3)
            bench[lane].append(ops)
            methods = {}
            for key in TIMED:
                z = ops[key]()
                need(z['certified'], 'clock warm-up')
                methods[key] = dict(value=z['value'], groups=[], price_correction='price_correction' in z)
            data.append(dict(settings=cfg.fields(), methods=methods))
        logs[lane] = dict(target=MIN_SECONDS, repeats=GROUPS, warmups=1,
                          wall_resolution=time.get_clock_info('perf_counter').resolution,
                          cpu_resolution=time.get_clock_info('process_time').resolution, layouts=data)
    for rep in range(GROUPS):
        for j in range(4):
            i = (rep+j) % 4
            for k in range(len(TIMED)):
                key = TIMED[(rep+i+k) % len(TIMED)]
                for b in range(len(LANES)):
                    lane = LANES[(rep+i+k+b) % len(LANES)]
                    cell = logs[lane]['layouts'][i]['methods'][key]
                    cell['groups'].append(group(bench[lane][i][key], cell['value']))
    versions = dict(python='.'.join(map(str, sys.version_info[:3])), numpy=np.__version__,
                    scipy=scipy.__version__, system=sys.platform)
    workers = {k: os.environ[k] for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')
               if os.environ.get(k, '').isdigit()}
    return dict(versions=versions, workers=workers, batches=logs)


def products(data):
    need(set(data['batches']) == set(LANES), 'clock controls')
    summary, plots, by_method = [], {}, {}
    for lane in LANES:
        log = data['batches'][lane]
        items = verify(log)
        for r in items:
            k, name = r['layout'], r['scheme']
            method = log['layouts'][k]['methods'][name]
            by_method.setdefault((k, name), {})[lane] = r
            summary.append(dict(control=lane, **r, minimum=method['value'],
                                price_correction=int(method['price_correction'])))
        if lane == 'signed_one':
            continue
        title = 'RIS–USER SPHERICAL PHASE'
        sheet = timing(items).replace('SIGNED DIRECTIONS', title)
        if lane == 'sphere_three':
            sheet = sheet.replace('One phase start', 'Three phase starts')
        name = 'figure-13.svg' if lane == 'sphere_one' else 'three-starts.svg'
        plots[name] = sheet
    pairs = []
    for (i, name), item in sorted(by_method.items()):
        row = dict(layout=i, scheme=name)
        for k in ('wall', 'cpu'):
            x, y, z = (item[lane][k+'_median_ms'] for lane in LANES)
            row.update({k+'_signed_one_ms': x, k+'_sphere_one_ms': y, k+'_sphere_three_ms': z,
                        k+'_sphere_over_signed': y/x, k+'_three_over_one': z/y})
        pairs.append(row)
    need(len(summary) == 72 and len(pairs) == 24, 'same-session pairs')
    return {'clocks.json': data, 'clock-summary.csv': table(summary), 'clock-pairs.csv': table(pairs), **plots}


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument('--measure', action='store_true')
    mode.add_argument('--read', type=Path, metavar='CLOCKS_JSON')
    cli.add_argument('--out', type=Path, required=True)
    args = cli.parse_args()
    emit(args.out, products(measured() if args.measure else read(args.read)))
