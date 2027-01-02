"""Time the cooperative Figure 13 controls at the journal caption's 10/9 dB."""
import argparse
from dataclasses import replace
import math
import os
from pathlib import Path
from statistics import median
import sys
import time

import numpy as np
import scipy

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'propagation'))
from wave_clocks import LANES, spherical
from wave_report import emit
from geometry import need
from grouped_time import GROUPS, MIN_SECONDS, TIMED, group, kernels
from clean_table import read, table
from clean_timing import layouts as reference_layouts
from panels import timing


def layouts():
    """Keep the four apertures and budgets. Change only the ground Rician factor."""
    return [replace(x, ground_db=9.) for x in reference_layouts()]


def measure():
    """One warm-up per cell, then rotate all three indices before each new group."""
    operations, batches = {}, {}
    for lane in LANES:
        log = dict(target=MIN_SECONDS, repeats=GROUPS, warmups=1,
                   wall_resolution=time.get_clock_info('perf_counter').resolution,
                   cpu_resolution=time.get_clock_info('process_time').resolution, layouts=[])
        for i, cfg in enumerate(layouts()):
            ops = kernels(cfg) if lane == 'signed_one' else spherical(cfg, 1 if lane == 'sphere_one' else 3)
            operations[lane, i] = ops
            methods = {}
            for name in TIMED:
                z = ops[name]()
                need(z['certified'], 'warm-up power check')
                methods[name] = dict(value=z['value'], groups=[], price_correction='price_correction' in z)
            log['layouts'].append(dict(settings=cfg.fields(), methods=methods))
        batches[lane] = log
    for rep in range(GROUPS):
        for offset in range(4):
            i = (rep+offset) % 4
            for k in range(len(TIMED)):
                name = TIMED[(rep+i+k) % len(TIMED)]
                for shift in range(len(LANES)):
                    lane = LANES[(rep+i+k+shift) % len(LANES)]
                    cell = batches[lane]['layouts'][i]['methods'][name]
                    cell['groups'].append(group(operations[lane, i][name], cell['value']))
    software = dict(python='.'.join(str(i) for i in sys.version_info[:3]),
                    numpy=np.__version__, scipy=scipy.__version__, system=sys.platform)
    workers = {k: os.environ[k] for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')
               if os.environ.get(k, '').isdigit()}
    return dict(versions=software, workers=workers, batches=batches)


def summarize(log):
    """Require the actual 10/9 dB configurations and both raw clock readings."""
    need(log['warmups'] == 1 and log['repeats'] == GROUPS == 5 and
         log['target'] == MIN_SECONDS == .5 and len(log['layouts']) == 4, 'protocol')
    rows = []
    for i, (entry, cfg) in enumerate(zip(log['layouts'], layouts())):
        need(entry['settings'] == cfg.fields() and (cfg.leo_db, cfg.ground_db) == (10, 9),
             'caption factors or geometry')
        need(set(entry['methods']) == set(TIMED), 'six kernels')
        for name in TIMED:
            cell = entry['methods'][name]
            groups = cell['groups']
            need(len(groups) == GROUPS and cell['value'] > 0., 'five groups and valid minimum')
            for g in groups:
                n = g['calls']
                need(type(n) is int and n > 0 and abs(g['value']-cell['value']) < 1.e-8,
                     'group count and endpoint')
                need(len(g['per_call']) == 2, 'two clocks')
                for t, key in enumerate(('wall_s', 'cpu_s')):
                    v = g[key]
                    need(math.isfinite(v) and v >= MIN_SECONDS and
                         abs(v/n-g['per_call'][t]) < 1.e-12, 'raw timer or scaling')
            line = dict(layout=i, scheme=name, calls=sum(g['calls'] for g in groups))
            for clock in ('wall', 'cpu'):
                ms = [1000.*g[clock+'_s']/g['calls'] for g in groups]
                for key, fn in [('median', median), ('min', min), ('max', max)]:
                    line[f'{clock}_{key}_ms'] = fn(ms)
            rows.append(dict(**line, minimum=cell['value'], price_correction=int(cell['price_correction'])))
    return rows


def products(data):
    """Rebuild every table and SVG from the same measured groups."""
    need(tuple(LANES) == ('signed_one', 'sphere_one', 'sphere_three') and
         set(data['batches']) == set(LANES), 'interleaved controls')
    summary, plots, cells = [], {}, {}
    for lane in LANES:
        items = summarize(data['batches'][lane])
        summary.extend(dict(control=lane, **r) for r in items)
        for r in items:
            cells.setdefault((r['layout'], r['scheme']), {})[lane] = r
        if lane != 'signed_one':
            svg = timing(items).replace('SIGNED DIRECTIONS', 'RIS–USER SPHERICAL PHASE')
            svg = svg.replace('Both Rician factors 10 dB', 'LEO 10 dB   ·   RIS to user 9 dB')
            svg = svg.replace('Median and range of five timed groups per method',
                              'Five groups per method, median and range')
            need('RIS to user 9 dB' in svg and 'Both Rician factors' not in svg, 'factor labels')
            if lane == 'sphere_three':
                svg = svg.replace('One phase start', 'Three phase starts')
            plots['figure-13.svg' if lane == 'sphere_one' else 'three-starts.svg'] = svg
    pairs = []
    for (i, name), cell in sorted(cells.items()):
        pair = dict(layout=i, scheme=name)
        for clock in ('wall', 'cpu'):
            a, b, c = (cell[lane][clock+'_median_ms'] for lane in LANES)
            pair[clock+'_signed_one_ms'] = a
            pair[clock+'_sphere_one_ms'] = b
            pair[clock+'_sphere_three_ms'] = c
            pair[clock+'_sphere_over_signed'] = b/a
            pair[clock+'_three_over_one'] = c/b
        pairs.append(pair)
    need(len(pairs) == 24 and len(summary) == 72, 'benchmark coverage')
    return {'clocks.json': data, 'clock-summary.csv': table(summary), 'clock-pairs.csv': table(pairs), **plots}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--measure', action='store_true')
    mode.add_argument('--read', type=Path, metavar='CLOCKS_JSON')
    parser.add_argument('--out', type=Path, required=True, help='new directory')
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False, parents=True)
    emit(args.out, products(measure() if args.measure else read(args.read)))
