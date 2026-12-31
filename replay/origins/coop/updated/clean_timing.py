"""Measure signed-direction kernels on two constellations and two single arrays."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
from statistics import median
import time

from clean_model import Wide, Setup, need
from grouped_time import kernels, group, GROUPS, MIN_SECONDS, TIMED


def layouts():
    first = Setup(signed=True, leo_db=10, ground_db=10)
    single = replace(first, single=1.25, power=150.)
    return [first, replace(first, cells=15), single, Wide(**single.fields())]


def measured():
    items = []
    work = []
    for cfg in layouts():
        calls = kernels(cfg)
        work.append(calls)
        recordings = {}
        for name in TIMED:
            warm = calls[name]()
            need(warm['certified'], 'warm start')
            recordings[name] = dict(value=warm['value'], groups=[])
        items.append(dict(settings=cfg.fields(), methods=recordings))
    for rep in range(GROUPS):
        for j in range(len(items)):
            i = (rep+j) % len(items)
            for k in range(len(TIMED)):
                name = TIMED[(rep+i+k) % len(TIMED)]
                r = items[i]['methods'][name]
                r['groups'].append(group(work[i][name], r['value']))
    result = dict(target=MIN_SECONDS, repeats=GROUPS, warmups=1,
                  wall_resolution=time.get_clock_info('perf_counter').resolution,
                  cpu_resolution=time.get_clock_info('process_time').resolution,
                  layouts=items)
    verify(result)
    return result


def verify(data):
    need(data['warmups'] == 1 and data['repeats'] == GROUPS and
         data['target'] == MIN_SECONDS and len(data['layouts']) == 4, 'timing protocol')
    stats = []
    for j, (entry, cfg) in enumerate(zip(data['layouts'], layouts())):
        need(entry['settings'] == cfg.fields() and set(entry['methods']) == set(TIMED), 'timing geometry')
        for name in TIMED:
            cell = entry['methods'][name]
            need(len(cell['groups']) == GROUPS, 'five time groups')
            summary = dict(layout=j, scheme=name)
            for i, clock in enumerate(('wall', 'cpu')):
                values = []
                calls = 0
                for row in cell['groups']:
                    n = row['calls']
                    elapsed = row[clock+'_s']
                    need(n == int(n) and n >= 1 and elapsed >= MIN_SECONDS, 'resolved clock')
                    need(abs(row['value']-cell['value']) < 1.e-8, 'repeatable result')
                    need(abs(elapsed/n-row['per_call'][i]) < 1.e-12, 'time normalization')
                    values.append(1000.*elapsed/n)
                    calls += n
                summary['calls'] = calls
                summary[clock+'_median_ms'] = median(values)
                summary[clock+'_min_ms'] = min(values)
                summary[clock+'_max_ms'] = max(values)
            stats.append(summary)
    need(len(stats) == 24, 'measurements')
    return stats


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path, help='results directory created by clean_model.py')
    root = parser.parse_args().out
    need(root.is_dir() and not (root/'clocks.json').exists(), 'timing output')
    with (root/'clocks.json').open('x', encoding='utf8', newline='\n') as f:
        json.dump(measured(), f, allow_nan=False, indent=1)
        f.write('\n')
