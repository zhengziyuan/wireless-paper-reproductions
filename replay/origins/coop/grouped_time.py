"""Figure 13 benchmark. Amortize CPU timer resolution over independent timed groups."""
import argparse
import json
from pathlib import Path
import time

import numpy as np

from angles import adaptive, two_stage
from experiment import multistart
from geometry import links, need
from moments import Channel
from power import Problem, solve
from sweep import timings, TIMED

GROUPS = 5
MIN_SECONDS = .5


def kernels(cfg):
    """Build fixed starting states once and return single-start operations."""
    raw = links(cfg)
    direct = Channel(cfg, True, raw)
    no = direct.moments(direct.default)
    ch = Channel(cfg, False, raw)

    def direct_ap():
        return solve(Problem(no))

    init = direct_ap()

    def ao():
        return multistart(lambda p: adaptive(ch, init, p), ch, 1)[0]

    _, phi, _ = multistart(lambda p: adaptive(ch, init, p), ch, 1)
    state = ch.moments(phi)

    def matched(tts):
        first = solve(Problem(no, no.mr(tts)))

        def transfer():
            return solve(Problem(state, state.mr(tts)))

        def two():
            return multistart(lambda p: two_stage(ch, tts, first, p), ch, 1)[0]

        return transfer, two

    operations = {'AP-NoRIS': direct_ap, 'AP-AO': ao}
    for tts, stem in [(False, 'MR-S'), (True, 'MR-TTS')]:
        operations[stem+'-PA'], operations[stem+'-TS'] = matched(tts)
    need(operations.keys() == set(TIMED), 'same kernel list')
    return operations


def group(operation, value, target=MIN_SECONDS):
    """Every recorded group crosses the target on both clocks."""
    n = 0
    batch = 1
    wall0, cpu0 = time.perf_counter_ns(), time.process_time_ns()
    while True:
        for _ in range(batch):
            result = operation()
        n += batch
        cpu = (time.process_time_ns()-cpu0)/1.e9
        wall = (time.perf_counter_ns()-wall0)/1.e9
        if min(cpu, wall) >= target:
            break
        need(wall < 8. and n < 65536, 'group timer is advancing')
        # Limit warm clock extrapolation so a zero first CPU tick does
        # not cause an excessive number of evaluations.
        expected = n*target/max(.001, min(cpu, wall))
        batch = max(1, min(3*n, int(.95*(expected-n))))
    need(result['certified'] and abs(result['value']-value) < 1.e-8, 'same kernel result')
    return dict(calls=n, wall_s=wall, cpu_s=cpu, per_call=[wall/n, cpu/n],
                value=result['value'])


def measure():
    settings = timings()
    work = [kernels(c) for c in settings]
    records = []
    # One full warm-up call of each kernel on each configuration.
    for cfg, bank in zip(settings, work):
        methods = {}
        for name in TIMED:
            z = bank[name]()
            need(z['certified'], 'warm-up endpoint')
            methods[name] = dict(value=z['value'], groups=[])
        records.append(dict(config=cfg.fields(), methods=methods))

    for repeat in range(GROUPS):
        for offset in range(len(settings)):
            i = (offset+repeat) % len(settings)
            for k in range(len(TIMED)):
                key = TIMED[(k+repeat+i) % len(TIMED)]
                cell = records[i]['methods'][key]
                cell['groups'].append(group(work[i][key], cell['value']))

    for row in records:
        for cell in row['methods'].values():
            times = np.asarray([q['per_call'] for q in cell['groups']])
            cell['median'] = np.median(times, axis=0).tolist()
            cell['range'] = [times.min(axis=0).tolist(), times.max(axis=0).tolist()]
    return dict(pair=['wall_s', 'cpu_s'], warmups=1, repeats=GROUPS, target_s=MIN_SECONDS,
                wall_resolution=time.get_clock_info('perf_counter').resolution,
                cpu_resolution=time.get_clock_info('process_time').resolution,
                measurements=records)

def check(record, single):
    need(record['target_s'] == MIN_SECONDS and record['repeats'] == GROUPS,
         'group count and target duration')
    need(len(record['measurements']) == len(single) == 3, 'three measurements')
    total, count, least = 0, 0, float('inf')
    for old, new in zip(single, record['measurements']):
        need(old['config'] == new['config'] and old['methods'].keys() == new['methods'].keys(),
             'matching settings')
        for key, item in new['methods'].items():
            prior = old['methods'][key]
            # A separate run can end at a slightly different phase.
            need(abs(item['value']-prior['min_sinr']) < 2.e-5, 'same operating point')
            need(len(item['groups']) == GROUPS, 'group count')
            for z in item['groups']:
                n = z['calls']
                least = min(least, z['wall_s'], z['cpu_s'])
                total += n
                count += 1
                need(n >= 1 and n == int(n) and least >= MIN_SECONDS, 'both clocks')
                need(abs(z['value']-item['value']) < 1.e-8, 'group endpoint')
                np.testing.assert_allclose(z['per_call'], [z['wall_s']/n, z['cpu_s']/n], rtol=1.e-12)
            times = np.array([g['per_call'] for g in item['groups']])
            np.testing.assert_allclose(item['median'], np.median(times, axis=0), rtol=1.e-12)
            np.testing.assert_allclose(item['range'], [times.min(axis=0), times.max(axis=0)], rtol=1.e-12)
    return dict(groups=count, measured_calls=total, minimum_observed_seconds=least)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output', type=Path, help='new JSON file')
    target = cli.parse_args().output
    need(not target.exists(), 'choose a new output file')
    report = measure()
    with target.open('x', encoding='utf8', newline='\n') as f:
        json.dump(report, f, allow_nan=False, indent=1)
        f.write('\n')
