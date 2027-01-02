"""Recompute the two height settings and the matching zero-height control.

    python -B deploy.py NEW_FOLDER

The run has no data inputs. The original zero-height results are not loaded.
Use check.py --run NEW_FOLDER afterwards for the comparison.
"""

import argparse
import json
import os
from pathlib import Path

for _thread in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'BLIS_NUM_THREADS',
                'NUMEXPR_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[_thread] = '1'

from earth_model import HEIGHTS, geometry, links, need
from stage_prices import checked, details
from price_balance import guarded, check_witnesses
from solve_mounts import (cases, solve_one as control, Channel, Problem, multistart,
                          check, Prices, SEEDS, METHODS, POWER, pack)
from angles import mr_objective, maximize, phase_summary


def fixed(state, fast):
    return Problem(state, None if fast is None else state.mr(fast))


def matched(ch, fast, base, start, events, seed, history):
    """The two-stage schedule of angles.py with checked power solves.

    MR does not depend on the price vectors. Any price repair here preserves
    the primal coefficients. The audit records both the refresh and final gap.
    """
    theta, first = maximize(mr_objective(ch, base['v'], fast, 1.), start)
    reset = checked(fixed(ch.moments(theta), fast), None, events, seed, 1)
    steps = [first]
    mu = 1.
    while mu >= .001:
        theta, item = maximize(mr_objective(ch, reset['v'], fast, mu), theta)
        steps.append(item)
        mu *= .5
    out = checked(fixed(ch.moments(theta), fast), None, events, seed, 2)
    gaps = [reset['gap'], out['gap']]
    history.append(dict(values=[reset['value'], out['value']], gaps=gaps))
    return out, theta, dict(refresh=reset['value'], max_power_gap=max(gaps),
                            progression=[r['final'] for r in steps], **phase_summary(steps))


def endpoint(name, z, theta=None, meta=None):
    saved = pack(name, z, theta, meta)
    # stage_prices.checked closes prices before multistart ranks the run.
    # The old replay convention used price_correction only AFTER ranking.
    if 'price_correction' in saved:
        saved['before_selection'] = saved.pop('price_correction')
    need(saved['certified'], 'open fixed-phase bound at '+name)
    return saved


def solve(tag, key, index, cfg):
    fields, rotate = links(cfg, tag)
    ch, direct = [Channel(cfg, flag, fields) for flag in (False, True)]
    zero = direct.moments(direct.default)
    origin = Channel(cfg, False, dict(fields, r=fields['r']*rotate))
    log = Prices()
    log.case = key
    methods, events, history, seeds = {}, {}, {}, {}
    ap = None
    with log.installed():
        for j, fast in enumerate((None, False, True)):
            if cfg.single and fast is False:
                continue
            source = POWER[j]
            base = checked(fixed(zero, fast), None, events.setdefault(source, []), -1, 0)
            seeds[source] = details(base)
            if not cfg.single:
                methods[source] = endpoint(source, base)
            if fast is not None and not cfg.single:
                # A PA result must follow the actual guarded AP selection.
                label = METHODS[j+3]
                hold = checked(fixed(ap, fast), None, events.setdefault(label, []), -1, 0)
                methods[label] = endpoint(label, hold)
            name = 'AP-AO' if fast is None else METHODS[j+5]
            fixes = events.setdefault(name, [])
            paths = history.setdefault(name, [])

            def trial(p):
                if fast is None:
                    return guarded(ch, base, p*rotate, fixes, len(paths), paths)
                return matched(ch, fast, base, p*rotate, fixes, len(paths), paths)

            best, theta, meta = multistart(trial, origin, SEEDS)
            need(len(paths) == SEEDS == 3, 'complete phase starts')
            if fast is None:
                ap = ch.moments(theta)
            methods[name] = endpoint(name, best, theta, meta)
    row = dict(profile=tag, key=key, id=index, settings=cfg.fields(), attempts=SEEDS,
               methods=methods, direct_initialization=seeds, history=history,
               corrections={k: v for k, v in events.items() if v}, pricing=log.stats())
    check(row, cfg, tag, [ch, direct])
    check_witnesses(row, [ch, direct])
    return row


def dense(row, entry):
    """Independent matrix-form replay from the saved angles and powers."""
    key, index, cfg = entry
    tag = row['profile']
    need(row['id'] == index and row['key'] == key, 'case key')
    if tag == 'tilted':
        from pointing import mount
        fields, _ = mount(cfg, tag)
    else:
        fields, _ = links(cfg, tag)
    channels = [Channel(cfg, flag, fields) for flag in (False, True)]
    return max(check(row, cfg, tag, channels), check_witnesses(row, channels))


def bundle(path, record):
    encoded = (json.dumps(record, separators=(',', ':'), allow_nan=False)+'\n').encode('utf-8')
    need(len(encoded) < 850000, 'partition size '+path.name)
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open('xb') as stream:
        stream.write(encoded)


def generate(folder):
    """Create grouped states for 240 new and 120 control configurations."""
    folder.mkdir(parents=True)
    bundle(folder/'geometry.json', geometry())
    entries = cases()
    count = 0
    for tag in (*HEIGHTS, 'tilted'):
        for first in range(0, len(entries), 20):
            part = []
            for entry in entries[first:first+20]:
                row = control(tag, *entry) if tag == 'tilted' else solve(tag, *entry)
                count += len(row['methods'])
                part.append(row)
            file = folder/'states'/tag/f'cases-{first:03d}-{first+20:03d}.json'
            bundle(file, part)
            print(tag, file.name, count, 'endpoints', flush=True)
    need(len(entries) == 120 and count == 1152, 'full panel coverage')


def main(args=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination', type=Path, help='new, unused directory')
    generate(parser.parse_args(args).destination)


if __name__ == '__main__':
    main()
