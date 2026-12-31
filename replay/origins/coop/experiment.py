"""Solve one six-terminal configuration from the physical parameters."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import time

import numpy as np

from geometry import Setup, links, need
from moments import Channel, norm2
from angles import starts, adaptive, two_stage
from power import Problem, TOL, solve
from joint import refine
from sweep import METHODS, POWER, cases

JOINT = ('AP-Joint', 'MR-S-Joint', 'MR-TTS-Joint')


def pack(method, out, phase, meta):
    # Store the coefficients needed to reconstruct each endpoint. The AP
    # directions follow from the two price vectors and the channel data.
    z = {k: v.tolist() if isinstance(v, np.ndarray) else v
         for k, v in out.items() if k != 'v'}
    z['coeff'] = (norm2(out['v']) if method.startswith('AP') else out['v']).tolist()
    if phase is not None:
        z['angles'] = np.angle(phase).tolist()
    if meta is not None:
        z['control'] = meta
    return z


def initial(ch, i):
    if i != 0:
        return starts(ch, i)
    # Coherently align with each user's strongest individual direct path.
    j = np.argmax(norm2(ch.d), axis=0)
    u = np.arange(ch.u)
    t = np.sum(ch.d[j, u].conj()*ch.a[j, u], axis=1)
    return np.exp(-1j*np.angle(t[:, None]*ch.cascade[j, u]))


def multistart(operation, ch, count):
    top = None
    trials = []
    for i in range(count):
        result = operation(initial(ch, i))
        sol, phase, meta = result
        ok = (meta['failed'] == 0 and meta.get('converged', True)
              and meta['max_power_gap'] <= TOL and sol['certified'])
        trials.append(dict(seed=i, value=sol['value'], ok=bool(ok),
                           **{k: meta[k] for k in ('steps', 'calls', 'residual', 'failed',
                                                   'outer', 'relative', 'max_power_gap') if k in meta}))
        if top is None or (ok, sol['value']) > (trials[top[0]]['ok'], trials[top[0]]['value']):
            top = i, result
    index, (sol, phase, meta) = top
    return sol, phase, dict(winner=index, trials=trials, **meta)


def run_case(cfg, attempts=3, joint=True, compact=False):
    need(1 <= attempts <= 32, 'start count')
    start = time.perf_counter()
    raw = links(cfg)
    direct = Channel(cfg, True, raw)
    ch = Channel(cfg, False, raw)
    no = direct.moments(direct.default)
    rows, timings, nr = {}, {}, {}

    def timed(name, operation):
        a, b = time.perf_counter(), time.process_time()
        z = operation()
        timings[name] = [time.perf_counter()-a, time.process_time()-b]
        return z

    for i, kind in enumerate((None, False, True)):
        if compact and i == 1:
            continue
        name = POWER[i]
        nr[name] = timed(name, lambda: solve(Problem(no, None if kind is None else no.mr(kind))))
        rows[name] = pack(name, nr[name], None, None)
    ap, phase, ctrl = timed('AP-AO', lambda: multistart(
        lambda x: adaptive(ch, nr['AP-NoRIS'], x), ch, attempts))
    rows['AP-AO'] = pack('AP-AO', ap, phase, ctrl)
    state = ch.moments(phase)
    if joint:
        z = timed(JOINT[0], lambda: refine(ch, None, [(ap, phase)]))
        rows[JOINT[0]] = pack(JOINT[0], *z)

    for i, tts in enumerate((False, True), 1):
        if compact and not tts:
            continue
        pa_name, ts_name = METHODS[i+3], METHODS[i+5]
        pa = timed(pa_name, lambda: solve(Problem(state, state.mr(tts))))
        rows[pa_name] = pack(pa_name, pa, None, None)
        ts, p, control = timed(ts_name, lambda: multistart(
            lambda x: two_stage(ch, tts, nr[POWER[i]], x), ch, attempts))
        rows[ts_name] = pack(ts_name, ts, p, control)
        if joint:
            z = timed(JOINT[i], lambda: refine(ch, tts, [(pa, phase), (ts, p)]))
            rows[JOINT[i]] = pack(JOINT[i], *z)
    return dict(settings=cfg.fields(), attempts=attempts, methods=rows, elapsed=time.perf_counter()-start,
                timings=timings)


def main():
    bank = cases()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--list', action='store_true')
    p.add_argument('--case', type=int, choices=range(len(bank)), default=29, metavar='ID')
    p.add_argument('--signed', action='store_true')
    p.add_argument('--attempts', type=int, default=3)
    p.add_argument('--no-refinement', action='store_true')
    p.add_argument('--save', type=Path)
    args = p.parse_args()
    if args.list:
        for i, cfg in enumerate(bank):
            print(i, cfg)
        return
    cfg = replace(bank[args.case], signed=args.signed)
    row = run_case(cfg, args.attempts, not args.no_refinement, bool(cfg.single))
    print(cfg)
    for name, x in row['methods'].items():
        print(f"{name:16}  min {x['value']:10.6f}  upper {x['upper']:10.6f}  GT {x['gt']:.8f}")
    if args.save:
        with args.save.open('x', encoding='utf8', newline='\n') as f:
            json.dump(row, f, allow_nan=False, indent=1)
            f.write('\n')


if __name__ == '__main__':
    main()
