"""Solve the six-user grids in independent physical controls without any input tables."""
import argparse
import json
from pathlib import Path

import numpy as np

from propagate import channels, fields, need
from clean_model import ARCH, METHODS, SEEDS, banks, codes, write_group
from angles import adaptive, two_stage
from experiment import multistart, pack
from moments import Channel
from power import Problem, TOL, solve
from wave_prices import certify
from replay import decode, independent
from sweep import POWER

RUNS = ('sphere', 'scalar', 'center')


def check(row, cfg, profile, pair=None):
    need(row['settings'] == cfg.fields() and row['profile'] == profile, 'configuration')
    need(row['attempts'] == SEEDS, 'trials')
    need(set(row['methods']) == set(ARCH if cfg.single else METHODS), 'methods')
    if pair is None:
        pair, _ = channels(cfg, profile)
    errors = []
    for method, point in row['methods'].items():
        state, lam, rho, coeff = decode(row, pair, method)
        a, upper, powers, gt, _ = independent(state, lam, rho, coeff, method)
        e = float(max(np.max(abs(a-point['sinr'])), abs(a.min()-point['value']),
                      abs(upper-point['upper']), max(abs(powers-point['power'])), abs(gt-point['gt'])))
        gap = (upper-a.min())/max(1., upper)
        need(len(point['sinr']) == 6 and e < 1.e-6 and abs(gap-point['gap']) < 1.e-7, 'dense replay')
        need(point['certified'] == (-1.e-9 <= point['gap'] <= TOL) and a.min() > 0
             and upper >= a.min()-1.e-8, 'price interval')
        if not point['certified'] and profile != 'signed':
            need('price_correction' in point, 'unreported numerical gap')
        need(max(powers) <= cfg.power+1.e-7 and gt <= cfg.limit+1.e-8, 'resources')
        if method in ('AP-AO', 'MR-S-TS', 'MR-TTS-TS'):
            ctrl = point['control']
            trials = ctrl['trials']
            need([x['seed'] for x in trials] == list(range(SEEDS)), 'initial phases')
            win = max(trials, key=lambda x: (x['ok'], x['value']))
            before = point.get('price_correction', {}).get('initial_value', point['value'])
            need(win['seed'] == ctrl['winner'] and abs(win['value']-before) < 1.e-8, 'winner')
        errors.append(e)
    return max(errors)


def solve_one(cfg, index, profile):
    need(profile in RUNS, 'control')
    raw, rotation = fields(cfg, profile)
    ch, direct = [Channel(cfg, flag, raw) for flag in (False, True)]
    # Draw the initial commands in plane coordinates. Correct every command for
    # the same terminal-leg path before applying it to either incident field.
    start = Channel(cfg, False, dict(raw, r=raw['r']*rotation))
    base = direct.moments(direct.default)
    out, direct_sol = {}, {}
    for k, tts in enumerate((None, False, True)):
        if cfg.single and tts is False:
            continue
        problem = Problem(base, None if tts is None else base.mr(tts))
        sol = certify(problem, solve(problem))
        direct_sol[k] = sol
        if not cfg.single:
            out[POWER[k]] = pack(POWER[k], sol, None, None)
    ap = multistart(lambda p: adaptive(ch, direct_sol[0], p*rotation), start, SEEDS)
    state = ch.moments(ap[1])
    out['AP-AO'] = pack('AP-AO', certify(Problem(state), ap[0]), *ap[1:])
    for k, tts in enumerate((False, True), 1):
        if cfg.single and not tts:
            continue
        pa, ts = METHODS[k+3], METHODS[k+5]
        if not cfg.single:
            problem = Problem(state, state.mr(tts))
            out[pa] = pack(pa, certify(problem, solve(problem)), None, None)
        result = multistart(lambda p: two_stage(ch, tts, direct_sol[k], p*rotation), start, SEEDS)
        target = ch.moments(result[1])
        out[ts] = pack(ts, certify(Problem(target, target.mr(tts)), result[0]), *result[1:])
    row = dict(id=index, profile=profile, settings=cfg.fields(), attempts=SEEDS, methods=out)
    check(row, cfg, profile, [ch, direct])
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--profile', choices=RUNS, default='sphere')
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--case', type=int, choices=range(216), metavar='INDEX')
    mode.add_argument('--all', type=Path, metavar='NEW_DIRECTORY')
    mode.add_argument('--list', action='store_true')
    opt = p.parse_args()
    if opt.list:
        for i, triplet in enumerate(codes()):
            print(i, *triplet)
    elif opt.case is not None:
        _, i, cfg = codes()[opt.case]
        print(json.dumps(solve_one(cfg, i, opt.profile), allow_nan=False, indent=2))
    else:
        folder = opt.all/opt.profile
        folder.mkdir(exist_ok=False, parents=True)
        for group, book in banks().items():
            records = []
            for cfg, i in book.items():
                records.append(solve_one(cfg, i, opt.profile))
                print(opt.profile, group, i, flush=True)
            write_group(folder, group, records)


if __name__ == '__main__':
    main()
