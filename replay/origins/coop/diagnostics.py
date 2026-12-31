"""Separate controls. None of these inputs selects a plotted design."""
import math
import statistics
import time
from pathlib import Path
import json

import numpy as np

from geometry import Setup, links, need
from moments import Channel
from power import Problem, solve
from historical_terms import trace_tts
from angles import starts, mr_objective, ap_objective
from joint import envelope
from sweep import timings, TIMED, METHODS
from experiment import run_case


def legacy_direct(cfg):
    ch = Channel(cfg, True)
    no = ch.moments(ch.default)
    candidate = solve(Problem(no, trace_tts(no)))
    s, d, tx, z = no.mr(True).metrics(candidate['v'])
    return dict(legacy=candidate['value'], gap=candidate['gap'],
                rescore=float(np.min(s/d)), gt=float(z), peak=float(tx.max()))


def baseline_probe():
    # The labels 0, 10 and 20 dB occur in the paper's own factor sweeps.
    # An explicit cross-section at 10 dB tests the Fig. 9 direct baseline
    # at exactly the first 11 power levels. Keep all caption settings.
    rows = []
    for k in range(11):
        cfg = Setup(leo_db=10, power=2**(k/2))
        ch = Channel(cfg, True)
        x = ch.moments(ch.default)
        outcomes = {}
        for i, kind in enumerate((None, False, True)):
            mr = None if kind is None else x.mr(kind)
            z = solve(Problem(x, mr))
            outcomes[METHODS[i]] = dict(value=z['value'], gap=z['gap'])
        rows.append(dict(power=cfg.power, direct=outcomes, **legacy_direct(cfg)))
    return rows


def compare_gradients():
    cfg = Setup(leo_db=10, ground_db=9)
    ch = Channel(cfg)
    p = starts(ch, 41)
    g = np.random.default_rng(3460068)
    d = g.normal(size=p.shape)
    d /= np.linalg.norm(d)
    checks = []
    h = .0002
    def centered(f):
        a = [f(p*np.exp(1j*z*h*d)) for z in (-2, -1, 1, 2)]
        return (a[0]-8*a[1]+8*a[2]-a[3])/(12*h)
    for kind in (None, False, True):
        def maximize(ph):
            state = ch.moments(ph)
            mr = None if kind is None else state.mr(kind)
            return state, mr, solve(Problem(state, mr))
        state, mr, z = maximize(p)
        grad = envelope(state, z, mr)
        fd = centered(lambda ph: maximize(ph)[2]['value'])
        envelope_error = abs(float(np.sum(d*grad))-fd)
        x = z['v']
        if kind is None:
            def f(ph):
                a, b, _, _ = ch.moments(ph).active(x)
                return float(np.sum(a/b))
            derivative = np.array([ap_objective(ch, x, i)(p[i])[1] for i in range(6)])
        else:
            derivative = mr_objective(ch, x, kind, .3)(p)[1]
            def f(ph):
                a, b, _, leakage = ch.moments(ph).mr(kind).metrics(x)
                t = a/b
                v = t.min()
                return v - .3*np.log(np.exp((v-t)/.3).sum()) - (leakage-cfg.limit)**2
        fixed_error = abs(float(np.sum(d*derivative))-centered(f))
        checks.append(dict(adaptive=kind is None, instantaneous=kind is True,
                           step=h, fixed=float(fixed_error), envelope=float(envelope_error)))
    return checks


def benchmark(repeats=5):
    """Same process and BLAS limits, interleaved geometries, CPU and wall-clock time."""
    configs = timings()
    inputs = {k: [] for k in range(len(configs))}
    for rep in range(repeats+1):
        for j in range(len(configs)):
            i = (rep+j) % len(configs)
            r = run_case(configs[i], attempts=1, joint=False)
            if rep:
                inputs[i].append(r)
    seq = []
    parents = {'AP-AO': ['AP-NoRIS'], 'MR-S-TS': ['MR-S-NoRIS'],
               'MR-TTS-TS': ['MR-TTS-NoRIS'], 'MR-TTS-PA': ['AP-NoRIS', 'AP-AO'],
               'MR-S-PA': ['AP-NoRIS', 'AP-AO']}
    for i, cfg in enumerate(configs):
        out = {}
        for name in TIMED:
            stages = parents.get(name, [])+[name]
            runs = [q['timings'][name] for q in inputs[i]]
            with_parents = [np.sum([q['timings'][k] for k in stages], axis=0).tolist() for q in inputs[i]]
            vals = [q['methods'][name]['value'] for q in inputs[i]]
            out[name] = dict(median=np.median(runs, axis=0).tolist(), raw=runs,
                             inclusive=np.median(with_parents, axis=0).tolist(), combined=with_parents,
                             min_sinr=min(vals), max_sinr=max(vals))
        seq.append(dict(config=cfg.fields(), methods=out))
    return seq


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=['timing', 'power', 'gradient'])
    cmd = p.parse_args().mode
    call = dict(timing=benchmark, power=baseline_probe, gradient=compare_gradients)[cmd]
    print(json.dumps(call(), indent=2, allow_nan=False))
