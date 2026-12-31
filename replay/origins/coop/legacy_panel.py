"""Targeted attribution controls, all evaluated separately from the physical comparison."""
import numpy as np

from geometry import Setup
from moments import Channel
from power import solve, Problem
from historical_terms import trace_tts
from replay import iter_bank


def fixed_phase(ch, phase):
    # Exact power allocation at a fixed point with the archived TTS coefficients.
    x = ch.moments(phase)
    legacy = trace_tts(x, True)
    if legacy.leak.min() < 0 or legacy.intf.min() < 0:
        return dict(supported=False, minimum_cost=float(legacy.leak.min()),
                    minimum_interference=float(legacy.intf.min()))
    t = solve(Problem(x, legacy))
    p = t['v']
    s, d, w, k = x.mr(True).metrics(p)
    return dict(supported=True, old=t['value'], gap=t['gap'],
                physical=float(min(s/d)), gt=float(k), peak=float(max(w)))


def controls(bank):
    result = []
    for r in bank:
        if r['settings']['single']:
            continue
        cfg = Setup(**r['settings'])
        ch = Channel(cfg)
        no = Channel(cfg, True)
        x = no.moments(no.default)
        nr = solve(Problem(x, trace_tts(x)))
        old = dict(id=r['id'], direct=nr['value'], direct_gap=nr['gap'])
        for name, key in [('AP-AO', 'ao_phase'), ('AP-Route', 'diversity')]:
            phi = np.exp(1j*np.array(r['methods'][name]['angles']))
            old[key] = fixed_phase(ch, phi)
        result.append(old)
    return result


def main():
    import json
    rows = controls(iter_bank())
    print(json.dumps(rows, allow_nan=False, indent=2))


if __name__ == '__main__':
    main()
