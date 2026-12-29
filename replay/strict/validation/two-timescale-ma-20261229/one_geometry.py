"""Generate one 1000-draw input or run both designs and all five methods.

Use from a full repository checkout. Only an explicitly named file is created.
"""
from pathlib import Path
import argparse
import json
import sys
from physics import generated, channel, mobile, fixed_suite, scenario
from power import METHODS

HERE = Path(__file__).resolve().parent
IMPLEMENTATION = HERE.parents[3]/'strict'/'two-timescale-ma'
CONFIG = IMPLEMENTATION/'configs'/'full-ao10000-fig03-18-v2.json'


def make(fig, slot, g):
    sys.path.insert(0, str(IMPLEMENTATION))
    from figures import cases
    config = json.loads(CONFIG.read_text('utf8'))
    sweep = cases(config, fig)
    assert 0 <= slot < len(sweep) and 0 <= g < 100
    job = sweep[slot]
    d, th, ph, z, _ = generated(job['N'], job['M'], g)
    job.update(realization=g, geometry=dict(distances_m=d.tolist(), elevation=th.tolist(),
               azimuth=ph.tolist()), nlos_re=z.real.tolist(), nlos_im=z.imag.tolist())
    return job, config


def solve(job, cfg, observer=None):
    from core import optimize
    from run import scenario as original_design
    from coordinates import audit
    n, m, p, k = job['N'], job['M'], job['power'], job['kappa']
    c, initial = original_design(cfg, n, m, k, p, job['A'], job['geometry'])
    sc = scenario(n, m, job['realization'], k)
    rates, fixed = fixed_suite(sc, p)
    diagnostics = {}
    for mode in ('MRT', 'ZF'):
        t, h = optimize(initial, c, mode)
        diagnostics[mode] = audit(h['positions'], sc, p, mode, job['A'], h)
        rates['MA-'+mode] = mobile(channel(t, sc), p, mode)[0]
        if observer is not None:
            observer('MA-'+mode, h, rates['MA-'+mode])
    if observer is not None:
        for name in METHODS[2:]:
            observer(name, None, rates[name])
    return dict(points={m: float(rates[m].mean()) for m in METHODS}, design=diagnostics, fixed=fixed)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('figure', type=int, choices=range(3, 13))
    p.add_argument('slot', type=int, help='zero-based index of a sweep setting in figures.cases')
    p.add_argument('geometry', type=int, help='0 through 99')
    action = p.add_mutually_exclusive_group(required=True)
    action.add_argument('--write-input', type=Path, help='new shared JSON input for MATLAB')
    action.add_argument('--compute', action='store_true', help='run the Python design and terminal evaluator')
    a = p.parse_args()
    job, cfg = make(a.figure, a.slot, a.geometry)
    if a.write_input:
        with a.write_input.open('x', encoding='utf8', newline='\n') as stream:
            json.dump(job, stream, allow_nan=False)
            stream.write('\n')
    else:
        print(json.dumps(solve(job, cfg), indent=2, allow_nan=False))

