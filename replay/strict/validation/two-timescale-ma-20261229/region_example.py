"""Figure 10, N=4, M=3, kappa=6, A=0.5 and geometry index 0."""
from pathlib import Path
import json
import numpy as np
from physics import scenario, fixed_suite, channel, mobile
from power import METHODS
import coordinates

ROOT = Path(__file__).resolve().parent


def verify(states):
    sc = scenario(4, 3, 0, 6)
    common, stats = fixed_suite(sc, 1.0)
    report = {'fixed': stats}
    for lang, raw in states.items():
        report[lang] = {}
        rates = common.copy()
        for mode in ['MRT', 'ZF']:
            key = 'MA-'+mode
            pos = np.asarray(raw[key]['positions'])
            assert raw[key]['converged']
            t = coordinates.audit(pos, sc, 1., mode, 0.5)
            assert t['first_stop'] and t['max_gap_ratio'] <= 1 and t['max_primal_ratio'] <= 1
            assert len(pos) == len(raw[key]['obj'])
            assert np.max(abs(coordinates.objective(pos, sc, 1., mode)-raw[key]['obj'])) <= 1e-8
            report[lang][mode] = t
            rates[key] = mobile(channel(pos[-1], sc), 1., mode)[0]
        for name in METHODS:
            vector = np.asarray(raw[name]['samples'])
            assert vector.shape == (1000,) and np.max(abs(rates[name]-vector)) <= 1e-7
            assert abs(vector.mean()-rates[name].mean()) <= 1e-9
            report[lang][name] = dict(mean=float(vector.mean()), error=float(max(abs(vector-rates[name]))))
    return report


def check():
    states = {lang: json.loads((ROOT/'fig10'/f'first-{lang}.json').read_text('utf8'))
              for lang in ('python', 'matlab')}
    report = verify(states)
    return report


if __name__ == '__main__':
    print(json.dumps(check(), indent=2))

