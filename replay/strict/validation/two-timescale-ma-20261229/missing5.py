"""New physical checks for the 392 geometries after the last closed audit.

Without --ordinal, validate receipts only. With --ordinal, reconstruct all
five 1000-sample rate vectors for that geometry from disclosed inputs.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from physics import scenario, mobile, channel, fixed_suite
from power import METHODS, ROOT, DBM


def records():
    out = []
    for f in sorted((ROOT/'fig05'/'continuation').glob('part-*.json')):
        out.extend(json.loads(f.read_text('utf8')))
    assert [a['ordinal'] for a in out] == list(range(508, 900))
    return out


def summarize(items):
    assert [r['ordinal'] for r in items] == list(range(508, 900))
    states = [z for r in items for z in r['lanes'].values()]
    traces = [t for v in states for t in v['trace'].values()]
    fixed = [b for r in items for b in r['fixed'].values()]
    assert len(states) == len(fixed) == 784 and len(traces) == 1568
    assert all((r['dbm'], r['g']) == (DBM[r['ordinal']//100], r['ordinal']%100) for r in items)
    assert all(set(r['lanes']) == {'python', 'matlab'} for r in items)
    assert all(set(r['fixed']) == {'FPA-OPT', 'FPA-MRT'} for r in items)
    assert all(set(s['trace']) == set(s['positions']) == {'MRT', 'ZF'} for s in states)
    assert all(t['count'] == t['sweeps']*6 and 1 <= t['sweeps'] <= 10000 for t in traces)
    for s in states:
        assert len(s['sample_error']) == len(s['mean_error']) == 5
        for p in s['positions'].values():
            a = np.asarray(p)
            assert a.shape == (6, 2) and np.isfinite(a).all()
            assert np.all(abs(a) <= [2.000001, 3.000001])
            d = np.linalg.norm(a[:, None, :]-a[None, :, :], axis=-1)+np.eye(6)
            assert d.min() >= 0.5-1e-6
    return dict(cases=len(items), rates_compared=len(states)*5000,
                coordinate_steps=sum(t['count'] for t in traces),
                max_objective_error=max(t['max_objective_error'] for t in traces),
                max_sweep_identity_error=max(t['sweep_identity_error'] for t in traces),
                min_increment=min(t['min_increment'] for t in traces),
                min_lower_slack=min(t['min_lower_slack'] for t in traces),
                first_stop_misses=sum(not t['first_stop'] for t in traces),
                source_certificate_misses=sum(t['saved_certificate_violations'] for t in traces),
                max_gap_ratio=max(t['max_gap_ratio'] for t in traces),
                max_primal_ratio=max(t['max_primal_ratio'] for t in traces),
                tangent_gap_misses=sum(t['gap_exceedances'] for t in traces),
                primal_misses=sum(t['primal_exceedances'] for t in traces),
                mean_misses=sum(d > 1e-9 for x in states for d in x['mean_error']),
                worst_mean=max(max(x['mean_error']) for x in states),
                sample_vector_misses=sum(d > 1e-7 for x in states for d in x['sample_error']),
                worst_sample=max(max(x['sample_error']) for x in states),
                worst_mobile_power=max(max(x['power_error']) for x in states),
                worst_off_diagonal_error=max(max(x['leakage_error']) for x in states),
                qt_steps=sum(b['steps'] for b in fixed),
                qt_longest=max(b['longest'] for b in fixed),
                qt_unconverged=sum(b['unconverged'] for b in fixed),
                qt_worst_power=max(b['max_power_excess'] for b in fixed),
                qt_worst_decrease=max(b['max_decrease'] for b in fixed),
                qt_worst_complementarity=max(b['max_complementarity'] for b in fixed))


def replay(r):
    dbm = r['dbm']
    recorded = json.loads((ROOT/'fig05'/f'power-{dbm:02d}.json').read_text('utf8'))['records'][r['g']]
    power = 10**((dbm-30)/10)
    sc = scenario(6, 5, r['g'], 100)
    fixed, metrics = fixed_suite(sc, power)
    residuals = {}
    for lang in ('python', 'matlab'):
        state = r['lanes'][lang]
        rates = fixed.copy()
        for mode in ['MRT', 'ZF']:
            h = channel(state['positions'][mode], sc)
            value, norm, _ = mobile(h, power, mode)
            assert len(value) == 1000 and np.max(abs(norm-power)) < 1e-9
            rates['MA-'+mode] = value
        differences = [abs(float(np.mean(rates[k]))-v) for k, v in zip(METHODS, recorded[lang])]
        residuals[lang] = differences
        assert all(d <= 1e-9 for d in differences), residuals
    return residuals


def check():
    saved = json.loads((ROOT/'fig05'/'checks.json').read_text('utf8'))
    items = records()
    assert summarize(items) == saved
    return saved


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ordinal', type=int, choices=range(508, 900), metavar='508..899')
    options = p.parse_args()
    print(json.dumps(check(), indent=2))
    if options.ordinal is not None:
        print(replay(records()[options.ordinal-508]))

