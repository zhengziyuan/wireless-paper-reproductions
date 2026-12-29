"""Recompare stored 200-geometry trajectories. Index assumptions remain separate."""
from pathlib import Path
import csv
import json
import numpy as np

ROOT = Path(__file__).resolve().parent
KEYS = ('actual_ergodic_kappa100', 'actual_ergodic_kappa6', 'surrogate_kappa100', 'surrogate_kappa6')
LANGS = ('python', 'matlab')


def unpack(data):
    groups = {}
    for row in data:
        name = row.get('quantity', row.get('label', ''))
        k = row.get('kappa') or int(row['label'].split('kappa=')[-1])
        rate = 'MC' in name
        key = ('actual_ergodic' if rate else 'surrogate') + '_kappa' + str(k)
        assert key in KEYS and key not in groups and ('objective' in name or 'bound' in name or rate)
        assert row['x'] == list(range(len(row['y'])))
        groups[key] = np.asarray(row['y'], dtype=float)
        assert len(groups[key]) > 600 and np.isfinite(groups[key]).all()
    assert set(groups) == set(KEYS)
    return groups


def compare(fig, curves, reference, legacy):
    """Re-evaluate the available vector or endpoints. Never optimize an index offset."""
    assert fig in (3, 4)
    whole = fig == 4
    result = []
    for key in KEYS:
        a, b = [np.asarray(curves[l][key]) for l in LANGS]
        assert len(a) == len(b) and np.isfinite([a, b]).all()
        x, y = [np.asarray(t) for t in reference[key]]
        assert len(x) == len(y) == (600 if whole else 2)
        assert np.all(np.diff(x) > 0) and x[0] >= 1 - 0.002 and x[-1] <= 600.002
        for shift in (0, 1):
            native = legacy[str(shift)][key]
            assert np.max(np.abs(y[[0, -1]] - native['endpoints'])) < 1e-10
            for lane, trajectory in zip(LANGS, (a, b)):
                fit = np.interp(x, np.arange(len(trajectory)) + shift, trajectory)
                gap = fit - y
                row = dict(figure=fig, key=key, lane=lane, shift=shift, points=len(x),
                           first=float(fit[0]), last=float(fit[-1]), delta_first=float(gap[0]),
                           delta_last=float(gap[-1]), max_abs=float(abs(gap).max()),
                           rmse=float(np.sqrt(np.mean(gap**2))),
                           trajectory_max_cross=float(np.max(np.abs(a - b))),
                           last_sweep=len(trajectory)-1, held_mean=float(trajectory[-1]))
                if lane == 'matlab' and whole:
                    assert abs(row['max_abs'] - native['maximum']) < 1e-9
                    assert abs(row['rmse'] - native['rms']) < 1e-9
                result.append(row)
    return result


def check():
    record = json.loads((ROOT/'trajectories.json').read_text('utf8'))
    calculated = []
    for fig in (3, 4):
        source = json.loads((ROOT/f'fig{fig:02d}'/'reference.json').read_text('utf8'))
        curves = {lang: {} for lang in LANGS}
        for k in (6, 100):
            q = json.loads((ROOT/f'fig{fig:02d}'/f'kappa-{k}.json').read_text('utf8'))
            for lang in LANGS:
                for key, v in q[lang].items():
                    assert key in KEYS and key.endswith('kappa'+str(k)) and key not in curves[lang]
                    curves[lang][key] = v
        calculated += compare(fig, curves, source['reference'], source['legacy'])
    assert len(calculated) == len(record['comparison']) == 32
    for a, b in zip(calculated, record['comparison']):
        assert a.keys() == b.keys()
        for k in a:
            assert (a[k] == b[k] if isinstance(b[k], str) else abs(a[k] - b[k]) < 1e-10), k
    assert record['meta']['zf_native_samples'] == 59813000
    return calculated


if __name__ == '__main__':
    results = check()
    for fig in (3, 4):
        sub = [r for r in results if r['figure'] == fig]
        print(f"Figure {fig}, {sub[0]['points']} reference values per series, "
              f"max cross-language difference {max(r['trajectory_max_cross'] for r in sub):.7g} bps/Hz")

