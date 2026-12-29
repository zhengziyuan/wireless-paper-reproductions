"""Reaggregate power experiments. Geometry is the independent sampling unit."""
from pathlib import Path
import json
import math
import statistics

ROOT = Path(__file__).resolve().parent
METHODS = ('MA-MRT', 'MA-ZF', 'FPA-MRT', 'FPA-ZF', 'FPA-OPT')
DBM = tuple(range(9, 34, 3))


def rows_at(fig, power, records, reference):
    assert fig in (5, 6) and power in DBM
    assert [r['g'] for r in records] == list(range(100))
    for q in records:
        assert q['point'] == power and len(q['python']) == len(q['matlab']) == 5
        assert all(math.isfinite(y) and y > 0 for y in q['python'] + q['matlab'])
        if q['previous_audit']:
            assert q['previous_audit']['all_four'] and q['previous_audit']['metric_evaluator_pass']
        if fig == 5:
            assert len(q['stops']) == 4
            for count, prior_min, final in q['stops']:
                assert 1 <= count <= 10000 and (prior_min is None if count == 1 else prior_min >= 5e-5)
                assert final < 5e-5
    out = []
    for i, method in enumerate(METHODS):
        ref = reference[method]
        values = {lane: [r[lane][i] for r in records] for lane in ('python', 'matlab')}
        for lane, sample in values.items():
            z = math.fsum(sample)/100
            out.append(dict(figure=fig, dbm=power, method=method, lane=lane, mean=z,
                            se=statistics.stdev(sample)/10, reference=ref, signed=z-ref,
                            max_geometry_cross=max(abs(a-b) for a, b in zip(*values.values()))))
    return out
