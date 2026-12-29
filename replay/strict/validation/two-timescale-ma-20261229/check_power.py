"""Check per-geometry aggregation and earlier independent audit coverage."""
from power import ROOT, DBM, METHODS, rows_at
import json


def check():
    rows = []
    for f in [5, 6]:
        verified = drift = 0
        for p in DBM:
            q = json.loads((ROOT/f'fig{f:02d}'/f'power-{p:02d}.json').read_text('utf8'))
            assert (q['figure'], q['dbm']) == (f, p)
            rows.extend(rows_at(f, p, q['records'], q['reference']))
            for r in q['records']:
                witness = r['previous_audit']
                if witness:
                    verified += 1
                    drift += int(witness['drift'])
                else:
                    assert f == 5 and 100*DBM.index(p)+r['g'] >= 508
        assert (verified, drift) == ((508, 0) if f == 5 else (900, 3))
    stored = json.loads((ROOT/'power-rows.json').read_text('utf8'))
    assert len(stored) == len(rows) == 180
    for a, b in zip(rows, stored):
        assert a.keys() == b.keys()
        for k, val in a.items():
            assert val == b[k] if isinstance(val, str) else abs(val-b[k]) < 1e-10
    return rows


if __name__ == '__main__':
    items = check()
    for f in [5, 6]:
        print('Figure', f)
        for kind in METHODS:
            selected = [x for x in items if x['figure'] == f and x['method'] == kind]
            print(kind, 'largest reference difference', max(abs(s['signed']) for s in selected))
