"""Single-satellite aperture sensitivity. Same 48 elements and same 150 W."""
from dataclasses import dataclass, replace
import json
from pathlib import Path

from geometry import Setup, need
from experiment import run_case
from replay import HERE, replay
from sweep import cases


@dataclass(frozen=True)
class Wide(Setup):
    """Keep the row count used in the 8, 16, 24 and 32 element precursors."""
    antenna_rows: int = 4

    @property
    def antenna_shape(self):
        need(self.single and self.antenna_rows == 4, 'alternate single-satellite shape')
        return 4, 12


def geometry(i):
    lane, j = divmod(i, 48)
    need(lane in (0, 1), 'one of 96 layouts')
    k = j+109
    base = replace(cases()[k], signed=bool(lane))
    return k, Wide(**base.fields())


def probe(i):
    k, cfg = geometry(i)
    z = run_case(cfg, compact=True, joint=False)
    r = dict(id=k, settings=cfg.fields(), attempts=z['attempts'], probe=i,
             methods={key: z['methods'][key] for key in ('AP-AO', 'MR-TTS-TS')})
    r['dense_delta'] = max(v[1] for v in replay(r, Wide))
    return r


def load(root=HERE):
    rows = []
    for p in sorted((root/'aperture').glob('batch-*.json')):
        rows.extend(json.loads(p.read_bytes()))
    need([p['probe'] for p in rows] == list(range(96)), 'all aspect controls')
    for i, r in enumerate(rows):
        k, cfg = geometry(i)
        need(r['id'] == k and r['settings'] == cfg.fields(), 'stored aperture')
    return rows


def verify(root=HERE):
    bank = load(root)
    checks = [v for row in bank for v in replay(row, Wide)]
    need(len(checks) == 192, 'single-satellite observations')
    return dict(checked=len(checks), dense_delta=max(r[1] for r in checks),
                max_relative_bound=max(r[2] for r in checks))


if __name__ == '__main__':
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case', type=int, choices=range(96), metavar='ID')
    i = p.parse_args().case
    if i is None:
        print(verify())
    else:
        print(json.dumps(probe(i), allow_nan=False))
