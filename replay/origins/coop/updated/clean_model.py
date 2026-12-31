"""Fresh signed-direction solutions from geometry, budgets and three initial phases.

This entry takes no input data files. Run inside the updated directory.
"""
import argparse
from dataclasses import dataclass, replace
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from geometry import Setup, need
from experiment import run_case
from replay import replay
from sweep import METHODS

ARCH = ('AP-AO', 'MR-TTS-TS')
SEEDS = 3


@dataclass(frozen=True)
class Wide(Setup):
    """Alternative 48-element single-spacecraft aperture."""
    antenna_rows: int = 4

    @property
    def antenna_shape(self):
        need(self.single and self.antenna_rows == 4, 'single 4 by 12')
        return (4, 12)


def designs():
    """Numerical grids defined without an external figure table."""
    base = Setup(signed=True)
    for figure, leo, high in ((2, 20, 15), (3, 0, 18)):
        for dbw in range(high+1):
            yield figure, dbw, replace(base, leo_db=leo, ground_db=leo, power=10**(dbw/10))
    for leo, figure in ((20, 4), (0, 5)):
        for j in range(1, 13):
            yield figure, j/100, replace(base, leo_db=leo, limit=j/100)
        for cells in range(5, 46, 5):
            yield figure+2, cells, replace(base, leo_db=leo, cells=cells)
    for leo, figure in ((0, 8), (10, 9), (20, 10)):
        for ground in range(-12, 31, 3):
            yield figure, ground, replace(base, leo_db=leo, ground_db=ground)
    for leo in (0, 20):
        for j in range(1, 13):
            lead = replace(base, leo_db=leo, limit=j/100)
            yield 11, j/100, lead
            yield 12, j/100, lead
            for lat in (1.25, 2.5):
                narrow = replace(lead, power=150., single=lat)
                for item in (narrow, Wide(**narrow.fields())):
                    yield 11, j/100, item
                    if lat == 1.25:
                        yield 12, j/100, item


def banks():
    out = dict(multi={}, single={})
    for _, _, cfg in designs():
        group = out['single' if cfg.single else 'multi']
        group.setdefault(cfg, len(group))
    need([len(v) for v in out.values()] == [120, 96], 'unique physical cases')
    return out


def settings(row):
    return (Wide if 'antenna_rows' in row else Setup)(**row)


def solve_one(cfg, index):
    """One start aligned by direct paths and two seeded uniform random starts."""
    z = run_case(cfg, attempts=SEEDS, joint=False, compact=bool(cfg.single))
    keep = ARCH if cfg.single else METHODS
    methods = {k: z['methods'][k] for k in keep}
    row = dict(id=index, settings=cfg.fields(), attempts=SEEDS, methods=methods)
    check_one(row, cfg)
    return row


def check_one(row, cfg):
    need(set(row['settings']) == set(cfg.fields()) and cfg.signed, 'settings or direction convention')
    need(all(math.isclose(row['settings'][k], v, rel_tol=1.e-13) for k, v in cfg.fields().items()),
         'grid parameters')
    need(row['attempts'] == SEEDS, 'three starts')
    keys = ARCH if cfg.single else METHODS
    need(set(row['methods']) == set(keys), 'required schemes')
    for m in keys:
        r = row['methods'][m]
        need(r['certified'] and len(r['sinr']) == 6, 'six users and fixed-phase bounds')
        if m in ('AP-AO', 'MR-S-TS', 'MR-TTS-TS'):
            c = r['control']
            need(len(c['trials']) == SEEDS and c['winner'] in range(SEEDS), 'all trials')
    return replay(row, type(cfg))


def codes():
    return [(group, i, cfg) for group, book in banks().items() for cfg, i in book.items()]


def write_group(folder, group, entries):
    """Keep the individual text files small without discarding any method."""
    path = folder/'states'
    path.mkdir(parents=True, exist_ok=True)
    rows, size = [], 0
    start = entries[0]['id']
    for row in entries:
        text = json.dumps(row, allow_nan=False, separators=(',', ':'))
        if size + len(text) > 740_000 and rows:
            _write(path, group, start, rows)
            start, rows, size = row['id'], [], 0
        rows.append(text)
        size += len(text)+2
    if rows:
        _write(path, group, start, rows)


def _write(folder, group, start, text):
    stop = start+len(text)-1
    raw = ('['+','.join(text)+']\n').encode('utf-8')
    need(len(raw) < 800_000, 'bounded state file')
    with (folder/f'{group}-{start:03d}-{stop:03d}.json').open('xb') as f:
        f.write(raw)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--all', type=Path, metavar='NEW_DIRECTORY')
    mode.add_argument('--case', type=int, choices=range(216), metavar='INDEX')
    mode.add_argument('--list', action='store_true')
    args = parser.parse_args()
    if args.list:
        for k, (group, i, cfg) in enumerate(codes()):
            print(k, group, i, cfg)
    elif args.case is not None:
        group, i, cfg = codes()[args.case]
        print(json.dumps(solve_one(cfg, i), allow_nan=False, indent=2))
    else:
        need(not args.all.exists(), 'choose an unused output directory')
        args.all.mkdir(parents=True)
        for group, book in banks().items():
            series = []
            for cfg, i in book.items():
                series.append(solve_one(cfg, i))
                print(group, i, cfg, flush=True)
            write_group(args.all, group, series)


if __name__ == '__main__':
    main()
