"""Create fresh primary inputs for the target and joint ISAC studies.

Run from isac-kkt with python -B -m regeneration.primary NEW_FOLDER.
The published channel draws, model constants and solver code suffice.
No saved solutions, article coordinates or existing plots are consumed.
"""
import argparse
import json
from pathlib import Path

import numpy as np

if __name__ == '__main__' and not __package__:
    raise SystemExit('From isac-kkt, run python -B -m regeneration.primary --help')

from .rebuild import (CONFIG, KEYS, SEEDS, MEASURES, profile, layout, need, same,
                      core_metrics, check_geometry, write, protocol, read_grid, sources)
from experiments import solve, fields, export
from records import (STEP, inputs_row, render_table, tables, validate, reuse, assert_nested)
from comparison import summary, deltas_csv, weights
from revised import generate, verify


def compact(path, obj):
    write(path, json.dumps(obj, separators=(',', ':'), allow_nan=False) + '\n')


def check(i, point, item):
    """Re-evaluate the physical fields before exporting a full starting state."""
    need(item['id'] == i and np.array_equal(item['config'], point.vector()),
         'primary configuration')
    scores = fields(item['records'])
    need(np.array_equal(scores['seed'], SEEDS), 'primary seed ordering')
    x = point.active(SEEDS)
    w, phase, angle = (item[k] for k in ('w', 'phase', 'angle'))
    need(w.shape == (100, point.m, point.m + point.k) and phase.shape == (100, 36)
         and angle.shape == (100, 6), 'primary design shapes')
    measured = core_metrics(SEEDS, x.diagnostics(w, phase, angle))
    check_geometry(measured)
    for k in MEASURES:
        same(measured[k], scores[k], 2.e-7)


def build(out):
    points, axes = layout()
    out.mkdir(exist_ok=False, parents=True)
    compact(out/'run.json', dict(columns=KEYS, profile=profile(), configuration_columns=CONFIG,
                                 settings=[p.vector() for p in points],
                                 axes=[[*name, i] for name, i in axes.items()]))
    protocol(out)
    # All 450 settings retain the established row numbering. The 60 rear-side
    # controls form a separate family and cannot supply a primary candidate.
    groups = [range(first, min(first + STEP, len(points)))
              for first in range(0, len(points), STEP)]
    for ids in groups:
        entries, values = [], {}
        for i in ids:
            info, item = solve(i)
            check(i, points[i], item)
            entries.append(item)
            values[i] = inputs_row(points[i], item)
            print(i, info['means']['utility'], flush=True)
        write(out/'scores'/f'batch-{ids.start:03d}.csv', render_table(ids, values))
        export(out/f'states-{ids.start:03d}.mat', entries)

    # Use the same lossless scores as the subsequent transfer stage.
    data = tables(out/'scores')
    validate(data)
    winners = reuse(data)
    assert_nested(data, winners)
    for ids in groups:
        write(out/'selection'/f'source-{ids.start:03d}.csv',
              sources({i:winners[i] for i in ids}))
    read_grid(out)
    stats, pairs = summary(data, winners)
    compact(out/'statistics.json', stats)
    write(out/'paired.csv', deltas_csv(pairs))
    write(out/'weights.csv', weights(stats))
    need(generate(out, out) == 16 and verify(out) == 16, 'primary numerical gallery')
    print('Completed 450 primary settings and 16 first-stage plots.')


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output', type=Path, help='new directory including the MAT exchanges')
    build(cli.parse_args().output)


if __name__ == '__main__':
    main()
