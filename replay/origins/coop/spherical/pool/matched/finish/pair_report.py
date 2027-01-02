"""Draw Figures 11 and 12 from the post-selection angle experiment."""
import argparse
import csv
import json
import math
from io import StringIO

from pair_audit import (HERE, MATCHED, METHODS, Path, check_roles, compare_pairs,
                        comparisons, describe, name, need, ratio_steps)
from score import chart
from wave_report import designs, quantities, table


def rendering(cfgs, display, summaries):
    plotted = []
    by_config = {cfg: key for key, cfg in cfgs.items()}
    for fig, x, cfg in sorted(designs(), key=lambda entry: entry[:2]):
        if fig not in (11, 12):
            continue
        for method in METHODS:
            row = quantities(cfg, display[cfg], fig, x, method)
            target = summaries[by_config[cfg], method]
            y = target['final'] if fig == 11 else target['sum_rate']
            need(row['case'] == by_config[cfg] and row['x'] == cfg.limit and
                 row['value'] == y and row['minimum'] == target['final']
                 and (fig == 11 or cfg.single in (0., 1.25)), 'plotted metric')
            plotted.append(row)
    need(len(plotted) == 384 and sum(x['figure'] == 11 for x in plotted) == 240,
         '120 settings and two metrics with the paper subsets')
    files = {}
    for fig in (11, 12):
        body = chart(fig, plotted)
        need(body.count('JOINT PHASE SEARCH') == 1, 'caption')
        files[f'figure-{fig}.svg'] = body.replace('JOINT PHASE SEARCH', 'MATCHED + FINAL STEP')
    files['curves.csv'] = table([dict(x, scheme=name(x['scheme'])) for x in plotted])
    return files


def products(families=MATCHED, folder=HERE, lineage=True, export=None):
    cfgs, sets, work, display, result = check_roles(families, folder, lineage, export)
    pairs = compare_pairs(cfgs, work)
    thresholds = comparisons(cfgs, sets, work)
    ratio = ratio_steps(pairs)
    result = describe(result, work, pairs, thresholds, ratio)
    files = rendering(cfgs, display, work)
    files.update({'effort.csv': table(list(work.values())), 'comparisons.csv': table(pairs),
                  'thresholds.csv': table(thresholds), 'ratio_steps.csv': table(ratio),
                  'assessment.json': json.dumps(result, indent=2, allow_nan=False)+'\n'})
    need(all(len(value.encode()) < 700000 for value in files.values()), 'portable tables')
    return files


def equivalent(a, b):
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(
            equivalent(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return isinstance(b, list) and len(a) == len(b) and all(
            equivalent(x, y) for x, y in zip(a, b))
    if isinstance(a, float):
        return math.isclose(a, b, rel_tol=1.e-8, abs_tol=2.e-10)
    return a == b


def check(files):
    for key, text in files.items():
        stored = (HERE/key).read_text(encoding='utf8')
        if key.endswith('.json'):
            need(equivalent(json.loads(text), json.loads(stored)), key)
        elif key in ('effort.csv', 'comparisons.csv', 'thresholds.csv'):
            # Physical recomputation can change the last digits of a bound.
            for a, b in zip(csv.reader(StringIO(text)), csv.reader(StringIO(stored)), strict=True):
                for x, y in zip(a, b, strict=True):
                    need(x == y or math.isclose(float(x), float(y),
                         rel_tol=2.e-10, abs_tol=2.e-11), (key, x, y))
        else:
            need(text == stored, key)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--families', type=Path, default=MATCHED)
    parser.add_argument('--new', type=Path, help='Add figures and tables to a fresh update folder')
    parser.add_argument('--lineage', action='store_true', help='Also check the original 60/84 sources')
    parser.add_argument('--export', type=Path, help='New directory of MATLAB validation packets')
    args = parser.parse_args()
    files = products(args.families, args.new or HERE, args.lineage, args.export)
    if args.new:
        for key, text in files.items():
            with (args.new/key).open('xb') as f:
                f.write(text.encode())
    else:
        check(files)
    print('Verified 240 final controls, 192 paired comparisons and 384 chart coordinates.')


if __name__ == '__main__':
    main()
