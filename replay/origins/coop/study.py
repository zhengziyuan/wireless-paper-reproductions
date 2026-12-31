"""Rebuild the six-user experiments in a fresh output directory."""
import argparse
from dataclasses import replace
import json
from pathlib import Path

from aperture import probe
from aperture_samples import generate as wide_draws
from budget import generate as incremental
from charts import figures
from diagnostics import benchmark, compare_gradients, baseline_probe, legacy_direct
from experiment import run_case
from grouped_time import measure, check as check_groups
from findings import summarize
from replay import replay, check_bank
from report import rows, csv_text, REFERENCE
from routes import diversify
from sampling import estimate
from sweep import cases
from test_design import fourth_quadrature


def solve_one(i, lane):
    cfg = replace(cases()[i], signed=lane == 'signed')
    row = dict(id=i, **run_case(cfg, compact=bool(cfg.single)))
    if not cfg.single:
        r = diversify(row)
        row['associations'] = r['starts']
        row['choice'] = r['route']
        row['methods'].update(r['methods'])
    row['dense_delta'] = max(u[1] for u in replay(row))
    return row, dict(id=i, methods=estimate(row))


def write(path, obj):
    if not isinstance(obj, str):
        obj = json.dumps(obj, ensure_ascii=False, allow_nan=False, separators=(',', ':'))+'\n'
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open('xb') as out:
        out.write(obj.encode('utf8'))


def render(root, paper):
    for lane in ('base', 'signed'):
        print(lane, check_bank(lane, root))
    measured = benchmark()
    published = json.loads(paper.read_bytes())['timings']
    write(root/'timings.json', dict(pair=['wall_s', 'cpu_s'], prior=published, current=measured))
    group_data = measure()
    check_groups(group_data, measured)
    write(root/'grouped.json', group_data)
    ctrl = [dict(id=i, **legacy_direct(cfg)) for i, cfg in enumerate(cases()) if i < 24 or i == 86]
    write(root/'diagnostics.json', dict(gradient=compare_gradients(), quadrature=fourth_quadrature(),
          alternative=baseline_probe(), historical=ctrl))
    points = rows(paper, root)
    write(root/'comparison.csv', csv_text(points))
    summary = summarize(points, paper.with_name('comparison.csv'), root)
    write(root/'summary.json', summary)
    write(root/'budget.json', incremental(root))
    for name, svg in figures(points, measured, published, group_data).items():
        write(root/name, svg)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('out', type=Path, help='new output directory')
    entry = cli.add_mutually_exclusive_group()
    entry.add_argument('--all', action='store_true', help='run both 157-case grids and 96 aperture checks, timing and plots')
    entry.add_argument('--case', type=int, choices=range(len(cases())), metavar='ID', default=29)
    cli.add_argument('--signed', action='store_true', help='use signed angles for a single case')
    cli.add_argument('--paper', type=Path, default=REFERENCE)
    a = cli.parse_args()
    if a.all and (a.signed or not a.paper.is_file() or not a.paper.with_name('comparison.csv').is_file()):
        cli.error('the full comparison uses both angle settings and needs journal.json plus its comparison.csv')
    a.out.mkdir(parents=True, exist_ok=False)
    lanes = ('base', 'signed') if a.all else ('signed' if a.signed else 'base',)
    for lane in lanes:
        for i in (range(len(cases())) if a.all else [a.case]):
            design, mc = solve_one(i, lane)
            name = f'batch-{i:03d}-{i:03d}.json'
            write(a.out/'results'/lane/name, [design])
            write(a.out/'samples'/lane/name, [mc])
            print(lane, i, 'AP-AO', design['methods']['AP-AO']['value'], flush=True)
    if a.all:
        for i in range(96):
            z = probe(i)
            write(a.out/'aperture'/f'batch-{i:03d}-{i:03d}.json', [z])
            print('aperture', i, z['methods']['AP-AO']['value'], flush=True)
        write(a.out/'aperture-samples.json', wide_draws(a.out))
        render(a.out, a.paper)
    else:
        for name, z in design['methods'].items():
            print(f"{name:16}  minimum {z['value']:10.6f}  upper {z['upper']:10.6f}  GT {z['gt']:.8f}")


if __name__ == '__main__':
    main()
