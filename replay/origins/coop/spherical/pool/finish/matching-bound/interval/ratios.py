"""Rigorous two-sided MR-TTS bounds, including all 96 three-to-one ratios."""
from pathlib import Path
import argparse
import csv
import io
import json

from exact_mr import S, HERE, pairs, require, feasible
from relax_mr import certified_modes, scene, ceiling
from verify_mr import decimal, read


def ceil_div(a, b):
    require(a > 0 and b > 0, 'ratio inputs')
    return (a+b-1)//b


def csv_text(rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def solve(primary, extra):
    """Derive ordering from the two-sided inequalities, without assuming winners."""
    grid = {t.name(): t for pair in pairs() for t in pair}
    def joined(name):
        a, b = read(primary, name), read(extra, name)
        require(not (a.keys() & b.keys()) and a.keys() | b.keys() == grid.keys(),
                'disjoint role coverage')
        return a | b
    commands, prices = joined('commands'), joined('prices')
    models, results, roles = {}, {}, []
    for tag, cfg in sorted(grid.items()):
        family = scene(cfg)
        if family not in models:
            roots = [p for p in (primary, extra) if (p/(family+'.json')).is_file()]
            require(len(roots) == 1, 'unique matrix witness')
            models[family] = certified_modes(cfg, read(roots[0], family))
        modes, _ = models[family]
        low, w, gt, width = feasible(cfg, commands[tag])
        high, count, _ = ceiling(modes, cfg.cents, prices[tag])
        require(0 < low <= high, (tag, 'inverted role interval'))
        results[tag] = (low, high, w, gt, width)
        roles.append(dict(case=tag, leo_db=cfg.db, limit_cents=cfg.cents,
                          latitude_mdeg=cfg.latitude, rows=cfg.rows or 4,
                          lower=decimal(low), upper=decimal(high, True),
                          gap_ceiling_pct=decimal(ceil_div((high-low)*100*S, low), True),
                          min_margin_W=decimal(w, False, 12), margin_GT=decimal(gt, False, 12),
                          checks=count))
    ratio, ranking = [], []
    for multi, single in pairs():
        a, b = multi.name(), single.name()
        lo_a, hi_a, *_ = results[a]
        lo_b, hi_b, *_ = results[b]
        lo, hi = lo_a*S//hi_b, ceil_div(hi_a*S, lo_b)
        require(0 < lo <= hi and (lo > S or hi < S), ('ambiguous ratio', a, b))
        win, lose = (a, b) if lo > S else (b, a)
        l, _, w, gt, _ = results[win]
        _, u, *_ = results[lose]
        row = dict(multi=a, single=b, leo_db=single.db, limit_cents=single.cents,
                   latitude_mdeg=single.latitude, rows=single.rows, winner=win, loser=lose)
        ratio.append(dict(**row, multi_lower=decimal(lo_a), multi_upper=decimal(hi_a, True),
                          single_lower=decimal(lo_b), single_upper=decimal(hi_b, True),
                          ratio_lower=decimal(lo), ratio_upper=decimal(hi, True)))
        ranking.append(dict(**row, achieved_floor=decimal(l), opponent_ceiling=decimal(u, True),
                            gap_floor=decimal(l-u), ratio_floor=decimal(l*S//u),
                            min_margin_W=decimal(w, False, 12), margin_GT=decimal(gt, False, 12),
                            checks=1152 if lose[0]=='M' else 24))

    def numeric(d):
        return int(d.replace('.', ''))
    total = sum(x['checks'] for x in roles)
    require((len(roles), len(models), len(ratio), total) == (120, 10, 96, 29952), 'complete scope')
    report = dict(roles=len(roles), models=len(models), pairs=len(ratio), inequalities=total,
                  multi_wins=sum(r['winner'] == r['multi'] for r in ratio),
                  vertex_tuples=sum(len(v[0])**6 for v in prices.values()),
                  matrix_tests=sum(x[1].verified for x in models.values()),
                  skipped=sum(x[1].skipped for x in models.values()),
                  minimum_residual_units_squared=min(x[1].min_slack for x in models.values()),
                  maximum_sinr_width_units=max(x[4] for x in results.values()),
                  worst_power_margin=decimal(min(x[2] for x in results.values()), False, 12),
                  worst_gt_margin=decimal(min(x[3] for x in results.values()), False, 12),
                  least_ratio=min(ratio, key=lambda r: numeric(r['ratio_lower'])),
                  largest_ratio=max(ratio, key=lambda r: numeric(r['ratio_upper'])),
                  highest_floor=max(ratio, key=lambda r: numeric(r['ratio_lower'])),
                  largest_gap=max(roles, key=lambda r: numeric(r['gap_ceiling_pct'])))
    return {'roles.csv': csv_text(roles), 'ratios.csv': csv_text(ratio)}, report, csv_text(ranking)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--witnesses', type=Path, default=HERE/'witnesses')
    cli.add_argument('--extra', type=Path, default=HERE/'extra')
    cli.add_argument('--write', type=Path, help='new directory, no CSV input')
    args = cli.parse_args()
    tables, info, orderings = solve(args.witnesses, args.extra)
    if args.write:
        args.write.mkdir(parents=True, exist_ok=False)
        for name, data in tables.items():
            with (args.write/name).open('x', encoding='ascii', newline='') as stream:
                stream.write(data)
    else:
        for name, data in {**tables, 'separation.csv': orderings}.items():
            require(data == (HERE/name).read_text('ascii'), 'regression '+name)
    print(json.dumps(info, indent=2))
