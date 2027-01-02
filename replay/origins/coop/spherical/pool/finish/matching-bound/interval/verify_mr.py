"""Check the MR-TTS architecture order with integers, from the decimal model."""
from pathlib import Path
import argparse
import csv
import io
import json

from exact_mr import S, HERE, pairs, require, feasible
from relax_mr import certified_modes, scene, ceiling


def order(multi, single):
    """Hypothesis to test. A failed inequality rejects it."""
    if single.latitude == 1250 or (single.db == 20 and single.rows == 4):
        return multi, single
    return single, multi


def decimal(x, up=False, digits=10):
    """Print an outward decimal bound on a positive integer multiple of 1/S."""
    scale = 10**digits
    k = (x*scale+(S-1 if up else 0))//S
    require(k > 0, 'positive printed endpoint')
    return f'{k//scale}.{k%scale:0{digits}d}'


def fields(items):
    d = {}
    for k, v in items:
        require(k not in d, 'unique witness key')
        d[k] = v
    return d


def read(folder, name):
    return json.loads((folder/(name+'.json')).read_bytes(), object_pairs_hook=fields)


def check(folder, pilot=False):
    controls = read(folder, 'commands')
    prices = read(folder, 'prices')
    lower, upper, models = {}, {}, {}
    rows = []
    for multi, single in pairs():
        if pilot and not (single.cents == 1 and single.db == 20 and single.latitude == 2500):
            continue
        win, lose = order(multi, single)
        w, l = win.name(), lose.name()
        if w not in lower:
            lower[w] = feasible(win, controls[w])
        if l not in upper:
            family = scene(lose)
            if family not in models:
                models[family] = certified_modes(lose, read(folder, family))
            modes, book = models[family]
            upper[l] = ceiling(modes, lose.cents, prices[l])
        achieved, power, guard, _ = lower[w]
        limit, count, _ = upper[l]
        require(achieved > limit, (w, l, 'strict ordering failed', achieved, limit))
        rows.append(dict(multi=multi.name(), single=single.name(), leo_db=single.db,
                         limit_cents=single.cents, latitude_mdeg=single.latitude,
                         rows=single.rows, winner=w, loser=l,
                         achieved_floor=decimal(achieved), opponent_ceiling=decimal(limit, True),
                         gap_floor=decimal(achieved-limit), ratio_floor=decimal(achieved*S//limit),
                         min_margin_W=decimal(power, False, 12), margin_GT=decimal(guard, False, 12),
                         checks=count))
    n = sum(x[1] for x in upper.values())
    vertices = sum(len(prices[k][0])**6 for k in upper)
    actual = len(rows), len(lower), len(upper), len(models), n
    expected = (2, 2, 2, 2, 1176) if pilot else (96, 60, 84, 7, 29088)
    require(actual == expected, 'scope')
    if not pilot:
        require(set(controls) == set(lower) and set(prices) == set(upper), 'witness inventory')
        require(vertices == 24*32**6+60*2**6, 'gain tuples')
    report = dict(pairs=len(rows), physical=len(lower), prices=len(upper), matrices=len(models),
                  multi_wins=sum(r['winner'] == r['multi'] for r in rows),
                  inequalities=n, vertex_combinations=vertices,
                  diagonal_tests=sum(x[1].verified for x in models.values()),
                  zero_bounds=sum(x[1].skipped for x in models.values()),
                  min_residual_units_squared=min(x[1].min_slack for x in models.values()),
                  max_sinr_width_units=max(x[3] for x in lower.values()),
                  worst_power_margin=decimal(min(x[1] for x in lower.values()), False, 12),
                  worst_gt_margin=decimal(min(x[2] for x in lower.values()), False, 12),
                  closest_gap=min(rows, key=lambda r: int(r['gap_floor'].replace('.', ''))),
                  closest_ratio=min(rows, key=lambda r: int(r['ratio_floor'].replace('.', ''))))
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue(), report


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--witnesses', type=Path, default=HERE/'witnesses')
    cli.add_argument('--write', type=Path, help='new CSV, no regression table input')
    cli.add_argument('--pilot', action='store_true')
    args = cli.parse_args()
    table, info = check(args.witnesses, args.pilot)
    if args.write:
        with args.write.open('x', encoding='ascii', newline='') as stream:
            stream.write(table)
    elif args.pilot:
        print(table.rstrip())
    else:
        require(table == (HERE/'separation.csv').read_text('ascii'), 'regression table')
    print(json.dumps(info, indent=2))
