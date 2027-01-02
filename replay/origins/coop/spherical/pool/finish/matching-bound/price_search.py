"""Generate MR all-phase upper witnesses using the public physical grid alone."""
from pathlib import Path
import argparse
import json
import numpy as np
from mr_models import source, Setting
from quadratic import audit, require
from hull_price import Hull

PACK = 10
BUFFER = 2.e-8


def packed(groups, lam, rho):
    masks = [sum(1 << int(id_) for id_ in a) for a in groups]
    weights = [float(format(x, '.12g')) for x in np.r_[lam, rho]]
    return masks+weights


def evaluate(box, groups, row):
    # Re-normalize after price serialization. An LP tolerance is never
    # substituted for column feasibility.
    lam = np.asarray(row[6:12])
    rho = np.asarray(row[12:])
    lam /= lam.sum()
    rho /= rho.sum()
    a, b = box.linear(groups)
    d = b@lam+box.R@rho
    require(min(lam) >= 0. and min(rho) >= 0. and min(d) > 0., 'price cone')
    return float(max((a@lam)/d))


def solve(id_, cases, labels):
    key, name = labels[id_]
    audit.reset()
    box = Hull(Setting(cases[key], name))
    root = box.linear_price(box.every, 1.)
    all_prices = packed(box.every, root['user'], root['resource'])
    first = evaluate(box, box.every, all_prices)
    last, _, _ = box.search()
    rows = []
    prices = []
    for leaf in last:
        assignment = leaf['assignment']
        item = packed(assignment, leaf['user'], leaf['resource'])
        prices.append(evaluate(box, assignment, item))
        rows.append(item)
    if first < max(prices):
        rows = [all_prices]
        prices = [first]
    return dict(id=id_, case=key, method=name, modes=box.m, supports=audit.count,
                shifted=audit.unit, lps=box.solved, root=first, initial=all_prices,
                upper=max(prices)*(1.+BUFFER), leaves=rows)


def save(folder, items):
    body = json.dumps(items, separators=(',', ':'), allow_nan=False)+'\n'
    require(len(body.encode('utf8')) < 700000, 'split the witness group')
    with (folder/('price-%03d.json' % items[0]['id'])).open('x', encoding='utf8', newline='') as f:
        f.write(body)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--start', type=int, default=0)
    p.add_argument('--stop', type=int, default=336, help='exclusive index')
    p.add_argument('--out', type=Path, required=True, help='new directory')
    a = p.parse_args()
    cfg, _, labels = source(False)
    require(0 <= a.start < a.stop <= len(labels), 'range')
    a.out.mkdir(parents=True, exist_ok=False)
    batch = []
    for i in range(a.start, a.stop):
        r = solve(i, cfg, labels)
        batch.append(r)
        print(i, r['case'], r['method'], format(r['upper'], '.11g'), len(r['leaves']), flush=True)
        if len(batch) == PACK or i+1 == a.stop:
            save(a.out, batch)
            batch = []


if __name__ == '__main__':
    main()
