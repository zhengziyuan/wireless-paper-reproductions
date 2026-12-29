"""Recheck the one previously closed ordered, fixed-sample experiment."""
import argparse
import itertools
import json
import sys
from pathlib import Path
import numpy as np

if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from physics import channel, mobile, scenario
from ranking import MODES, need


def axes():
    return np.asarray(list(itertools.product((-1.6, 0., 1.6), repeat=2)))


def tuples():
    return list(itertools.permutations(range(9),4))


def evaluate(sc):
    grid = axes()
    rows = []
    pmax = leak = 0.
    for ix in tuples():
        h = channel(grid[list(ix)], sc)
        row = []
        for mode in MODES:
            rates, powers, off = mobile(h, 1., mode)
            need(rates.shape == (1000,) and np.isfinite(rates).all() and rates.min() > 0, 'draws')
            pmax = max(pmax, float(abs(powers-1).max()))
            if mode == 'ZF':
                leak = max(leak, float(off.max()))
            row.append(float(rates.mean()))
        rows.append(row)
    need(pmax < 1e-8 and leak < 1e-9, 'physical constraints')
    return dict(means=rows, power_error=pmax, zf_leakage=leak)


def summarize(data, saved):
    x = np.asarray(data['means'])
    ix = tuples()
    need(len(ix) == len(set(ix)) == 3024 and x.shape == (3024,2), 'permutation count')
    need(np.isfinite(x).all() and x.min() > 0, 'nonpositive mean')
    groups = {}
    for j, p in enumerate(ix):
        groups.setdefault(tuple(sorted(p)), []).append(j)
    need(len(groups) == 126 and all(len(v) == 24 for v in groups.values()), 'unordered partition')
    check = {}
    for j, m in enumerate(MODES):
        r = data['previous'][m]
        at = ix.index(tuple(r['winner']))
        z = saved[m]
        first = ix.index(tuple(z['winner']))
        need(abs(x[at,j]-r['mean']) < 1e-8 and abs(x[first,j]-z['mean']) < 1e-8, 'mean identity')
        need(x[:,j].max()-x[at,j] < 1e-10, 'archived ordered winner')
        bucket = x[groups[ix[first]],j]
        check[m] = dict(statistical_choice=z['winner'], mean_at_statistical_choice=z['mean'],
                        ordered_choice=r['winner'], mean_at_ordered_choice=r['mean'],
                        same_set=sorted(r['winner']) == z['winner'], difference=r['mean']-z['mean'],
                        permutation_span=float(np.ptp(bucket)),
                        runner_up_gap=float(np.diff(np.sort(x[:,j])[-2:])[0]))
    return check


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--all-draws', action='store_true')
    opt = ap.parse_args()
    file = Path(__file__).with_name('ordered.json')
    data = json.loads(file.read_bytes())
    if opt.all_draws:
        fresh = evaluate(scenario(4,3,0,100.))
        need(abs(np.array(fresh['means'])-data['means']).max() < 1e-8, 'replay difference')
    from panel import records
    print(json.dumps(summarize(data, records()[0]['python']), indent=2))
