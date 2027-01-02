"""Optimize the precoder for an angular band while preserving user and point service."""
import argparse
import json
from pathlib import Path
from functools import lru_cache
import numpy as np
from solid import HERE, IDS, LABELS, ORDERS, Illumination, Moments, need, pack
from covariance import lower_bound, solve, slack

PASS = 1.e-8


def read(file):
    return json.loads(file.read_text('utf-8'))


@lru_cache(maxsize=6)
def cohort(mode):
    rows = read(HERE / 'reference' / f'mode-{mode}.json')
    need([r['seed'] for r in rows] == list(range(1,101)), 'ascending channel labels')
    return rows


def extract(entry):
    mode = entry['id']
    seed = entry['seed']
    obj = Illumination(mode, seed, entry['solution'])
    need(np.max(abs(np.array([obj.entry['rate'],obj.entry['nmse']])-entry['metrics'])) < 1.e-7,
         'same physical result as selected')
    return obj


def try_again(obj, moments):
    start = moments.evaluate(obj.original)['error']
    candidates = []
    for tol in (1.e-10, 5.e-12, 1.e-9):
        w, d = solve(obj, moments, tol)
        margins = slack(obj, w)
        error = moments.evaluate(w)['error']
        d.update(minimum=float(min(margins)), error=error, tolerance=tol)
        candidates.append((w,d))
        if d['minimum'] >= -PASS and error <= start + 1.e-10 and error - d['lower'] < 1.e-5:
            break
    best = max((v for _,v in candidates), key=lambda x:x['lower'])
    usable = [(w,q) for w,q in candidates if q['minimum'] >= -PASS and q['error'] <= start]
    chosen = min(usable, key=lambda z:z[1]['error']) if usable else (obj.original,None)
    idx = next((i for i,t in enumerate(candidates) if t[1] is chosen[1]), -1)
    return chosen[0], idx, best, [d for _,d in candidates]


def compute(entry):
    obj = extract(entry)
    low, high = [obj.moments(t) for t in ORDERS]
    w, idx, dual, notes = try_again(obj, high)
    bound2 = lower_bound(obj,low,dual['proxy'],dual['multipliers'])
    start = high.evaluate(obj.original)
    result = high.evaluate(w)
    cross = [low.evaluate(v)['error'] for v in (obj.original,w)]
    gap = result['error']-dual['lower']
    need(gap >= -1.e-6, 'lower bound exceeds returned value')
    return dict(id=entry['id'], seed=entry['seed'], before=obj.entry, after=obj.evaluate(w),
                mismatch=obj.match, start=start, result=result, coarse=cross, low_bound=bound2,
                gap=gap, lower=dual['lower'], chosen=idx, trials=notes, design=pack(w),
                moments=high.dump(), secondary=low.dump())


def index(j):
    return IDS[j//100], j % 100 + 1


def input_at(j):
    key, seed = index(j)
    return cohort(key)[seed-1]


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--id', type=int, default=42, choices=IDS)
    parser.add_argument('--seed', type=int, default=1, choices=range(1,101))
    parser.add_argument('--output', type=Path)
    arg = parser.parse_args()
    r = compute(cohort(arg.id)[arg.seed-1])
    print({k:r[k] for k in ('before','after','start','result','gap','lower','chosen')})
    if arg.output:
        with arg.output.open('x', encoding='utf8') as f:
            json.dump(r, f, allow_nan=False)
