"""Quick admission tests and archive comparison. No 216-setting search."""
import argparse
import json
import os
from pathlib import Path
import sys
import warnings

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT), str(ROOT/'propagation'), str(HERE)]
if __name__ == '__main__':
    for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'BLIS_NUM_THREADS',
                'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS'):
        os.environ[key] = '1'

import numpy as np
import power
import wave_prices
from price_path import CAP, Prices, PriceError, require, strict


def reject(f, match):
    try:
        f()
    except PriceError as error:
        require(match in str(error), f'unexpected error {error}')
        return
    raise AssertionError('invalid price accepted')


def scalar(signal):
    return power.Fixed(np.array([[signal]]), np.array([[3.]]), np.array([[1.]]), None)


def same(a, b, tol=0.):
    return a[3] == b[3] and all(np.allclose(x, y, rtol=tol, atol=tol)
                                for x, y in zip(a[:3], b[:3], strict=True))


def witness_probe(row):
    """Use the real LP coefficients including its initial target before backtracking."""
    block = power.Fixed(*(np.array(row[k]) for k in ('signal', 'total', 'cost')), None)
    initial = row['initial']
    old_error = ''
    with strict():
        try:
            power.allocation(block, initial)
        except RuntimeWarning as exc:
            old_error = str(exc)
    require('invalid value' in old_error and 'divide' in old_error, 'historical warning absent')

    # Isolate the one diagnostic replay that permits the expected warning.
    with warnings.catch_warnings(record=True) as seen, np.errstate(invalid='warn', divide='warn'):
        warnings.simplefilter('always', RuntimeWarning)
        previous = power.allocation(block, initial)
    require(len(seen) > 0 and all(w.category is RuntimeWarning and str(w.message) == old_error
                                  for w in seen), 'unexpected historical diagnostics')
    guarded = Prices()
    with strict():
        new = guarded.allocation(block, initial)
    v = row['result']
    stored = [np.asarray(v[k]) for k in ('watts', 'users', 'resources')]+[v['steps']]
    require(same(new, previous) and same(new, stored, 1.e-8), 'real LP return differs')
    event = next(e for e in guarded.skips if e['step'] == row['step'])
    require(abs(event['xi']-row['target']) <= 1.e-10 and event['eta'] == 0.
            and min(event['user_mass'], event['resource_mass']) == 0., 'real LP branch')
    raw = np.asarray(row['raw_prices'])
    u = block.signal.shape[1]
    require(raw.shape == (u+block.cost.shape[1],) and
            min(np.maximum(raw[:u], 0.).sum(), np.maximum(raw[u:], 0.).sum()) == 0.,
            'original zero price group')
    return dict(case=row['case'], call=row['call'], warning=old_error,
                historical_warnings=len(seen), skipped=len(guarded.skips),
                steps=new[3], same_return=True)


def exercise(row):
    result = {}
    tested = []
    old = (power.simplex, power.allocation, wave_prices.simplex, wave_prices.allocation)
    with strict():
        valid = scalar(2.)
        direct = power.allocation(valid, .25)
        p = Prices()
        now = p.allocation(valid, .25)
        require(same(now, direct) and not p.skips and now[3] == 2, 'positive path')
        require(all(np.array_equal(x, [1.]) for x in now[:3]), 'unit prices and power')
        tested.append('positive target and original update')

        q = Prices()
        backoff = q.allocation(valid, .9)
        require(sum(r['eta'] == 0. for r in q.skips) == 1 and backoff[3] == 3
                and same(backoff, (*direct[:3], 3)), 'zero then positive')
        tested.append('skip and halve')

        bad = Prices()
        with bad.installed():
            reject(lambda: power.allocation(scalar(0.), .9), 'zero LP value at iteration limit')
            require(len(bad.skips) == CAP and bad.positive == bad.normalizations == 0,
                    'unsupported final update')
        tested.append('zero until iteration limit')

        z = Prices()
        reject(lambda: z.simplex(np.array([0., 0.])), 'price mass')
        reject(lambda: z.simplex(np.array([1., np.nan])), 'finite price')
        reject(lambda: z.simplex(np.array([1., np.inf])), 'finite price')
        reject(lambda: z.simplex(np.array([1., -.01])), 'negative price')
        reject(lambda: z.positive_prices(.1, np.ones(1), np.zeros(1)), 'price mass')
        reject(lambda: z.positive_prices(.1, np.zeros(1), np.ones(1)), 'price mass')
        reject(lambda: z.positive_prices(.1, np.ones(1), np.ones(1)), 'dual mass')
        require(np.array_equal(z.simplex(np.array([-1.e-13, 1.])), [0., 1.])
                and z.small_negatives == 1 and z.worst_negative == -1.e-13, 'clipping audit')
        tested.append('invalid prices and reported roundoff')

        def fail():
            with Prices().installed():
                wave_prices.simplex(np.zeros(1))
        reject(fail, 'price mass')
        require(old == (power.simplex, power.allocation, wave_prices.simplex,
                        wave_prices.allocation), 'restore after exception')
        tested.append('both bindings and restoration')
    if row is not None:
        result['real_lp'] = witness_probe(row)
        tested.append('recorded LP with warning promoted to error')
    result.update(tests=tested, repeated_zero_steps=len(bad.skips))
    return result


if __name__ == '__main__':
    from run_prices import verify
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--run', type=Path, help='also read all 12 files from a separate new run')
    cli.add_argument('--reference', type=Path, default=ROOT/'propagation')
    args = cli.parse_args()
    report = verify(args.run or HERE, args.reference, args.run is not None)
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit(0 if report['exact'] else 1)
