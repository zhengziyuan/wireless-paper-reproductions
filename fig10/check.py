"""Verify saved Table I LoS designs with independent scoring and admission tests.

Run python check.py in the public fig10 directory. For an unfinished calculation
use --partial --results PATH. The checker reconstructs the physical channel and
the common random draws. It never reads a plotted ordinate or a historical rate.
"""
import argparse
import json
import math
from pathlib import Path
from statistics import stdev

from solve import channel_law, draws
import numpy as np
from scipy.linalg import eigh

POWER = 100.
TAU = 10. ** (-3/10)
N = 1000
METHODS = ('NoRIS', 'TwoStage', 'AO')


def require(ok, tag):
    if not ok:
        raise ValueError(tag)


def vector(data, shape):
    v = np.asarray(data, dtype=float)
    require(v.shape == shape and np.isfinite(v).all(), f'finite array {shape}')
    return v


def complex_array(data, shape):
    return vector(data['real'], shape) + 1j * vector(data['imag'], shape)


def close(actual, expected, tol, tag):
    a, b = np.asarray(actual), np.asarray(expected)
    require(a.shape == b.shape, tag + ' shape')
    gap = float(np.max(np.abs(a - b)))
    require(gap <= tol, f'{tag} error {gap:.5g}')
    return gap


def covariance(z, k, phase=None):
    """One Hermitian second moment per receiver, protected users first."""
    result = []
    for i in range(16):
        name, j = ('nhu', i) if i < k else ('direct', i - k)
        m = z[name + '_mean'][j]
        v = np.diag(z[name + '_variance'][j]).astype(complex)
        if phase is not None and i >= k:
            b = z['ground_mean'][j] * phase
            r = z['ground_variance'][j]
            a = z['matrix_mean']
            m = m + b @ a
            # Random ground field passing through the mean satellite channel.
            f = np.sqrt(r[:, None]) * a
            v += f.conj().T @ f
            # The same satellite scatter reaches this terminal via all panels.
            v += np.diag((np.abs(b)**2 + r) @ z['matrix_variance'])
        result.append(v + np.outer(m.conj(), m))
    return np.stack(result)


def dh_power(c, w):
    return np.stack([np.real(np.diag(w.conj().T @ a @ w)) for a in c])


def ratios(p, noise=1.):
    wanted = np.diagonal(p, axis1=-2, axis2=-1)
    other = p * (1. - np.eye(p.shape[-1]))
    return wanted / (noise + other.sum(axis=-1))


def admission(q, c):
    """Verify primal and dual witnesses, including the separate power gate."""
    k = len(c)
    b, gate = q['bound'], q['gate']
    lo, hi = b['lower'], b['upper']
    require(b['watts'] == POWER and gate['target'] == TAU and
            0 < lo < hi and hi - lo < 1e-7, 'bracket parameters')
    close(b['width'], hi - lo, 1e-14, 'bracket width')
    v = complex_array(b['V'], (16, k))
    close(np.linalg.norm(v, axis=0), np.ones(k), 1e-11, 'unit directions')
    p, a = (vector(b[name], (k,)) for name in ('prices', 'shares'))
    require(min(p) > 0 and min(a) > 0 and abs(p.sum()-1) < 1e-11 and
            abs(a.sum()-1) < 1e-11, 'bracket simplex')
    actual = ratios(dh_power(c, v * np.sqrt(a)), 1. / POWER)
    require(lo < min(actual) and max(actual) < hi, 'bracket primal')
    s = np.eye(16) / POWER + sum(x * m for x, m in zip(p, c))
    dual = min(np.linalg.eigvalsh(hi/(1+hi) * s - x * m)[0]
               for x, m in zip(p, c))
    require(dual > 0, 'bracket dual')
    close(dual, b['minimum_slack'], 1e-10, 'bracket slack')
    require((gate['feasible'] is True and TAU < lo) or
            (gate['feasible'] is False and TAU > hi), 'admission decision')
    if not gate['feasible']:
        y = vector(gate['prices'], (k,))
        require(min(y) >= 0 and y.sum() > POWER, 'exclusion prices')
        s = np.eye(16) + sum(x * m for x, m in zip(y, c))
        low = min(np.linalg.eigvalsh(s - (1. + 1./TAU) * x * m)[0]
                  for x, m in zip(y, c))
        require(low > 0, 'exclusion PSD')
        close(low, gate['psd'], 1e-8, 'exclusion slack')
        close(y.sum(), gate['lower'], 1e-8, 'exclusion bound')
        return
    p, a = (vector(gate[name], (k,)) for name in ('powers', 'downlink'))
    require(min(p) > 0 and min(a) > 0 and 0 < gate['required'] < POWER, 'gate budget')
    close([p.sum(), a.sum()], [gate['required']]*2, 1e-7, 'two power budgets')
    s = np.eye(16) + sum(x * m for x, m in zip(p, c))
    v = np.column_stack([eigh(m, s, subset_by_index=(15, 15))[1][:, 0] for m in c])
    v /= np.linalg.norm(v, axis=0)
    g = dh_power(c, v)
    close(ratios(g * a), np.full(k, TAU), 1e-8, 'gate downlink')
    close(ratios(g.T * p), np.full(k, TAU), 1e-8, 'gate uplink')


def check_trials(d, key, starts):
    t = d['trials']
    require(len(t) == starts, 'start count')
    for i, r in enumerate(t):
        require(r['seed'] == i and r['score'] >= r['first'] - 1e-7 and
                0 <= r['power_error'] < 1e-7 and r['protection_margin'] >= -1e-8 and
                r['active_gap'] >= -1e-10 and r['phase_norm'] >= 0, f'start {i}')
        require(r['active_steps'] >= 0 and r['evals'] > 0 and r['phase_steps'] >= 0,
                f'iteration counters {i}')
        passed = r['active_gap'] <= 1e-5 and r['phase_norm'] <= 1e-6
        if key == 'AO':
            require(1 <= r['cycles'] <= 200 and r['change'] >= 0, 'AO cycles')
            passed = passed and r['change'] < 1e-4
            require(passed or r['cycles'] == 200, 'AO premature exit')
        else:
            require(r['cycles'] == 0 and r['change'] is None, 'single block')
            close(r['first'], r['score'], 1e-8, 'single-block score')
        require(passed is r['stopped'], f'stop flag {i}')
    i = int(np.argmax([a['score'] for a in t]))
    require(d['index'] == i and d['score'] == t[i]['score'], 'selected restart')
    return sum(r['stopped'] for r in t), t[i]


def check_design(z, sample, k, key, d, picked, errors):
    w = complex_array(d['W'], (16, 16))
    p = complex_array(d['phase'], (25,))
    close(np.abs(p), np.ones(25), 1e-10, 'unit phases')
    power = float((np.abs(w)**2).sum())
    close(power, POWER, 1e-7, 'total power')
    close(abs(power - POWER), picked['power_error'], 1e-10, 'selected power error')
    if key == 'NoRIS':
        close(p, np.ones(25), 1e-12, 'no surface')
    c = covariance(z, k, None if key == 'NoRIS' else p)
    require(np.linalg.eigvalsh(c).min() >= -1e-10, 'covariance PSD')
    r = ratios(dh_power(c, w))
    require(min(r[:k]) >= TAU - 1e-8, 'full statistical protection')
    close(min(r[:k])-TAU, picked['protection_margin'], 1e-8, 'selected margin')
    require(0 <= d['power_check'] < 1e-7, 'saved independent check')
    score = math.fsum(math.log2(1 + v) for v in r[k:])
    errors['ratios'] = max(errors['ratios'], close(r, d['sinr'], 1e-7, 'all SINR'))
    errors['score'] = max(errors['score'], close(score, d['score'], 1e-8, 'moment score'))

    # Compute the field of every precoded stream before applying the RIS.
    # The optimizer instead constructs an effective channel before precoding.
    h, g, b, _ = sample
    field = h @ w
    if key != 'NoRIS':
        field[:, k:] += np.einsum('bum,bmj->buj', b * p, g @ w)
    received = ratios(np.abs(field)**2)
    rates = np.log1p(received) / math.log(2.)
    sums = rates[:, k:].sum(axis=1)
    mc = d['mc']
    checks = [
        ('samples', sums, 6e-11),
        ('mean', math.fsum(sums)/N, 1e-10),
        ('se', stdev(sums.tolist()) / math.sqrt(N), 1e-10),
        ('users', rates.mean(axis=0), 1e-10),
        ('outage', np.count_nonzero(received[:, :k] < TAU, axis=0)/N, 0.),
    ]
    for name, actual, tol in checks:
        errors[name] = max(errors[name], close(actual, mc[name], tol, name))


def verify(folder, partial=False):
    expected = {f'{m}{i:02}.json' for m in 'AB' for i in range(1, 19)}
    present = {p.name for p in folder.glob('*.json')}
    missing = sorted(expected - present)
    require(present and not present - expected, 'empty results or unexpected JSON')
    require(partial or not missing, f'missing {missing}')
    summary = dict(files=len(present), missing=missing, infeasible=[], models={},
                   designs=0, sample_rates=0, nonstopped_winners=[],
                   max_abs_error={s: 0. for s in
                                  ('score', 'ratios', 'samples', 'mean', 'se', 'users', 'outage')})
    for name in sorted(present):
        try:
            q = json.loads((folder/name).read_bytes())
            model, case = name[0], int(name[1:3])
            block, rem = divmod(case - 1, 6)
            db, u, k = 10 * block, rem + 1, 15 - rem
            require((q['model'], q['case'], q['U'], q['db'], q['ground_db'], q['watts']) ==
                    (model, case, u, db, 20, POWER), 'case identity')
            z = channel_law(model, u, db)
            admission(q, covariance(z, k)[:k])
            table = summary['models'].setdefault(model, dict(feasible=0, methods={}))
            if not q['gate']['feasible']:
                require(q['designs'] == {}, 'inadmissible solution')
                summary['infeasible'].append(name[:3])
                continue
            table['feasible'] += 1
            starts = q['starts']
            require(q['draws'] == N and set(q['designs']) == set(METHODS) and
                    (starts == 50 or (partial and 1 <= starts <= 50)), 'experiment budget')
            sample = draws(z, u)
            for key in METHODS:
                d = q['designs'][key]
                stopped, picked = check_trials(d, key, starts)
                check_design(z, sample, k, key, d, picked, summary['max_abs_error'])
                counts = table['methods'].setdefault(key, dict(starts=0, stopped=0, winners_stopped=0))
                counts['starts'] += starts
                counts['stopped'] += stopped
                counts['winners_stopped'] += int(picked['stopped'])
                if not picked['stopped']:
                    summary['nonstopped_winners'].append(name[:3] + '/' + key)
                summary['designs'] += 1
                summary['sample_rates'] += N
        except Exception as exc:
            raise ValueError(f'{name} failed: {exc}') from exc
    return summary


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results', type=Path, default=Path(__file__).resolve().parent/'results')
    ap.add_argument('--partial', action='store_true', help='Allow a subset or reduced start count.')
    args = ap.parse_args()
    print(json.dumps(verify(args.results, args.partial), indent=2, allow_nan=False))
