"""Exact orbital distances with a new allocation over the frozen transmit policies."""
import argparse
from pathlib import Path

import numpy as np

from propagate import HERE, channels, need
from clean_table import table
from moments import norm2, outer
from power import Fixed, Problem, TOL, allocation, lower, resources
from replay import decode
from wave_compare import EPS, changes, pairs, rankings
from wave_paths import finite, full, path_id
from wave_report import case, emit, records
from wave_transfer import source


def streams(state, method, prices, rho, delta):
    """Form desired, total and resource coefficients per transmitted watt."""
    ch = state.ch
    fast = 'TTS' in method
    n = ch.n
    U = ch.a[..., :, None]*ch.b[..., None, :]*delta['incident']
    r = ch.r*state.phase
    add = np.einsum('junm,um->jun', U, r)
    h = ch.d*delta['d'] + add
    psi = outer(ch.t*delta['t']) + ch.tv[:, None, None]*ch.identity
    offset = 1.+ch.gv+abs(ch.gd+np.sum(ch.gr*delta['gr']*r, axis=1))**2
    B = ch.rv*np.einsum('junm,jukm->junk', U, U.conj())
    Q = outer(h)+B+ch.white[..., None, None]*ch.identity
    unit = None
    trace = np.trace(Q, axis1=-2, axis2=-1).real
    if fast:
        C = Q/trace[..., None, None]
        signal = trace
    else:
        if method.startswith('AP'):
            # Recover even nominally inactive streams from the original prices.
            unit = Problem(state).matrix(prices, rho).direction
        else:
            unit = state.h/np.linalg.norm(state.h, axis=-1, keepdims=True)
        C = outer(unit)
        signal = abs((unit.conj()*h).sum(axis=-1))**2
    total = np.einsum('juab,jiab->jui', C.conj(), Q).real
    if fast:
        # Re-express the fourth moment as trace(Q)^2 plus Var(||h||^2).
        trb = np.trace(B, axis1=-2, axis2=-1).real
        var = np.sum(abs(B)**2, axis=(-2, -1))+2*np.einsum('jun,junm,jum->ju', h.conj(), B, h).real
        var += 2*ch.white*(norm2(h)+trb)+n*ch.white**2
        var += 2*(n+1)*ch.av*ch.rv*(trb+2*(h.conj()*add).sum(axis=-1).real)
        var += n*(n+1)*ch.var_noise
        users = np.arange(ch.u)
        total[:, users, users] = trace+var/trace
    gt = np.einsum('jab,juab->ju', psi.conj(), C).real
    desired = signal[..., None]*np.eye(ch.u)
    block = Fixed((desired/offset).reshape(-1, ch.u), (total/offset).reshape(-1, ch.u),
                  resources(ch, gt), unit)
    return block, trace


def freeze(code, method, p, prices, rho):
    row = dict(case=code, method=method)
    for j in range(3):
        for u in range(6):
            row[f'watts_{j+1}_{u+1}'] = float(p[j, u]) if j < len(p) else ''
    row.update({f't_{u+1}': float(v) for u, v in enumerate(prices)})
    row.update({f'rho_{i}': float(rho[i]) if i < len(rho) else '' for i in range(4)})
    return row


def thaw(row, ch):
    p = np.array([[float(row[f'watts_{j+1}_{u+1}']) for u in range(ch.u)] for j in range(ch.j)])
    t = np.array([float(row[f't_{i+1}']) for i in range(ch.u)])
    rho = np.array([float(row[f'rho_{i}']) for i in range(ch.j+1)])
    return p, t, rho


def replay(state, method, delta, block, trace, p, t, rho):
    ch = state.ch
    need(min(t) >= 0. and min(rho) >= 0. and p.min() >= 0. and
         abs(t.sum()-1) < 1.e-9 and abs(rho.sum()-1) < 1.e-9, 'finite allocation')
    fast = 'TTS' in method
    coeff = p/trace if fast else p
    vectors = None if fast else np.sqrt(p)[..., None]*block.direction
    test = full(state, fast, coeff, vectors, delta)
    f = p.ravel()
    signal = block.signal.T @ f
    y = signal/(1.+block.total.T @ f-signal)
    load = block.cost.T @ f
    err = max(max(abs(y[i]-test[f'sinr_{i+1}']) for i in range(ch.u)),
              abs(load[0]-test['gt_ratio']), abs(max(load[1:])-test['power_ratio']))
    need(err < 1.e-6 and max(load) < 1.+1.e-8, 'dense finite-distance replay')
    z = float(max(block.fractions(t, rho)[0]))
    need(0. < z < 1., 'finite fixed-direction price')
    upper = z/(1.-z)
    gap = (upper-test['minimum'])/max(1., upper)
    need(gap >= -1.e-8, 'fixed-direction upper bound')
    return test, upper, gap, float(err)


def results(root, verify=False):
    bank, _ = records(root, 'sphere')
    links = source((root/'long-links.csv').read_text('utf8'))
    witness = source((root/'orbit-weights.csv').read_text('utf8')) if verify else {}
    curves = source((root/'orbit.csv').read_text('utf8')) if verify else {}
    data, saved, cached = [], [], {}
    for cfg, row in bank.items():
        code = case(cfg, row)
        lane = channels(cfg, 'sphere')[0]
        key = path_id(cfg)
        if key not in cached:
            cached[key] = finite(cfg)[0]
        delta = cached[key]
        for method, point in row['methods'].items():
            state, _, rho, _ = decode(row, lane, method)
            previous = links[code, method]
            block, trace = streams(state, method, np.array(point['t']), rho, delta)
            baseline = float(previous['minimum'])
            if verify:
                p, t, rho = thaw(witness[code, method], state.ch)
            else:
                p, t, rho, _ = allocation(block, baseline/(1.+baseline))
                _, p = lower(block, p)
                p = p.reshape(state.ch.j, state.ch.u)
            outcome, upper, gap, err = replay(state, method, delta, block, trace, p, t, rho)
            need(outcome['minimum'] >= baseline-1.e-6*max(1., baseline), 'preserve scaled design')
            entry = dict(case=code, method=method, nominal=float(previous['nominal']), scaled=baseline,
                         allocated=outcome['minimum'], fixed_upper=upper, gap=gap,
                         certified=int(-1.e-9 <= gap <= TOL), dense_error=err,
                         max_power=float(max(p.sum(axis=1))), gt=cfg.limit*outcome['gt_ratio'],
                         sum_rate=outcome['sum_rate'], **{k: v for k, v in outcome.items() if k.startswith('sinr_')})
            if verify:
                stored = curves[code, method]
                for k in entry:
                    if k not in ('case', 'method', 'dense_error'):
                        need(abs(entry[k]-float(stored[k])) < 1.e-6, 'saved orbital score')
            else:
                saved.append(freeze(code, method, p, t, rho))
            data.append(entry)
    need(len(data) == len(links) == 1152, 'orbital methods')
    if verify:
        need(len(curves) == len(witness) == 1152, 'saved orbital endpoints')
    return data, saved, links


def products(root=HERE):
    data, saved, legs = results(root)
    limit = 1./(1.-EPS)
    reasons = dict(power_only=0, gt_only=0, both=0, neither=0)
    for r in legs.values():
        p, g = float(r['power_ratio']) > limit, float(r['gt_ratio']) > limit
        reasons['both' if p and g else 'power_only' if p else 'gt_only' if g else 'neither'] += 1
    lookup = {(r['case'], r['method']): r for r in data}
    import csv
    with (root/'matched.csv').open(encoding='utf8', newline='') as f:
        layout = list(csv.DictReader(f))
    for r in layout:
        key = 'allocated' if r['figure'] == '11' else 'sum_rate'
        a, b = [lookup[r[c], r['method']][key] for c in ('multi', 'single')]
        r['allocated'] = a/b
        r['sphere'] = float(r['sphere'])
    info = dict(rows=len(data), violations_before=reasons, max_dense_error=max(r['dense_error'] for r in data),
                max_gap=max(r['gap'] for r in data),
                uncertified=[[r['case'], r['method']] for r in data if not r['certified']],
                vs_scaled=changes(data, 'scaled', 'allocated'), vs_nominal=changes(data, 'nominal', 'allocated'),
                rankings=rankings(data, ('nominal', 'allocated')),
                layouts={str(f): pairs([r for r in layout if r['figure'] == str(f)], 'sphere', 'allocated')
                         for f in (11, 12)})
    return {'orbit.csv': table(data), 'orbit-weights.csv': table(saved), 'orbit.json': info}


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--root', type=Path, default=HERE)
    cli.add_argument('--out', type=Path, required=True)
    args = cli.parse_args()
    emit(args.out, products(args.root))
