"""Cross-score separated endpoints and probe sensitivity to the initialization."""
from pathlib import Path
import argparse
import csv
import io
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from transfer import grid, parameters, describe, generate, limits
from channel import need, combine
from instant_solver import evaluate, residuals, downlink
from joint import joint
from alternating import alternate


def load(p):
    return json.loads(p.read_text(encoding='utf-8'))


def cases():
    for i, (panel, index) in enumerate(grid()):
        base = load(ROOT / 'transferred' / f'case-{i:02d}.json')
        native = load(ROOT / 'physical-native' / f'mt-{i:02d}.json')
        need((base['panel'], base['index']) == (panel, index) and
             native['panel'] == 'physical-' + panel and native['index'] == index and
             native['admitted'] == list(range(1000)), 'joint cohort')
        for key, tol in (('Joint', 1.e-5), ('Alternating', .1)):
            x = np.asarray(base['raw'][key])
            y = np.asarray(native[key]['rates'])
            take = np.flatnonzero(abs(x - y) > tol)
            if len(take):
                yield i, key, take, x, y


def run(z, key):
    return joint(*z, iterations=600) if key == 'Joint' else alternate(*z, cap=100)


def capture(r, i):
    return dict(shares=r['weights'][i].tolist(), angles=r['theta'][i].tolist(),
                history=r['path'][i].tolist(), share_gap=float(r['gap'][i]),
                angle_norm=float(r['angle'][i]), steps=int(r['steps'][i]))


def perturb(z, key):
    # No change in the propagation paths or receiver noise.
    m = z[3].shape[1]
    j = np.arange(m)
    u = np.arange(1, 4)[:, None]
    D = np.cos((np.pi / m) * u * (j + .5))
    D /= abs(D).max(axis=1, keepdims=True)
    delta = np.concatenate([d * D for d in (1.e-10, -1.e-10, 1.e-6, -1.e-6)])
    block = [np.repeat(x, len(delta), axis=0) for x in z]
    block[3] += delta
    result = run(block, key)
    return [dict(direction=i % 3 + 1, change=float([1.e-10, -1.e-10, 1.e-6, -1.e-6][i // 3]),
                 rate=float(result['path'][i, -1]), passed=bool(result['stopped'][i]),
                 shares=result['weights'][i].tolist(), angles=result['theta'][i].tolist())
            for i in range(len(delta))]


def select(z, j):
    return [a[j:j + 1] for a in z]


def generate_records():
    out = []
    err = 0.
    total = 0
    for i, key, take, x, _ in cases():
        cfg = parameters(*grid()[i])
        info = describe(cfg)
        with limits(info['watts'], info['threshold']):
            bank, ids, _ = generate(cfg, 1000)
            need(np.array_equal(ids, np.arange(1000)), 'cohort size')
            r = run(bank, key)
            total += len(ids)
            err = max(err, float(max(abs(r['path'][:, -1] - x))))
            for j in take:
                out.append(dict(key=key, setting=i, draw=int(j), **capture(r, j),
                                trials=perturb(select(bank, j), key)))
    return dict(checked=total, error=err, samples=out)


def score(z, samples, info):
    h, g, B, _, p = [np.repeat(x, len(samples), axis=0) for x in z]
    w = np.vstack([s['shares'] for s in samples])
    a = np.vstack([s['angles'] for s in samples])
    need(np.min(w) >= 0. and max(abs(w.sum(axis=1) - 1.)) < 1.e-10, 'nonnegative shares')
    y = evaluate(h, g, B, a, w, p)
    _, r, margin, power = downlink(combine(h, g, B, a), y, 16 - B.shape[1])
    gs, gp = residuals(y, w, True)
    q = np.asarray([s['rate'] if 'rate' in s else s['history'][-1] for s in samples])
    residual = max(abs(q - r.sum(axis=1)))
    need(residual < 1.e-7 and max(abs(power - info['watts'])) < 1.e-7 and
         min(margin) > -1.e-8, 'crossed downlink')
    for i, s in enumerate(samples[:2]):
        need(max(abs(gs[i] - s['share_gap']), abs(gp[i] - s['angle_norm'])) < 1.e-7, 'derivatives')
    for j, s in enumerate(samples[2:], 2):
        need(s['passed'] == (max(gs[j], gp[j]) <= 1.e-5), 'perturbed residual')
    return dict(rate=float(residual), power=float(max(abs(power - info['watts']))),
                shortfall=max(0., float(-min(margin)))), r


def first(diff, threshold):
    t = np.flatnonzero(diff > threshold)
    return int(t[0]) if len(t) else ''


def report(px, my):
    stats = dict(rate=0., power=0., shortfall=0.)
    rows = []
    n = 0
    for i, key, take, x, y in cases():
        panel, index = grid()[i]
        cfg = parameters(panel, index)
        info = describe(cfg)
        with limits(info['watts'], info['threshold']):
            bank, ids, _ = generate(cfg, 1000)
            need(np.array_equal(ids, np.arange(1000)), 'all channels')
            for j in take:
                a, b = px['samples'][n], my['samples'][n]
                for s, old in ((a, x[j]), (b, y[j])):
                    need((s['key'], s['setting'], s['draw']) == (key, i, j), 'same channel')
                    h = np.array(s['history'])
                    need(abs(h[-1] - old) < 1.e-7 and np.min(np.diff(h)) >= -1.e-10 and
                         h.shape == ((601,) if key == 'Joint' else (101,)), 'trajectory')
                n += 1
                d = abs(np.asarray(a['history']) - b['history'])
                need(d[0] < 1.e-7, 'same start')
                probes = a['trials']
                need(len(probes) == 12, 'six symmetric starts per scale')
                tests, r = score(select(bank, j), [a, b] + probes, info)
                for k in stats:
                    stats[k] = max(stats[k], tests[k])
                c = np.asarray([v['rate'] for v in probes])
                row = dict(setting=i, panel=panel, index=index, draw=int(j), method=key,
                           python=x[j], matlab=y[j], matlab_minus_python=y[j] - x[j],
                           first_1e_minus_8=first(d, 1.e-8), first_1e_minus_5=first(d, 1.e-5),
                           first_1e_minus_2=first(d, .01), steps_python=a['steps'], steps_matlab=b['steps'],
                           residual_python=max(a['share_gap'], a['angle_norm']),
                           residual_matlab=max(b['share_gap'], b['angle_norm']),
                           rms_phasor=float(np.sqrt(np.mean(abs(np.exp(1j * np.asarray(a['angles'])) -
                                                                    np.exp(1j * np.asarray(b['angles'])))**2))),
                           share_L1=sum(abs(np.atleast_1d(a['shares']) - np.atleast_1d(b['shares']))),
                           users_switched=sum((r[0] > 1.e-7) != (r[1] > 1.e-7)),
                           weakest_python=min(r[0]), weakest_matlab=min(r[1]),
                           tiny_low=min(c[:6]), tiny_high=max(c[:6]),
                           small_low=min(c[6:]), small_high=max(c[6:]),
                           passed=sum(s['passed'] for s in probes))
                rows.append(row)
    need(n == len(px['samples']) == len(my['samples']), 'complete case list')
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue(), stats


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--repeat', type=Path, help='re-solve full batches, write a new JSON file')
    args = parser.parse_args()
    if args.repeat:
        q = generate_records()
        with args.repeat.open('x', encoding='utf8') as f:
            json.dump(q, f, allow_nan=False)
        print('Repeat maximum shift from archived Python rate', q['error'])
    else:
        table, peaks = report(load(HERE / 'python.json'), load(HERE / 'matlab.json'))
        saved = list(csv.DictReader(io.StringIO((HERE / 'differences.csv').read_text('utf8'))))
        for a, b in zip(saved, csv.DictReader(io.StringIO(table)), strict=True):
            need(a.keys() == b.keys(), 'columns')
            for k in a:
                if a[k] != b[k]:
                    need(abs(float(a[k]) - float(b[k])) < 1.e-9, k)
        print('Cross-evaluated', len(saved), 'channels. Max errors', peaks)
