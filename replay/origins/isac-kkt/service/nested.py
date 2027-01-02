"""Reuse feasible submodels, then solve with normalized transmit beams.

This experiment uses the same applications, thresholds and angle boxes as
constrained.py. It is a separate search budget.
"""
import argparse
import csv
import io
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from constrained import (ID, LABELS, HERE, CHECK, TOL, layout, Model, physical,
                         decode, coordinates, need)

SOURCES = ((0,), (1, 0), (2, 0), (3, 1, 2))
CAP = 450


def read(p):
    return json.loads(p.read_text('utf-8'))


def evaluate(m, state, label):
    metrics = physical(m.x, state)
    d = m.encode(*state)
    residual = m.conditions(d)
    need(np.max(abs(metrics - m.values)) < 1.e-7, 'physical evaluation')
    need(min((metrics[1:] - m.base[1:])/m.level) >= -TOL - 1.e-9, 'sensing constraints')
    return dict(id=int(label), metrics=metrics.tolist(), solution=coordinates(state), kkt=residual)


class Normalized:
    """Eliminate the power equality. A radial penalty removes the scale gauge."""
    def __init__(self, m, angle=.085, phase=2.):
        self.m = m
        self.d = m.n
        self.c = m.s
        self.scale = np.r_[np.ones(m.n), np.full(m.s - m.n, phase), np.full(len(m.upper), angle)]
        self.ratio = self.scale / m.scale
        self.limit = m.x.limits[m.free] / angle
        # If the initial NMSE is close to 1, a small absolute change can
        # consume a large share of the available normalized overlap.
        self.units = np.r_[max(.003, min(.5, 1 + m.base[1])), np.maximum(m.base[2:], .1)]
        self.cache = None
        self.best = None
        self.count = 0
        self.m.track = False

    def at(self, x):
        if self.cache is not None and np.array_equal(x, self.cache):
            return self
        self.cache = x.copy()
        y = x * self.ratio
        v = y[:self.d]
        norm = np.linalg.norm(v)
        need(norm > 1.e-14 and np.isfinite(norm), 'nonzero beam coordinate')
        v /= norm
        obj = self.m.current(y)
        d = obj.grad * self.ratio
        b = d[:, :self.d]
        b -= np.outer(b @ v, v)
        b /= norm
        self.objective = float(-obj.values[0] + .5*(norm - 1.)**2)
        self.gradient = -d[0].copy()
        self.gradient[:self.d] += (norm - 1.) * v
        self.gaps = (obj.values[1:] - obj.base[1:]) / self.units
        self.jac = d[1:] / self.units[:, None]
        self.state = y
        self.count += 1
        if min(obj.gaps) >= -1.e-10 and np.all(abs(x[self.c:]) <= self.limit + 1.e-10):
            if self.best is None or obj.values[0] > self.best[0]:
                self.best = float(obj.values[0]), x.copy()
        return self

    def solve(self, start, label, cap=CAP):
        x0 = self.m.encode(*start)/self.ratio
        bounds = [(None, None)]*self.c + [(-a, a) for a in self.limit]
        fit = minimize(lambda x: (self.at(x).objective, self.gradient), x0, jac=True,
                       constraints=[dict(type='ineq', fun=lambda x:self.at(x).gaps,
                                         jac=lambda x:self.at(x).jac)],
                       method='SLSQP', bounds=bounds, options=dict(maxiter=cap, ftol=1.e-12))
        keep = []
        for x in ([fit.x, self.best[1]] if self.best is not None else [fit.x]):
            if not np.isfinite(x).all():
                continue
            a = x.copy()
            a[self.c:] = np.clip(a[self.c:], -self.limit, self.limit)
            self.at(a)
            if self.m.current(self.state).gaps.min() < -TOL:
                continue
            state = self.m.decode(self.state)
            z = physical(self.m.x, state)
            if min((z[1:]-self.m.base[1:])/self.m.level) >= -TOL:
                keep.append(evaluate(self.m, state, label))
        note = dict(status=int(fit.status), iterations=int(fit.nit), evaluations=int(self.count))
        return choose(keep) if keep else None, note


def choose(rows):
    top = max(r['metrics'][0] for r in rows)
    return min((r for r in rows if r['metrics'][0] >= top - 1.e-8),
               key=lambda r: (r['kkt'] > CHECK, r['kkt'], -r['metrics'][0]))


def inputs(row):
    source = layout()[0]
    ref = decode(row['reference'], 4)
    seed = row['seed']
    base = physical(source[ID[0]].active([seed]), ref)
    need(max(abs(base-row['baseline'])) < 1.e-7, 'common physical reference')
    return [Model(source[k].active([seed]), ref, base) for k in ID]


def derivatives(row):
    results = []
    for i, m in enumerate(inputs(row)):
        obj = Normalized(m)
        x = m.encode(*decode(row['data'][i]['solution'], 4)) / obj.ratio
        x[:m.n] *= 1.17
        x[m.s:] *= .97
        obj.at(x)
        d = np.vstack((obj.gradient, obj.jac))
        rng = np.random.default_rng([3723495, int(row['seed']), i])
        for _ in range(6):
            b = rng.standard_normal(x.size)
            b /= np.linalg.norm(b)
            vals = []
            for scale in (1.e-6, -1.e-6):
                obj.at(x + scale * b)
                vals.append(np.r_[obj.objective, obj.gaps])
            g = (vals[0] - vals[1]) / 2.e-6
            results.append(float(max(abs(d @ b - g) / np.maximum(1., abs(g)))))
    return results


def refine(row, cap=CAP):
    out = {k:row[k] for k in ('reference','seed','baseline')}
    out['data'] = []
    for i, m in enumerate(inputs(row)):
        package, notes = [], []
        for j in SOURCES[i]:
            origin = row['data'][i] if j == i else out['data'][j]
            state = decode(origin['solution'], 4)
            z = evaluate(m, state, ID[i])
            need(max(abs(np.asarray(origin['metrics']) - z['metrics'])) < 1.e-7, 'nested model')
            note = dict(source=ID[j], original=z['metrics'][0], before=z['kkt'], steps=[])
            package.append(z)
            if z['kkt'] > CHECK:
                solver = Normalized(m)
                trial, status = solver.solve(state, ID[i], cap)
                if trial is not None:
                    status.update(rate=trial['metrics'][0], kkt=trial['kkt'])
                    package.append(trial)
                note['steps'].append(status)
            notes.append(note)
        result = choose(package)
        result.update(notes=notes)
        out['data'].append(result)
    return out


def products(results, source=HERE/'results'):
    from sides import directional
    settings, rows = [], []
    for seed in range(1,101):
        raw = read(source / f'seed-{seed:03d}.json')
        new = read(results / f'seed-{seed:03d}.json')
        need(raw['seed'] == seed == new['seed'] and raw['reference'] == new['reference'], 'reference')
        for i, m in enumerate(inputs(raw)):
            selected = new['data'][i]
            need(selected['id'] == ID[i], 'policy')
            point = evaluate(m, decode(selected['solution'], 4), ID[i])
            side = directional(m,decode(selected['solution'],4))
            kkt = point['kkt']
            rate, loss, p1, p2 = point['metrics']
            need(max(abs(np.array(selected['metrics']) - point['metrics'])) < 1.e-7 and
                 abs(kkt - selected['kkt']) < 2.e-5*max(1., kkt), 'state')
            calls, steps, starts = 0, 0, 0
            pool = []
            for t, j in zip(selected['notes'], SOURCES[i], strict=True):
                ancestor = raw['data'][i] if i == j else new['data'][j]
                start = evaluate(m, decode(ancestor['solution'], 4), ID[i])
                need(t['source'] == ID[j] and abs(t['original'] - start['metrics'][0]) < 1.e-7,
                     'all eligible sources')
                need(abs(t['before'] - start['kkt']) < 2.e-5*max(1., t['before']), 'entry check')
                pool.append(t['original'])
                for b in t['steps']:
                    if 'rate' in b:
                        pool.append(b['rate'])
                    starts += 1
                    steps += b['iterations']
                    calls += b['evaluations']
            need(abs(rate - max(pool)) <= 1.1e-8, 'feasible nested choice')
            earlier = raw['data'][i]
            rows.append(dict(channel=seed, policy=LABELS[i], rate=rate, nmse=-loss, power1=p1,
                             power2=p2, gain=rate-new['data'][0]['metrics'][0], old=earlier['metrics'][0],
                             recovery=rate-earlier['metrics'][0], old_kkt=earlier['kkt'], kkt=kkt,
                             contacts=side['near'], adjacent=side['count'], directional=side['norm'],
                             farthest=side['largest_cosine'], spread=side['spread'],
                             starts=starts, iterations=steps, evaluations=calls))
    for label in LABELS:
        d = [r for r in rows if r['policy'] == label]
        v = np.array([r['gain'] for r in d])
        settings.append(dict(policy=label, cases=len(d), before=sum(r['old_kkt']<=CHECK for r in d),
                             stopped=sum(r['kkt']<=CHECK for r in d),
                             sectors=sum(r['directional']<=CHECK for r in d),
                             contacts=sum(r['contacts']>0 for r in d),
                             mean=float(np.mean([r['rate'] for r in d])), paired=float(v.mean()),
                             se=float(v.std(ddof=1)/10), wins=int(sum(v>1.e-6)),
                             recovery=float(np.mean([r['recovery'] for r in d])),
                             improved=sum(r['recovery']>1.e-6 for r in d),
                             starts=sum(r['starts'] for r in d), evaluations=sum(r['evaluations'] for r in d)))
    f = io.StringIO()
    w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    return f.getvalue(), settings


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--solve', type=Path)
    parser.add_argument('--input', type=Path, default=HERE/'results')
    args = parser.parse_args()
    if args.solve:
        args.solve.mkdir()
        for j in range(1, 101):
            name = f'seed-{j:03d}.json'
            item = refine(read(args.input / name))
            (args.solve / name).write_text(json.dumps(item, allow_nan=False), encoding='utf8')
        table, stats = products(args.solve,args.input)
        (args.solve/'nested.csv').write_text(table,encoding='utf8')
        (args.solve/'nested.json').write_text(json.dumps(stats,allow_nan=False),encoding='utf8')
    else:
        if args.input!=HERE/'results': parser.error('--input requires --solve')
        table, stats = products(HERE / 'nested')
        for a, b in zip(csv.DictReader(io.StringIO(table)),
                        csv.DictReader((HERE / 'nested.csv').read_text('utf8').splitlines()), strict=True):
            for k in a:
                if a[k] != b[k]:
                    need(abs(float(a[k])-float(b[k])) < 2.e-5*max(1., abs(float(a[k]))), k)
        print(stats)
