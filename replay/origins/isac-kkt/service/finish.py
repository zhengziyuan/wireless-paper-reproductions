"""Scale the profile constraint by its *pattern* instead of subtracting two NMSEs.

Only retry channels with a missing directional check or a new feasible
submodel. Always keep the best earlier feasible rate to within 1e-8.
"""
import argparse
import csv
import io
import json
from pathlib import Path

import numpy as np
from constrained import ID, LABELS, CHECK, HERE, field, encode, physical, decode, need
from nested import read, Normalized, inputs, evaluate
from sides import directional


class Margin(Normalized):
    """Use s1+s2 - c ||s|| >= 0. Differentiate this expression directly."""
    def __init__(self, m, angle=.042, phase=1.):
        super().__init__(m, angle, phase)
        self.units[1:] = np.maximum(.025, self.m.base[2:])
        self.unit = self.units[1:].sum()
        w, theta = m.wref, m.phase
        f = field(m.x, 0, theta, np.zeros(6))[0][:, m.x.k:]
        s = (abs(f.conj().T @ w)**2).sum(axis=1)
        self.cutoff = float(s @ m.x.desired / np.linalg.norm(s))
        need(self.cutoff>0 and abs(self.cutoff**2/m.x.energy - 1 - m.base[1]) < 1.e-10,
             'profile constraint at reference')

    def at(self, x):
        if self.cache is not None and np.array_equal(x, self.cache):
            return self
        super().at(x)
        m = self.m
        w, theta, angle = m.decode(self.state)
        G, J = field(m.x, 0, theta, angle)[:2]
        F = G[:,m.x.k:]
        y = F.conj().T @ w
        s = np.sum(abs(y)**2, axis=1)
        norm = np.linalg.norm(s)
        need(norm > 1.e-12, 'positive total illumination')
        u = m.x.desired - self.cutoff * (s / norm)
        self.gaps[0] = (s @ u)/self.unit
        D = J[:,:,m.x.k:].conj().transpose(0,2,1) @ w
        C = 2*u[:,None]*y
        a = encode(F @ C)
        b = np.sum((D*C.conj()).real, axis=(1,2))
        v = self.state[:self.d]
        a = (a - (a @ v)*v) / np.linalg.norm(x[:self.d])
        self.jac[0] = np.r_[a,b] * self.scale / self.unit
        return self


def diagnostics(row):
    """Random central differences away from visibility gates."""
    out = []
    for j, m in enumerate(inputs(row)):
        solver = Margin(m)
        x = m.encode(*decode(row['data'][j]['solution'],4)) / solver.ratio
        x[:m.n] *= .92
        rng = np.random.default_rng([84735,row['seed'],j])
        x[m.s:] = x[m.s:]*.91 + .04*rng.standard_normal(len(m.upper))
        solver.at(x)
        grad = np.vstack((solver.gradient,solver.jac))
        for _ in range(8):
            v = rng.standard_normal(len(x))
            v /= np.linalg.norm(v)
            values = []
            for h in [2.e-6,-2.e-6]:
                solver.at(x + h*v)
                values.append(np.r_[solver.objective,solver.gaps])
            true = (values[0]-values[1])/4.e-6
            out.append(float(max(abs(grad@v-true)/np.maximum(abs(true),1.))))
    return out


def assess(m, state, label):
    r = evaluate(m,state,label)
    r['sector'] = directional(m,state)
    return r


def pick(pool):
    best = max(r['metrics'][0] for r in pool)
    return min((r for r in pool if r['metrics'][0] >= best - 1.e-8),
               key=lambda r:(r['sector']['norm']>CHECK, r['sector']['norm'],
                             r['kkt'], -r['metrics'][0]))


def solve(row):
    out = {k:row[k] for k in ('seed','baseline','reference')}
    out['data'] = []
    for j, m in enumerate(inputs(row)):
        label = ID[j]
        start = decode(row['data'][j]['solution'],4)
        source = assess(m,start,label)
        pool = [source]
        notes = []
        if j == 3:
            for k in (1,2):
                state = decode(out['data'][k]['solution'],4)
                pool.append(assess(m,state,label))
        for t,(angle,phase) in enumerate(((.042,1.),(.15,2.),(.018,.65),(.075,1.5))):
            r = pick(pool)
            if r['sector']['norm'] <= CHECK:
                break
            state = decode(r['solution'],4)
            if t in (1,3):
                rng = np.random.default_rng([39184,row['seed'],j,t])
                w,p,a = state
                step = (.065 if t==1 else .3)
                # Preserve unit modulus and stay in the same allowed angular box.
                a = np.clip(a+step*rng.standard_normal(6),-m.x.limits,m.x.limits)
                state = w,p*np.exp(1j*step*rng.standard_normal(len(p))),a
            solver = Margin(m,angle,phase)
            trial, info = solver.solve(state,label,720)
            info.update(start=r['metrics'][0],index=t)
            if trial is not None:
                z = assess(m,decode(trial['solution'],4),label)
                info.update(rate=z['metrics'][0],residual=z['sector']['norm'])
                pool.append(z)
            notes.append(info)
        choice = pick(pool)
        choice.update(attempts=notes)
        out['data'].append(choice)
    return out


def summary(folder,nested=HERE/'nested',raw=HERE/'results'):
    rows = []
    for seed in range(1,101):
        name = f'seed-{seed:03d}.json'
        initial = read(nested/name)
        second = read(raw/name)
        current = read(folder/name)
        need(initial['reference']==current['reference']==second['reference'] and
             initial['seed']==current['seed']==second['seed']==seed, 'same reference')
        vals = []
        for j,m in enumerate(inputs(initial)):
            final = current['data'][j]
            y = assess(m,decode(final['solution'],4),ID[j])
            start = assess(m,decode(initial['data'][j]['solution'],4),ID[j])
            a, b = final['sector'],y['sector']
            rate, neg, p, q = y['metrics']
            need(final['id']==ID[j] and np.max(abs(np.array(final['metrics'])-y['metrics']))<1.e-7,
                 'rate and power')
            for u,v in ((a['norm'],b['norm']),(y['kkt'],final['kkt'])):
                need(abs(u-v)<2.e-5 * max(1.,abs(u)), 'residual')
            vals.append(rate)
            attempts = final['attempts']
            original = start['metrics'][0]
            pool = [original]+[t['rate']for t in attempts if 'rate' in t]
            if j == 3:
                pool.extend(vals[1:3])
            need(abs(rate-max(pool))<=1.1e-8, 'feasible incumbent')
            need(min(p,q)>0 and p+q>1.e-14,'positive target returns')
            gaps = (np.array(y['metrics'][1:])-m.base[1:])/m.level
            rows.append(dict(seed=seed,policy=LABELS[j],rate=rate,nmse=-neg,power1=p,power2=q,
                    gain=rate-vals[0],gap=float(min(gaps)),base_rate=m.base[0],base_nmse=-m.base[1],
                    base_power1=m.base[2],base_power2=m.base[3],original=second['data'][j]['metrics'][0],
                    nested=original,old_norm=start['sector']['norm'],residual=y['kkt'],adjacent=b['norm'],
                    contacts=b['near'],sectors=b['count'],starts=len(attempts),
                    iterations=sum(z['iterations']for z in attempts),
                    evaluations=sum(z['evaluations']for z in attempts)))
        need(vals[3]>=max(vals[:3])-3.e-8, 'joint rate')
    table=io.StringIO()
    writer=csv.DictWriter(table,fieldnames=rows[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    report=[]
    for policy in LABELS:
        d=[t for t in rows if t['policy']==policy]
        diff=np.array([r['gain']for r in d])
        report.append(dict(policy=policy,mean=float(np.mean([r['rate']for r in d])),
            gain=float(diff.mean()),se=float(diff.std(ddof=1)/10),wins=int(sum(diff>1.e-6)),
            nested=sum(r['old_norm']<=CHECK for r in d),regular=sum(r['residual']<=CHECK for r in d),
            passed=sum(r['adjacent']<=CHECK for r in d),worst=max(r['adjacent']for r in d),
            slack=min(r['gap']for r in d),starts=sum(r['starts']for r in d),
            improved=sum(r['rate']>r['nested']+1.e-6 for r in d),evaluations=sum(r['evaluations'] for r in d)))
    return table.getvalue(),report


def chart(table, stats):
    """Plot the 300 paired comparisons using the selected feasible endpoints."""
    from service_report import scatter
    records=[dict(seed=int(r['seed']),mode=r['policy'],rate=float(r['rate']),
                  gain=float(r['gain']))for r in csv.DictReader(io.StringIO(table))]
    need(len(records)==400 and [r['mode']for r in records]==list(LABELS)*100,'complete rows')
    out=[]
    for item,name in zip(stats,LABELS,strict=True):
        group=[r for r in records if r['mode']==name]
        need(item['policy']==name and [r['seed']for r in group]==list(range(1,101)),'same channel')
        loss=sum(r['gain']< -1.e-6 for r in group)
        out.append(dict(mode=name,paired=item['gain'],se=item['se'],higher=item['wins'],lower=loss))
    return scatter(records,out,improved=True)


def audit(table, stats):
    prior=read(HERE/'margin.json')
    for a,b in zip(stats,prior,strict=True):
        need(set(a)==set(b),'all final statistics')
        for k in a:
            if a[k]!=b[k]:
                need(abs(float(a[k])-float(b[k]))<2.e-5*max(1.,abs(float(a[k]))),k)
    need(chart(table,stats)==(HERE/'margin.svg').read_text(encoding='utf8'),'final scatter plot')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--solve',type=Path)
    parser.add_argument('--nested',type=Path,default=HERE/'nested')
    parser.add_argument('--initial',type=Path,default=HERE/'results')
    args=parser.parse_args()
    if args.solve:
        args.solve.mkdir()
        for i in range(1,101):
            f = f'seed-{i:03d}.json'
            state=solve(read(args.nested/f))
            (args.solve/f).write_text(json.dumps(state,allow_nan=False),encoding='utf8')
        table,stats=summary(args.solve,args.nested,args.initial)
        (args.solve/'margin.csv').write_text(table,encoding='utf8')
        (args.solve/'margin.json').write_text(json.dumps(stats,allow_nan=False),encoding='utf8')
        (args.solve/'margin.svg').write_text(chart(table,stats),encoding='utf8')
    else:
        if args.nested!=HERE/'nested' or args.initial!=HERE/'results':
            parser.error('--nested and --initial require --solve')
        table,stats=summary(HERE/'margin')
        for a,b in zip(csv.DictReader(io.StringIO(table)),
                       csv.DictReader((HERE/'margin.csv').read_text('utf8').splitlines()), strict=True):
            for k in a:
                if a[k]!=b[k]:
                    need(abs(float(a[k])-float(b[k]))<2.e-5*max(1.,abs(float(a[k]))),k)
        audit(table,stats)
        print(stats)
