"""Collect paired QT batches, both shifted controls, and the underflow check."""
import argparse
import csv
import math
from pathlib import Path

import numpy as np

from selection import (HERE, PREVIOUS, N, U, CYCLES, PROPOSALS, NAMES, EXAMPLES,
                       STATS, COUNTS, EXTREMA, qt, replay_witness, need)
from rounding_tables import read, dump, csv_text, aligned, REFERENCE, interval
import rescale

EPS = 1.e-7
OLD = ('affine_strict','affine_domain')
ALL = (*OLD,*NAMES)
BUDGETS = (20,100)
# The first four schedules keep both share solvers and one QT endpoint.
# The remaining two examine the extra search enabled by additional QT paths.
POOLS = {
    'prior_three':('affine_domain','AO','Joint'),
    'strict_three':('strict','AO','Joint'),
    'domain_three':('domain','AO','Joint'),
    'scaled_three':('scaled','AO','Joint'),
    'direct_four':('domain','strict','AO','Joint'),
    'complete':('affine_domain','AO','Joint','strict','domain','affine_strict','scaled'),
}


def rows(path):
    with path.open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def number_rows(path):
    return [{k:float(v) for k,v in r.items()} for r in rows(path)]


def user_matrix(records, step):
    return np.array([[r[f'u{j}_{step}'] for j in range(1,U+1)] for r in records],float)


def flat(entry, key):
    row = {k:entry[k] for k in ('draw','minimum','initial','split','first_weak')}
    stats = entry[key]
    for k in COUNTS+EXTREMA:
        row[k] = stats[k]
    for n,point in zip(BUDGETS,stats['points'],strict=True):
        row.update({f'{k}{n}':point[k] for k in ('active','rate','other','chosen','eligible','invalid')})
        row.update({f'u{j}_{n}':x for j,x in enumerate(point['users'],1)})
    return row


def from_old():
    return {key:number_rows(PREVIOUS/f'{file}.csv') for key,file in zip(OLD,('legacy','domain'),strict=True)}


def check_tables(tables):
    ref = aligned(REFERENCE)
    applied = read(REFERENCE.with_name('users-11.json'))
    scores,users = {},{}
    initial = np.array([r['initial'] for r in tables['strict']])
    for name,q in tables.items():
        need(len(q)==N and [r['draw'] for r in q]==list(range(N)), 'draw IDs')
        need(max(abs(r['initial']-v) for r,v in zip(q,initial,strict=True))<1.e-7, 'common start')
        for n in BUDGETS:
            y = np.array([r[f'rate{n}'] for r in q])
            u = user_matrix(q,n)
            need(y.shape==(N,) and np.isfinite(y).all() and np.min(u)>=0 and
                 np.max(abs(u.sum(axis=1)-y)) < 1.e-9, 'checkpoint')
            scores[f'{name}{n}'] = y
            if n==100:
                users[name] = u
        if name not in NAMES:
            continue
        for r in q:
            need(r['minimum'] >= .001 - 1.e-9 and max(r[k] for k in
                 ('active_gap','passive_gap','root_error','power_error','shortfall'))<=1.e-7, 'certificate')
            need(0 <= r['split'] <= CYCLES and 0 <= r['first_weak'] <= CYCLES, 'breakpoints')
            need(0 <= r['empty'] <= CYCLES and 0 <= r['rounded_rejections'] <= r['eligible'] and
                 r['eligible']+r['invalid'] <= PROPOSALS*CYCLES, 'candidate counts')
            need(name!='domain' or r['drop']==0, 'domain monotonicity')
    for a,b in zip(tables['strict'],tables['domain'],strict=True):
        need((a['draw'],a['split'],a['first_weak'])==(b['draw'],b['split'],b['first_weak']), 'paths')
        if not a['split']:
            need(a==b, 'identical paths')
        for n in BUDGETS:
            if not a['split'] or n<a['split']:
                need(a[f'rate{n}']==b[f'rate{n}'] and a[f'chosen{n}']==b[f'chosen{n}'], 'shared prefix')
    for name,key in (('AO','Alternating'),('Joint','Joint')):
        scores[name+'100' if name=='AO' else name+'600'] = np.asarray(ref['raw'][key])
        users[name] = np.asarray(applied[key])
        need(np.max(abs(users[name].sum(axis=1)-ref['raw'][key]))<=3.51e-9,'stored rounding')
    need(abs(initial.mean()-ref['methods']['Alternating']['mean_path'][0])<1.e-7, 'initial rate')
    return scores,users,ref


def contrast(d):
    return dict(**interval(d),better=int(np.sum(d>EPS)),worse=int(np.sum(d< -EPS)),
                tied=int(np.sum(abs(d)<=EPS)))


def summarize(tables,audit):
    scores,users,ref = check_tables(tables)
    spans = []
    for n in BUDGETS:
        for k,m in [('domain','strict'),('strict','affine_strict'),('domain','affine_domain'),
                    ('affine_domain','affine_strict'),('domain','affine_strict'),
                    ('domain','scaled'),('scaled','strict'),('scaled','affine_strict')]:
            spans.append((f'{k}{n}',f'{m}{n}'))
    spans.extend((key,f'{k}100') for k in NAMES for key in ('AO100','Joint600'))
    changes = {f'{a}-{b}':contrast(scores[a]-scores[b]) for a,b in spans}
    first = np.array([r['split'] for r in tables['strict']],int)
    weak = np.array([r['first_weak'] for r in tables['strict']],int)
    work = int(N*CYCLES + (CYCLES-first[first>0]).sum())
    diag = {}
    for k in NAMES:
        q = tables[k]
        diag[k] = dict(counts={field:int(sum(r[field] for r in q)) for field in COUNTS},
                       peaks={field:max(float(r[field]) for r in q) for field in EXTREMA},
                       draws_with_rejection=sum(int(r['rejected']>0) for r in q),
                       draws_with_drop=sum(int(r['drop']>0) for r in q))
    # First draw attaining a material extreme. Earlier files are never modified.
    delta = scores['domain100']-scores['strict100']
    controls = [delta,-delta,*[np.array([r[k] for r in tables['strict']]) for k in ('largest_loss','worst_drop')]]
    extrema = dict()
    for label, values in zip(('gain','loss','largest_loss','worst_drop'),controls,strict=True):
        if values.max()>EPS:
            extrema[label]=int(np.argmax(values))
    summary = dict(n=N,cycles=CYCLES,proposals=PROPOSALS,threshold=EPS,
          description=ref['description'],initial=interval(np.array([r['initial'] for r in tables['strict']])),
          split=int(sum(first>0)),split_by20=int(sum((first>0)&(first<=20))),
          weak=int(sum(weak>0)),weak_by20=int(sum((weak>0)&(weak<=20))),
          solved=work,sampled=PROPOSALS*work,stats=diag,
          underflow=rescale.audit(tables['strict'],tables['scaled'],audit),
          methods={key:interval(v) for key,v in scores.items()}, contrasts=changes,
          extrema=extrema, witness_ids=sorted(set(EXAMPLES)|set(extrema.values())))
    paired = []
    for j in range(N):
        line = dict(draw=j,split=int(first[j]),first_weak=int(weak[j]))
        line.update({k:float(v[j]) for k,v in scores.items()})
        for n in BUDGETS:
            line[f'change{n}'] = line[f'domain{n}']-line[f'strict{n}']
        paired.append(line)
    selection,service = portfolios(scores,users)
    return summary,paired,selection,service


def portfolios(scores, users):
    names = (*ALL,'scaled','AO','Joint')
    old = rows(PREVIOUS/'portfolio.csv')
    y = {k:scores[k+('600' if k=='Joint' else '100')] for k in names}
    out = [dict(draw=i) for i in range(N)]
    picked = {}
    for key,pool in POOLS.items():
        v = np.stack([y[k] for k in pool],axis=1)
        best = v.argmax(axis=1)
        idx = np.arange(N)
        score = v[idx,best]
        actual = np.stack([users[k] for k in pool],axis=1)[idx,best]
        near = score[:,None]-v <= EPS
        marked = (actual < EPS).sum(axis=1)
        if key=='prior_three':
            need(all(int(r['draw'])==i and float(r['rate'])==score[i] and int(r['silent'])==marked[i]
                     for i,r in enumerate(old)), 'saved search')
        picked[key] = dict(order=list(pool),
                           wins={k:int(np.sum(best==c)) for c,k in enumerate(pool)},
                           near_ties=int(np.sum(near.sum(axis=1)>1)), selected=interval(score),
                           silent=interval(marked/U),silent_pairs=int(sum(marked)),
                           any_silent=int(np.sum(marked>0)),mean_user=actual.mean(axis=0).tolist(),
                           minus_joint=contrast(score-y['Joint']))
        for i,row in enumerate(out):
            row[key+'_choice'] = pool[best[i]]
            row[key+'_rate'] = float(score[i])
            row[key+'_silent'] = int(marked[i])
            row[key+'_near'] = int(near[i].sum())
            if key=='complete':
                row.update({f'u{j}':float(value) for j,value in enumerate(actual[i],1)})
    stats = {}
    for k in names:
        marked = (users[k]<EPS).sum(axis=1)
        stats[k] = dict(rate=interval(y[k]),silent=interval(marked/U),silent_pairs=int(sum(marked)))
    for k in POOLS:
        for oldkey in ('prior_three','strict_three','domain_three','direct_four'):
            if k==oldkey:
                continue
            d = np.array([r[k+'_rate']-r[oldkey+'_rate'] for r in out])
            picked[k]['minus_'+oldkey] = contrast(d)
            if k=='complete':
                need(d.min()>=0., 'added candidates')
    return out,dict(baselines=stats,pools=picked)


def trajectories(history):
    need(history.shape==(2,CYCLES,len(STATS)) and np.isfinite(history).all(), 'path tensor')
    result = []
    for k,measurements in zip(NAMES,history,strict=True):
        for i,vector in enumerate(measurements,1):
            row = dict(method=k,step=i)
            for name,x in zip(STATS,vector,strict=True):
                row[name] = float(x)/N if name in ('active','rate','gain') else int(x)
            result.append(row)
    return result


def old_replay():
    with qt.limits(qt.POWER,qt.THRESHOLD):
        arrays,_,_ = qt.inputs()
        return [v for draw in (0,973) for v in replay_witness(arrays,draw)]


def export(paths,scaled):
    table = {}
    witnesses = {}
    history = np.zeros((2,CYCLES,len(STATS)))
    ref = aligned(REFERENCE)
    for path in paths:
        p = read(path)
        need(not p['pilot'] and p['meta']==ref['description'] and
             p['admission']['admitted']==N and not p['admission']['excluded'], 'physical setting')
        need(list(range(p['first'],p['stop']))==[r['draw'] for r in p['entries']], 'ID block')
        for row in p['entries']:
            j = row['draw']
            need(j not in table, 'duplicate draw')
            table[j] = row
        witnesses.update({z['draw']:z for z in p['witnesses']})
        history += p['history']
    need(sorted(table)==list(range(N)), 'coverage')
    data = {k:[flat(table[j],k) for j in range(N)] for k in NAMES}
    extra=read(scaled)
    new,files=rescale.artifacts(extra,data['strict'])
    stats,pairs,picks,service = summarize({**from_old(),**data,'scaled':new},extra['records'])
    files.update({f'{k}.csv':csv_text(v) for k,v in data.items()})
    files.update({'statistics.json':dump(stats),'paired.csv':csv_text(pairs),
                  'portfolio.csv':csv_text(picks),'portfolio.json':dump(service),
                  'precedent.csv':csv_text(old_replay()),'trajectory.csv':csv_text(trajectories(history))})
    for j in stats['witness_ids']:
        files[f'witness-{j:04}.json'] = dump(witnesses[j])
    need(all(len(t.encode('utf8'))<890000 for t in files.values()), 'file size')
    return files


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('inputs',type=Path,nargs='+')
    cli.add_argument('--folder',type=Path,required=True)
    cli.add_argument('--scaled',type=Path,required=True)
    a = cli.parse_args()
    files = export(a.inputs,a.scaled)
    a.folder.mkdir(parents=True,exist_ok=False)
    for name,text in files.items():
        (a.folder/name).write_bytes(text.encode('utf8'))
