"""Repeated local solves after useful transfers, with the model held fixed.

Start from the supplemental receiving-side table. A transferred design can
have high utility at its destination and still have a large local gradient.
Resolve such cases in synchronized rounds. Never transfer between samples.
"""
from collections import Counter,defaultdict
from pathlib import Path
import sys
import argparse
import math

BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent))
from scope import (HERE,ROOT,np,read,write,groups,source,diagnostics,load,layout,
                   need,near,DIST,screen,coordinates,CHANGE,TOL)
from retune import solve,pivots
from review_reception import (COLUMNS,NAMES,verify_pair,csv_text,rays)
from transfer import (pool,prep,evaluate,measures,rescore,KEYS,MATERIAL)
from report_receive import blocks,passes,tab,support

MAX_ROUNDS=12
LIMIT=1.e-7
BATCH=40


def key(r):
    return int(r['id']),int(r['seed'])


def first_offer(r):
    return (r['kind']!='receiving'or int(r['origin'])!=int(r['id']))and not passes(r)['clear']


def folder(root,k):
    return root/('round-%02d'%k)


def shortlist(k,root=BASE,initial=HERE):
    if k==1:
        chosen=blocks(initial/'exchange','changed')
        selected=[r for r in chosen if first_offer(r)]
        need(len(selected)==593,'unresolved incoming transfers and additional designs')
    else:
        chosen=tab(folder(root,k-1)/'updates.csv')
        selected=[r for r in chosen if r['id']!=r['origin']and not passes(r)['clear']]
    need([key(r)for r in selected]==sorted(set(key(r)for r in selected)),'unique destination')
    return selected


def trials(path):
    parts=sorted(path.glob('trial-*.json'))
    need(parts==[path/f'trial-{i:03d}.json'for i in range(len(parts))],'trial order')
    return [r for f in parts for r in read(f)]


def original(k,root=BASE,initial=HERE):
    if k==1:
        return pool(initial)
    return [('round',r)for r in trials(folder(root,k-1))]


def recover(r,prior):
    sector,raw=prior[int(r['label'])]
    i,seed=key(r)
    origin=int(r['origin'])
    ps=layout()[0]
    need(origin==raw['id'] and seed==raw['seed'] and sector==r['kind']
         and ps[i].contains(ps[origin]),'source controls')
    x,(w,t,a)=prep(raw)if sector=='extra'else load(raw)
    scale=ps[i].power/ps[origin].power
    near(scale,float(r['scale']),1.e-13)
    audit=dict(r,source=str(origin))
    for name,_ in DIST:
        audit[name+'_best']=r[name]
    spec=dict(id=i,seed=seed,source=origin,why=screen(audit),
              state=coordinates((w*np.sqrt(scale),t,a)))
    need(spec['why']!='skip','receiving-side trigger')
    return spec,audit


def solve_interval(k,first,stop,root=BASE):
    incoming=shortlist(k,root)
    need(0<=first<stop<=len(incoming),'requested solve interval')
    prior=original(k,root)
    return [solve(recover(r,prior)[0])for r in incoming[first:stop]]


def ranks(k,root=BASE):
    """Reconstruct current per-draw statistics without storing duplicate originals."""
    grid=[source(i)for i in range(390)]
    steps=[blocks(HERE/'exchange','changed')]
    steps.extend(tab(folder(root,j)/'updates.csv')for j in range(1,k))
    for changes in steps:
        for r in changes:
            i,q=key(r)
            old=grid[i][q-1]
            near(float(old['utility'])+float(r['change_utility']),float(r['utility']))
            need(float(r['change_utility'])>=-1.e-8,'no material decrease')
            grid[i][q-1]=r
    return grid


def winner(base,options,destination):
    """Keep a checked local refinement on a numerical tie.

    A foreign replacement must improve upon both local and incumbent
    by more than LIMIT. Source IDs and the tie band are deterministic.
    """
    local=[r for r in options if r[1]['id']==destination]
    need(len(local)<=1,'single local refinement')
    home=local[0] if local else None
    if home:
        need(home[0]>=base-1.e-8,'same-point optimization')
    top=max(options,key=lambda o:o[0],default=None)
    if top and top[0]>max(base,home[0] if home else base)+LIMIT:
        return top
    return home


def exchange(k,solved=None,root=BASE,deep=True):
    incoming=shortlist(k,root)
    need(incoming and 1<=k<=MAX_ROUNDS,'nonempty round')
    prior=original(k,root)
    if solved is None:
        solved=trials(folder(root,k))
    work=Counter();local=[];bank=[]
    for j,(r,q)in enumerate(zip(incoming,solved,strict=True)):
        specimen,check=recover(r,prior)
        row,_=verify_pair(j,specimen,q,check,deep)
        local.append(row)
        for field in ('starts','steps','trials','cap','extra'):
            work[field]+=row[field]
        work['local_clear']+=row['after_clear']
        work['local_material']+=int(row['change_utility']>MATERIAL)
        bank.append(measures(j,'round',q))
    grid=ranks(k,root)
    updated=[];contacts=[]
    # All proposals see the same base snapshot before any promotions.
    for i,old in enumerate(grid):
        choices,counts=evaluate(i,old,bank)
        for v in counts:work.update(v)
        for seed,a in enumerate(old,1):
            choice=winner(float(a['utility']),choices[seed],i)
            if choice is None:
                continue
            value,q,scale=choice
            x,state=rescore(i,q,scale,bank)
            d=diagnostics(x,state)
            near(d['utility'],value,1.e-8)
            _,probes=pivots(x,state,d)
            delta={'change_'+t:d[t]-float(a[t])for t in KEYS}
            foreign=i!=q['id']
            need(delta['change_utility']>=-1.e-8 and (not foreign or delta['change_utility']>LIMIT-1.e-9),
                 'promotion criterion')
            row=dict(id=i,seed=seed,label=q['label'],kind='round',origin=q['id'],scale=scale,
                     **{name:d[name]for name in COLUMNS},**probes,**delta)
            work['material_winners']+=int(delta['change_utility']>MATERIAL)
            work['foreign']+=int(foreign)
            work['pending']+=int(foreign and not passes(row)['clear'])
            work['local_kept']+=int(not foreign)
            updated.append(row)
            contacts.extend(rays(len(updated),row,x,state[2]))
            grid[i][seed-1]=row
    remaining=sum(1 for group in grid for r in group if not passes(r)['clear'])
    tell=dict(round=k,scheduled=len(incoming),selected=len(updated),remaining=remaining,
              next=int(work['pending']),work=dict(work),checks=support(grid))
    need(updated,'expected at least one accepted refinement')
    return {'updates.csv':csv_text(updated),'probes.csv':csv_text(local),'contacts.csv':csv_text(contacts,NAMES),
            'statistics.json':tell}

def write_step(data,path):
    for k,v in data.items():
        if k.endswith('.json'):
            write(path/k,v)
        else:
            with (path/k).open('xb')as f:f.write(v.encode('utf8'))


def perform(root,max_rounds):
    for k in range(1,max_rounds+1):
        jobs=shortlist(k,root)
        if not jobs:
            break
        path=folder(root,k)
        path.mkdir(parents=True)
        for j,part in groups(jobs):
            first=j*BATCH
            out=solve_interval(k,first,first+len(part),root)
            write(path/f'trial-{j:03d}.json',out)
        data=exchange(k,root=root)
        write_step(data,path)
        print(data['statistics.json'],flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('target',type=Path)
    ap.add_argument('--rounds',type=int,default=MAX_ROUNDS)
    args=ap.parse_args()
    need(1<=args.rounds<=MAX_ROUNDS,'round budget')
    perform(args.target,args.rounds)

