"""Reconstruct all eligibility tests, extend selected commands and keep both budgets."""
import argparse
import json
from pathlib import Path

import numpy as np

from branch_checks import (HERE, BRIDGE, SPANS, CASES, CHALLENGES, DRAWS, TOL, EPS, CAP,
    RADIUS_STEPS, scene, controls, vector, need, checked, branch, one, current, put,
    envelope, encode)
from intervene import equalize, extend, ROUNDS, TRUSTS, TIE

INPUTS = ('states','restart')
KEYS = ('ordinary','side','minimum','small','large','utility','rate','nmse','overlap')
EXPENSE = ('steps','trials','calls','capped','stalled','ties','examined','crossing',
           'rejected','level','rounds')


def file_name(span):
    return 'updates-%02d-%02d.json'%span


def section(root,span):
    for case in CASES[slice(*span)]:
        for band,folder in enumerate(INPUTS):
            if band and case not in CHALLENGES:
                continue
            z = json.loads((root/folder/case.file).read_bytes())
            need(z['number']==case.number and z['case']==case.title and z['seeds']==list(DRAWS)
                 and z['setup']==case.point.vector(),'physical setup and draw index')
            state = controls(z)
            x = scene(case)
            q = evaluate(case,x,state,z['trust'])
            end = z['terminal' if band else 'end']
            for key,values in end.items():
                need(np.max(abs(q[key]-values)/(1.+abs(q[key])))<1.e-7,'initial result '+key)
            need(max(z['trust']['steps'])<=(RADIUS_STEPS if band else CAP),'original cap')
            yield case,band,x,state,q,z['trust']


def evaluate(case,x,state,saved=None):
    actual = checked(case,state)
    q = branch(x,state,saved)
    for k in ('rate','nmse','utility','overlap'):
        need(np.max(abs(q[k]-actual[k])/(1.+abs(q[k])))<1.e-7,'independent '+k)
    return q


def package(x,state):
    w,p,r = state
    return dict(w=vector(w),phase=vector(p),euler=r.tolist(),**current(x,state))


def unpack(record):
    return one(controls({k:[record[k]] for k in ('w','phase','euler')}),0)


def summary(values):
    return {key:int(values.get(key,0)) for key in EXPENSE}


def prices(x,state):
    a = envelope(x,state,False)[0]
    b = envelope(x,state,True)[0]
    return dict(without=a['linear'],with_floor=b['linear'],charge=b['slack'],price=b['floor_price'])


def solve_case(case,band,x,i,state,initial,t):
    """One row, selected entirely from its original diagnostic."""
    before = current(x,state)
    need(not before['passed'] and abs(before['utility']-initial['utility'][i])<1.e-7,
         'eligible scalar state')
    used = int(t['steps'][i])
    if band:
        middle,budget = equalize(x,state,used)
    else:
        middle,budget = state,dict(selected='unchanged',available=0)
    matched = package(x,middle)
    if matched['passed']:
        final,extra = middle,dict(route=[])
    else:
        final,extra = extend(x,middle)
    rescue = package(x,final)
    need(matched['utility']>=before['utility']-TIE and
         rescue['utility']>=matched['utility']-TIE,'stage values')
    return dict(id=case.number,family=band,draw=int(i)+1,used=used,initial=before,
                matched=matched,rescue=rescue,first_limit=summary(budget),
                chosen=budget['selected'],extra=summary(extra),route='/'.join(extra['route']),
                first_price=prices(x,state),last_price=prices(x,final))


def budget_check(event,initial):
    band = event['family']
    a,b = event['first_limit'],event['extra']
    need(all(isinstance(it[k],int) and it[k]>=0 for it in (a,b) for k in EXPENSE),
         'nonnegative counts')
    need(event['used']<= (RADIUS_STEPS if band else CAP)
         and a['steps']+event['used']<=CAP and a['calls']==band,'matched trust limits')
    need(b['rounds']<=ROUNDS and b['calls']<=TRUSTS*b['rounds']
         and b['steps']<=CAP*b['calls'],'supplementary calls')
    need(b['rounds']==0 if event['matched']['passed'] else b['rounds']>0,'rescue gate')
    for stop,candidate in ((not band,event['matched']),
                           (event['matched']['passed'],event['rescue'])):
        if stop:
            old = initial if candidate is event['matched'] else unpack(event['matched'])
            need(all(np.array_equal(u,v) for u,v in zip(old,unpack(candidate),strict=True)),
                 'unauthorized change')


def restore(case,band,x,state,start,t,events):
    """Apply only the selected sparse changes and independently score all draws."""
    middle = tuple(a.copy()for a in state)
    final = tuple(a.copy()for a in state)
    expected = 1+np.flatnonzero(~start['passed'])
    need(np.array_equal([e['draw'] for e in events],expected),'complete selection')
    for e in events:
        i = e['draw']-1
        need(e['id']==case.number and e['family']==band and e['used']==t['steps'][i],
             'selected case identity')
        budget_check(e,one(state,i))
        put(middle,i,unpack(e['matched']))
        put(final,i,unpack(e['rescue']))
    # All rows in both budgets are re-evaluated, including untouched cases.
    matched = evaluate(case,x,middle)
    rescue = evaluate(case,x,final)
    for q,key in ((start,'initial'),(matched,'matched'),(rescue,'rescue')):
        for e in events:
            i = e['draw']-1
            for k in KEYS:
                need(abs(q[k][i]-e[key][k])<1.e-7*(1.+abs(q[k][i])),'recorded '+k)
            need(bool(q['passed'][i])==e[key]['passed'] and q['visible'][i]==e[key]['visible'],
                 'branch decision')
    for better,base in ((matched,start),(rescue,matched)):
        need(np.min(better['utility']-base['utility'])>=-TIE,'retained values')
    return matched,rescue


def solve(root,span):
    records = []
    counts = [0,0,0,0,0,0]
    for c,band,x,state,start,t in section(root,span):
        changes = []
        for j in np.flatnonzero(~start['passed']):
            y = x.subset(np.array([j]))
            changes.append(solve_case(c,band,y,j,one(state,j),start,t))
        m,f = restore(c,band,x,state,start,t,changes)
        for i,q in enumerate((start,m,f)):
            counts[3*band+i] += int((~q['passed']).sum())
        records.extend(changes)
    report = dict(range=list(span),requests=len(records),cold_misses=counts[:3],
                  restart_misses=counts[3:],additional_steps=sum(r['extra']['steps']for r in records),
                  matched_steps=sum(r['first_limit']['steps'] for r in records))
    return records,report


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('out',type=Path,help='new destination for sparse changes')
    cli.add_argument('--root',type=Path,default=BRIDGE,help='folder with states/ and restart/')
    cli.add_argument('--parts',type=int,nargs='+',default=range(len(SPANS)),choices=range(len(SPANS)))
    a = cli.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    for i in a.parts:
        span = SPANS[i]
        out = a.out/file_name(span)
        need(not out.exists(),'use new output names')
        items,work = solve(a.root,span)
        with out.open('xb') as stream:
            stream.write(encode(items).encode('ascii'))
        print(work)


if __name__=='__main__':
    main()
