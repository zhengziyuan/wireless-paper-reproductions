"""Read back the common restart experiment, regenerating its candidate choices."""
import argparse
import csv
from io import StringIO
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from bridge_model import Case, HERE, NAMES, controls, need, scene, DRAWS
from bridge_results import (stats,table,minus,average,control,nested,probes,replay_side,EPS,TOL)
from bridge_restart import CHALLENGES, before, checked, select, STEPS, RADIUS_STEPS


def inspect(root,replay=True):
    rows,details = [],[]
    book = {}
    initial = before(root)
    for c in CHALLENGES:
        z = json.loads((root/'restart'/c.file).read_bytes())
        need(z['number']==c.number and z['case']==c.title and z['seeds']==list(DRAWS),'restart index')
        menu = z['menu']
        x = scene(c)
        if replay:
            _,_,again = select(c,initial)
            for key in ('candidates','admissible','winner','rule','donor'):
                need(menu[key]==again[key],'screening choice '+key)
            for key in ('initial','seeded'):
                need(np.max(abs(np.subtract(menu[key],again[key])))<1.e-8,'screening score')
        state = controls(z)
        final = checked(c,state)
        raw = checked(c,initial[c])
        scored = x.diagnostics(*state)
        w,p,r = state
        for k,v in z['terminal'].items():
            need(np.max(abs(scored[k]-v)/(1.+abs(scored[k])))<1.e-7,'full local score')
        gap = minus(final,raw)
        U = final['utility']
        seed = np.array(menu['seeded'])
        start = np.array(menu['initial'])
        after = np.array(z['joint'])
        need(max(z['refine_steps'])<=STEPS and max(z['trust']['steps'])<=RADIUS_STEPS,
             'restart budget')
        need(abs(U-scored['utility']).max()<1.e-7 and abs(start-raw['utility']).max()<1.e-7 and
             min(np.min(seed-start),np.min(after-seed),np.min(U-after))>=-1.e-7,
             'restart stages')
        e,t = z['terminal'],z['trust']
        ordinary = np.maximum.reduce([e['precoder'],e['phases'],e['rotation']])
        side = replay_side(x,state,scored,t)
        check = probes(x,w,p,r,scored['utility'])
        test = np.maximum(check['small'],check['large'])
        side_ok = (side<=TOL)&(test<=EPS)
        reasons = np.array(t['reason'])
        for j in range(100):
            details.append(dict(case=c.number,draw=j+1,choice=menu['winner'][j],
                source=menu['donor'][j],rule=menu['rule'][j],cold=start[j],seeded=seed[j],
                joint=after[j],final=U[j],gain=U[j]-start[j],ordinary=ordinary[j],side=side[j],
                small=check['small'][j],large=check['large'][j],outcome=reasons[j]))
        gains = stats(c.b,c.scheme,c.sign,'restart',gap)
        rules = menu['rule']
        rows.append(dict(case=c.number,b=c.b,scheme=c.scheme,sign=c.sign,mirror=int(c.mirror),
            candidates=menu['candidates'],same=rules.count('incumbent'),
            copied=rules.count('copy'),aligned=rules.count('align'),
            new_beam=rules.count('align-beam'),targeted=rules.count('targeted'),
            cold=start.mean(),seed=seed.mean(),joint=after.mean(),final=U.mean(),
            gain=gains['mean'],gain_se=gains['se'],improved=gains['up'],
            max_gain=gap['utility'].max(),residual=sum(ordinary<=TOL),
            side_and_probe=sum(side_ok),probe=sum(test>EPS),probe_max=test.max(),
            cap=sum(reasons=='budget'),stalled=sum(reasons=='no_progress'),
            refine_steps=sum(z['refine_steps']),steps=sum(t['steps'])))
        book[c] = SimpleNamespace(m=final,initial=raw)
    return rows,book,details


def report(root):
    rows,results,details = inspect(root)
    cold = {c:SimpleNamespace(m=a.initial) for c,a in results.items()}
    pairs = []
    for b in (2,0):
        for name in NAMES[:4]:
            n = [r['candidates'] for r in rows if r['b']==b and r['scheme']==name]
            need(len(set(n))==1,'equal additional screening')
            for dataset,label in ((cold,'cold'),(results,'restart')):
                main = []
                pooled = []
                for flip in (False,True):
                    source,dest = [control(dataset,b,name,t,flip).m for t in ('H','T')]
                    main.append(minus(dest,source))
                    pooled.append(minus(nested(dataset,b,name,'T',flip),nested(dataset,b,name,'H',flip)))
                for title,q in (('',main[0]),('_antithetic',average(*main)),
                                ('_nested',pooled[0]),('_nested_antithetic',average(*pooled))):
                    pairs.append(stats(b,name,'H-T',label+title,q))
    return {'restart.csv':table(rows),'restart-pairs.csv':table(pairs),
            'restart-tests.csv':table(details)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=HERE)
    p.add_argument('--out',type=Path)
    args = p.parse_args()
    out = report(args.root)
    if args.out:
        args.out.mkdir(parents=True)
    for f,s in out.items():
        if args.out:
            with (args.out/f).open('xb') as fd:
                fd.write(s.encode('utf8'))
        else:
            a,b = csv.reader(StringIO(s)),csv.reader(StringIO((args.root/f).read_text(encoding='utf8')))
            for left,right in zip(a,b,strict=True):
                for x,y in zip(left,right,strict=True):
                    if x!=y:
                        need(np.isclose(float(x),float(y),rtol=2.e-7,atol=2.e-8),'restart table')
    print('Replayed',len(CHALLENGES),'restart configurations.')


if __name__=='__main__':
    main()
