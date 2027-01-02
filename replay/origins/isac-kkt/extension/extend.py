"""Supplementary search from published smooth local ISAC misses.

All budgets here are additional. This program does not modify the primary
coupled-Newton runs, the subsequent candidate selection, or any figure.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import time
import numpy as np
from gather import (PARENT, HERE, states, read, prep, physical, verify_initial, write,
                    buckets, coordinates, need, TOL, GRAZING)
from direction import worst, derivatives, redirects, additional, refine, TIE, enter_cell
from overlap import ACTIVE
from newton_phase import search
from precision import utility as accurate

N_TURNS = 5
TRIAL_CAP = 72
BUDGET_CAP = 105
PILOT = ((30,36),(32,39),(44,60),(72,67),(90,100),(98,82),(108,68),(126,36),
         (151,52),(158,76),(176,60),(309,79),(344,35),(348,68),(355,23),
         (360,58),(370,9),(384,86),(388,72))


def brief(d):
    return dict(utility=d['utility'],overlap=d['overlap'],rate=d['rate'],
                nmse=d['nmse'],residual=worst(d),minimum_cosine=d['minimum_cosine'])


def solve(row):
    x,initial = prep(row)
    before = physical(x,initial)
    need(worst(before)>TOL and before['minimum_cosine']>GRAZING,'initial eligibility')
    work = dict(models=0,trials=0,screened=0,level_checks=0,trust_steps=0,trust_trials=0)
    proposed,local,root = refine(x,initial,work)
    tried = []
    candidates = [('original',initial,before),('correction',proposed,local)]
    weak = before['overlap'] < ACTIVE
    menu = redirects(x,initial,work,2) if weak or not x.b else []
    if weak or not x.b:
        menu.extend(additional(x,initial,menu,work,N_TURNS-len(menu)))
    queue = [('redirect',v,TRIAL_CAP) for v in menu]
    if row['reason']=='budget' and not weak and worst(local)>TOL:
        queue.append(('continue',proposed,BUDGET_CAP))
    for index,(kind,start,cap) in enumerate(queue):
        label = kind+str(index+1)
        point,flow = search(x,start,cap)
        metrics = physical(x,point)
        work['trust_steps'] += flow['steps']
        work['trust_trials'] += flow['trials']
        event = dict(label=label,cap=cap,steps=flow['steps'],trials=flow['trials'],
                     reason=flow['reason'],start=flow['before'],end=brief(metrics))
        if metrics['minimum_cosine']<=GRAZING:
            legal = enter_cell(x,point)
            if legal is not None:
                point,move = legal
                metrics = physical(x,point)
                event.update(clearance_move=move,clear=brief(metrics))
        if metrics['minimum_cosine']>GRAZING and metrics['utility']>=before['utility']-TIE:
            candidates.append((label,point,metrics))
            if worst(metrics)>TOL:
                better,values,report = refine(x,point,work)
                candidates.append((label+'_correction',better,values))
                event.update(correction=report,final=brief(values))
        tried.append(event)
    # Near equality can appear with either sign in binary64. Prefer the
    # smaller residual only if a normalized higher-precision check improves.
    eligible = [c for c in candidates if c[2]['utility']>=before['utility']-TIE and
                c[2]['minimum_cosine']>GRAZING]
    peak = max(c[2]['utility'] for c in eligible)
    order = sorted(eligible,key=lambda c:(peak-c[2]['utility']>TIE,
        -c[2]['utility'] if peak-c[2]['utility']>TIE else worst(c[2])))
    precision = []
    reference = None
    for label,point,after in order:
        if label=='original':
            break
        if after['utility']-before['utility']>TIE:
            break
        if reference is None:
            reference = accurate(x,initial)
            need(abs(float(reference)-before['utility'])<1.e-8,'decimal reference')
        final = accurate(x,point)
        need(abs(float(final)-after['utility'])<1.e-8,'decimal candidate')
        gain = float(final-reference)
        precision.append([label,gain])
        if gain>0.:
            break
    need(after['utility']>=before['utility']-TIE and after['minimum_cosine']>GRAZING,
         'admitted extension')
    return dict(id=row['id'],seed=row['seed'],config=row['config'],group=row['group'],
        state=coordinates(point), before=brief(before), after=brief(after),
        chosen=label, work=work, correction=root, turns=tried, precision=precision)


def summarize(rows):
    return dict(count=len(rows),passed=sum(worst_entry['after']['residual']<=TOL for worst_entry in rows),
                retained=sum(q['chosen']=='original' for q in rows),
                steps=sum(q['work']['trust_steps']+q['work']['models'] for q in rows),
                reasons=dict(Counter(q['chosen'] for q in rows)),
                change=sum(q['after']['utility']-q['before']['utility']>1.e-7 for q in rows))


def pilot(initial):
    chosen = {(r['id'],r['seed']):r for r in initial}
    result = []
    short = []
    for key in PILOT:
        begin = time.monotonic()
        row = chosen[key]
        a = solve(row)
        from review import paired
        check = paired(row,a)
        result.append(a)
        x,state = prep(a)
        _,_,_,fit,gradient = derivatives(x,state)
        short.append(dict(id=key[0],seed=key[1],group=row['group'],duration=time.monotonic()-begin,
            before=a['before'],after=a['after'],picked=a['chosen'],verification=gradient,
            checks={k:v for k,v in check.items() if k.endswith('_error')},linear=fit,work=a['work'],extra=a['precision'],tried=[r['end'] for r in a['turns']]))
    return dict(cases=short,stats=summarize(result))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=HERE,help='published or freshly gathered starts')
    parser.add_argument('--source',type=Path,default=PARENT,help='local run-*.json folder for a fresh bank')
    parser.add_argument('--out',type=Path,required=True,help='new directory for the full continuation')
    opt=parser.parse_args()
    initial = states(opt.input)
    scope = verify_initial(initial,opt.source)
    need(scope==read(opt.input/'scope.json'),'initial scope')
    opt.out.mkdir(parents=True)
    write(opt.out/'scope.json',scope)
    for j,part in enumerate(buckets(initial)):
        write(opt.out/'states'/f'before-{j:02d}.json',part)
        results = [solve(row) for row in part]
        write(opt.out/'states'/f'after-{j:02d}.json',results)
        print(j,summarize(results),flush=True)


if __name__=='__main__':
    main()
