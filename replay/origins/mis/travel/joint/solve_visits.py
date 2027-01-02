"""Jointly design two sets of shared phases and an ordered, bounded route.

Every budget includes the selected mobile phases, a transparent slider
above the fixed array and the preceding budget's feasible control.
No comparison to the static bound is used to generate the search.
"""
import argparse
from pathlib import Path
import json
from collections import Counter
import numpy as np
from visit_model import (Visit,need,read,unique,HERE,precondition,improve,
                         refine,stationarity,length)
from schedule import hard,soft
from starts import pool,screen
from neighborhood import check,challenger

STAGES=(1,2,4)


def grade(v,x,r):
    v.lock(r)
    return float(v.choose(x)[0].min())


def optimize_route(v,x,r,cost,stages=(.07,.009,.0012,.00015)):
    """Optimize a smooth minimum for the given feasible route."""
    v.lock(r)
    y,track=precondition(v,x,stages,cap=36)
    cost['smooth_calls']+=sum(int(h['calls']) for h in track)
    cost['smooth_steps']+=sum(int(h['steps']) for h in track)
    cost['fits']+=1
    return grade(v,y,r),y,r


def candidates(v,stage,carry,cost):
    budget=v.trip*STAGES[stage]
    trials=pool(v,stage,carry)
    cost['starts']=len(trials)
    cost['screen_states']=len(trials)*36
    scored=screen(v,trials)
    # Include every original feasible control before comparing fitted
    # phases. The fixed reference realizes the same performance at any stop.
    candidates=[]
    fixed_seen=False
    for name,x,r in trials:
        if name in ('input','transfer') or (name=='fixed' and not fixed_seen):
            fixed_seen|=(name=='fixed')
            candidates.append((grade(v,x,r),x,r,name))
    incumbent=max(candidates,key=lambda t:t[0])
    # Advance four distinct schedules. Include at least one geometry-based
    # start if hard and smooth projections happen to have many close ties.
    elite=[]
    used=set()
    for value,tag,x,r in scored:
        if tuple(r) in used:
            continue
        used.add(tuple(r))
        elite.append((value,x,r,tag))
        if len(elite)==4:
            break
    if not any(z[-1] in ('fixed','chirp','aligned','random') for z in elite):
        score,tag,x,r=next(vv for vv in scored if vv[1] in ('fixed','chirp','aligned','random'))
        elite[-1]=(score,x,r,tag)
    for _,x,r,label in elite:
        candidates.append((*optimize_route(v,x,r,cost),'fit-'+label))
    best=max(candidates,key=lambda t:t[0])
    # Try route changes even when they do not immediately improve the hard
    # minimum. Thermal path changes are scored by the physical minimum.
    after=best[0]
    for tau in (.06,.012):
        value,x,r,origin=best
        table=v.table(x)
        floor,exact=hard(table,budget)
        _,route=soft(table,budget,tau,floor)
        cost['retime']+=1
        for proposed,label in ((exact,'hard'),(route,'soft')):
            if np.array_equal(r,proposed):
                continue
            z=(*optimize_route(v,x,proposed,cost,(tau,.002,.0001)),label+'-'+origin)
            if z[0]>best[0]:
                best=z
            if np.array_equal(exact,route):
                break
    return best,dict(incumbent=incumbent[0],screen=scored[0][0],fit=after,
                     initial=best[0],source=best[3])


def settle(v,x,r,cost):
    """Tangent and curvature steps, with the complete unsmoothed power."""
    v.lock(r)
    s=stationarity(v,x)
    if not s['passed']:
        x,info=improve(v,x,cap=80,tol=3.e-6)
        cost['tangent']+=info['steps']
        cost['angle_calls']+=info['calls']
        s=stationarity(v,x)
    if not s['passed']:
        out=refine(v,x,cap=40)
        x=np.array(out['x'])
        cost['curvature']+=out['steps']
        cost['angle_calls']+=out['calls']
        cost['restored']+=out['restored']
        s=out['certificate']
    return x,s


def finish(v,budget,x,r,cost,loops=6):
    """Keep an exact best schedule unless a still better one is found."""
    status='budget'
    for it in range(loops):
        x,s=settle(v,x,r,cost)
        value=grade(v,x,r)
        floor,exact=hard(v.table(x),budget)
        need(floor>=value-1.e-10,'exact scheduling')
        test=check(v,x,budget,r,s)
        if it+1==loops:
            break
        if floor>value+1.e-8:
            r=exact
            cost['reassign']+=1
            continue
        if test['passed'] and s['passed']:
            status='verified'
            break
        # If an important stop can change, re-fit on a schedule that
        # deliberately avoids it, and score the actual constrained design.
        alt=challenger(v,x,budget,r,s) if not test['passed'] else None
        if alt is not None:
            z,y,path=optimize_route(v,x,alt,cost,(.02,.001,.00007))
            cost['alternate']+=1
            if z>value+1.e-8:
                x,r=y,path
                continue
        status='conditional' if s['passed'] else 'residual'
        break
    if s['passed'] and test['passed'] and floor-value<=1.e-8:
        status='verified'
    need(length(r,v.dist)<=budget and np.isfinite(x).all(),'physical endpoint')
    return x,dict(value=value,exact=floor,moves=length(r,v.dist),status=status,
                  x=x.tolist(),branch=s,local=test,cost=dict(cost))


def design(row,refs):
    v=Visit(row,refs)
    carry=None
    previous=v.static_snr/v.to_snr
    levels=[]
    for stage,t in enumerate(STAGES):
        cost=Counter()
        best,stats=candidates(v,stage,carry,cost)
        _,x,r,_=best
        paid=t*v.trip
        carry,final=finish(v,paid,x,r,cost)
        need(final['value']+1.e-8>=max(stats['initial'],previous,row['values'][stage+1]/v.to_snr),
             'feasible incumbent retained')
        previous=final['value']
        levels.append(dict(times=t,budget=paid,**stats,**final))
    return dict(code=row['code'],trip=v.trip,scale=v.to_snr,levels=levels)


def block(start,stop):
    data=unique()
    refs=read(HERE/'first.json')
    need(0<=start<stop<=len(data),'range')
    return [design(data[k],refs) for k in list(data)[start:stop]]


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--start',type=int,default=591)
    cli.add_argument('--stop',type=int,default=592)
    cli.add_argument('--output',required=True,type=Path)
    args=cli.parse_args()
    rows=block(args.start,args.stop)
    with args.output.open('x',encoding='utf8',newline='\n')as f:
        json.dump(rows,f,separators=(',',':'),allow_nan=False)
        f.write('\n')
    print(len(rows),'unique geometries',dict(Counter(t['status'] for r in rows for t in r['levels'])))
