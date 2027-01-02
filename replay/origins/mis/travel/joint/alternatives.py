"""Check additional phase directions after allowing tied visit sequences.

A full-power coherent array already attains the amplitude bound, including
at tied stops. Otherwise enumerate feasible stop assignments on
a subset of users, without forming all combinations of inactive stops.
Check a separate upper bound for every such family. The fallback is for points that need more than a common price.
"""
from collections import Counter
import numpy as np
from itertools import product
import math
from schedule import need, support, length, recover
from neighborhood import RADIUS, TOL, BUFFER
from visit_model import dual,stationarity
from solve_visits import grade,settle,finish


def tighten(v,x,budget,m):
    raw=v.table(x).reshape(v.k,-1)
    a=2.*v.k/v.m*RADIUS**2
    bound=raw+2.*np.sqrt(raw*(v.scale*v.size))*RADIUS+a
    use=support(bound+BUFFER>=m,v.dist,budget)
    active=use.copy()
    # Bound the real gradient by its actual Euclidean norm at each
    # surviving stop. Only differences smaller than the roundoff buffer
    # can turn a true positive into an apparent rejection.
    for p in np.flatnonzero(use.any(axis=0)):
        r=np.full(v.k,p,int)
        f,J=v.gradient(x,r)
        active[:,p]&=f+RADIUS*np.linalg.norm(J,axis=1)+a+BUFFER>=m
    return support(active,v.dist,budget)


def representatives(v,ok,subset,budget):
    """A shortest completion of each feasible assignment on the subset."""
    idx=np.flatnonzero(subset)
    choices=[np.flatnonzero(ok[j]) for j in idx]
    need(math.prod(len(k)for k in choices)<=1024,'active projection size')
    for stops in product(*choices):
        mask=ok.copy()
        mask[idx]=False
        mask[idx,list(stops)]=True
        path=np.asarray(recover(mask.astype(float),1.,v.dist))
        if length(path,v.dist)<=budget:
            yield path


def certificate(v,x,route,m,subset):
    f,J=v.gradient(x,route)
    J=J[subset]
    f=f[subset]
    # Each candidate weight gives a valid weighted upper bound. Searching
    # a few regularizations affects tightness, not validity.
    Q=J@J.T
    e=2.*v.k/v.m*RADIUS**2+BUFFER
    result=(np.inf,None)
    for s in (max(1.,f.max()),.01,.001,.0002,.00005,.00001):
        w=dual(Q,(f-f.min())/s)
        cap=float(w@(f-m)+np.linalg.norm(w@J)*RADIUS)+e
        if cap<result[0]:
            result=cap,w
        if cap<=TOL:
            break
    w=np.zeros(v.k)
    w[subset]=result[1]
    return dict(stops=route.tolist(),weights=w.tolist(),upper=result[0])


def analyze(v,x,route,budget,full=False):
    m=grade(v,x,route)
    if v.k-m+BUFFER<=TOL:
        return dict(proof='amplitude',upper=v.k-m+BUFFER,checks=[])
    ok=tighten(v,x,budget,m)
    need(ok[v.target,route].all(),'accepted schedule available')
    subset=(np.asarray(stationarity(v,x)['multipliers'])>1.e-10)|(ok.sum(1)==1)
    if full:
        subset[:]=True
    checks=[certificate(v,x,r,m,subset) for r in representatives(v,ok,subset,budget)]
    return dict(proof='separate',upper=max(z['upper'] for z in checks),checks=checks,
                subset=np.flatnonzero(subset).tolist())


def follow(v,start,prior=None,*,lift=True):
    """Refine a second schedule when its independent bound is inconclusive."""
    budget=start['budget']
    state=start
    cost=Counter()
    history=[]
    if prior is not None and prior['value']>state['value']+1.e-10:
        x=np.asarray(prior['x'])
        r=np.asarray(prior['branch']['schedule'])
        cost['transfers']+=1
        _,state=finish(v,budget,x,r,cost)
        need(state['value']>=prior['value']-1.e-9,'feasible earlier design')
    full=False
    for _ in range(8):
        path=np.asarray(state['branch']['schedule'])
        x=np.asarray(state['x'])
        if state['status']=='verified':
            proof=dict(proof='common',upper=state['local']['upper'],checks=[])
        else:
            proof=analyze(v,x,path,budget,full)
        if proof['upper']<=TOL and state['branch']['passed'] and state['exact']-state['value']<=1.e-8:
            break
        nominees=[np.asarray(z['stops']) for z in proof['checks'] if z['upper']>TOL]
        if not state['branch']['passed'] and not any(np.array_equal(path,t) for t in nominees):
            nominees.append(path)
        after=state
        for r in nominees:
            init=grade(v,x,r)
            cost['trials']+=1
            _,test=finish(v,budget,x,r,cost)
            history.append(dict(route=r.tolist(),start=init,value=test['value'],
                                fixed=test['branch']['passed'],local=test['local']['passed']))
            if test['value']>after['value']+1.e-11 or (
               not after['branch']['passed'] and test['branch']['passed'] and
               test['value']>=after['value']-1.e-10):
                after=test
        if after is state:
            if lift and not full and proof['proof']=='separate' and len(proof['subset'])<v.k:
                ok=tighten(v,x,budget,state['value'])
                if math.prod(map(int,ok.sum(1)))<=1024:
                    full=True
                    cost['expand']+=1
                    continue
            break
        state=after
        full=False
    else:
        proof=analyze(v,np.asarray(state['x']),np.asarray(state['branch']['schedule']),budget)
    score=state['value']
    selected={k:state[k] for k in ('value','exact','x','moves','branch','local','status')}
    return dict(times=start['times'],budget=budget,previous=start['value'],**selected,
                proof=proof,additional=dict(cost),trials=history,
                passed=bool(proof['upper']<=TOL and state['branch']['passed'] and state['exact']-score<=1.e-8))


def extra(records,*,lift=True):
    from visit_model import Visit,HERE,read,unique
    z=unique()
    ref=read(HERE/'first.json')
    for row in records:
        previous=None
        model=None
        for t in row['levels']:
            if t['status']=='verified' and (previous is None or t['value']>=previous['value']-1.e-10):
                previous=t
                continue
            if model is None:
                model=Visit(z[row['code']],ref)
            candidate=follow(model,t,previous,lift=lift)
            need(candidate['value']>=t['value']-1.e-9,'rechecked later control')
            yield dict(code=row['code'],**candidate)
            previous=candidate



if __name__=='__main__':
    from visit_model import HERE
    from review_more import load_all,audit
    from pathlib import Path
    import json,argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--states',type=Path,default=HERE/'states')
    cli.add_argument('--output',type=Path)
    cli.add_argument('--project-only',action='store_true',help='keep the first, projected check even if inconclusive')
    args=cli.parse_args()
    rows,seen=load_all(args.states)
    data=list(extra(rows,lift=not args.project_only))
    results=audit(rows,seen,data)
    if args.output:
        with args.output.open('x',encoding='utf8',newline='\n') as stream:
            json.dump(data,stream,separators=(',',':'),allow_nan=False)
            stream.write('\n')
    print(len(data),'additional visits')
    print(Counter(d['passed'] for r in results.values() for d in r['current']))

