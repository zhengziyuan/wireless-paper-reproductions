"""Make each reported SINR attainable with a single realizable phase pair.

Only candidates for exactly the same pair of apertures and directions can
be transplanted. Each echo coefficient gets its own bank. A transplant
changes the objective, so it is always scored again under the new power.
"""
from pathlib import Path
import argparse
import time
import math
from itertools import groupby
import numpy as np
from aperture import HERE,SENSE,need,read,pack,unpack
from sensing import Echo,chirp,analytic_schedule
from sense_grid import cases,KINDS,get
from second_pass import accelerate
from curved import solve as second_order
from maximin import stationarity
from bottleneck import validate
from sense_report import ceiling

DB=10./np.log(10.)


def key(scene):
    return (*scene['ms1'],*scene['ms2'],scene['Kphi'],scene['Ktheta'])


def phasor(q):
    v=np.r_[unpack(q['phi']),unpack(q['theta'])]
    need(max(abs(abs(v)-1.))<1.e-10,'unit modulus')
    return np.angle(v)


def inputs(root=SENSE,work=HERE):
    points=cases(root)
    n=len(points)
    base=get(work/'echo')
    other=get(work/'native')
    match=[v for f in sorted((work/'matching').glob('assigned-*.json'))for v in read(f)]
    paths=[v for f in sorted((work/'continued').glob('echo-*.json'))for v in read(f)]
    continued={(t['index'],t['law']):t for t in paths}
    missing={(z['index'],lab)for z in base for lab,r in z['designs'].items()if not r['certificate']['passed']}
    need(len(continued)==len(paths) and set(continued)==missing,'all initial exceptions')
    curves=[v for f in sorted((work/'curvature').glob('echo-*.json'))for v in read(f)]
    more={(t['index'],t['law']):t for t in curves}
    need(len(more)==len(curves)and set(more)=={key for key,u in continued.items()if not u['certificate']['passed']},
         'complete second-order controls')
    for key,v in more.items():
        z=continued[key]
        need(abs(v['before']-z['after'])<1.e-7 and v['start']==z['certificate'],'curvature start')
        z['curvature']=v
    for group in (base,other,match):
        need(len(group)==n and all(t['index']==i and t['scene']==points[i]
             for i,t in enumerate(group)),'paired apertures')
    return points,base,other,match,continued


def candidates(files,idx,tag):
    points,base,other,match,continued=files
    s=points[idx]
    model=Echo(s,KINDS[tag])
    trials={}
    for kind,block in [('python',base),('matlab',other),('match',match)]:
        z=block[idx]['designs'][tag]
        if z is None:
            need(kind=='match'and model.offsets==1,'fixed panel')
            continue
        x=phasor(z)
        sol=model.metrics(x)
        need(abs(sol['worst']-z['solution']['worst'])<1.e-7,'input worst')
        need(max(abs(np.array(sol['per_target'])-z['solution']['per_target']))<1.e-7,'input vector')
        trials[kind]=(x,sol['worst'])
    if (idx,tag)in continued:
        z=continued[idx,tag];x=np.asarray(z['x'])
        need(z['setting']['scene']==s and abs(trials['python'][1]-z['before'])<1.e-7,'continued seed')
        v=model.metrics(x)['worst']
        need(abs(v-z['after'])<1.e-7 and v>=z['before']-1.e-7,'continued state')
        trials['extra']=x,v
        if 'curvature'in z:
            q=z['curvature']
            y=np.asarray(q['x'])
            w=model.metrics(y)['worst']
            need(abs(w-q['after'])<1.e-7 and w>=v-1.e-7,'curvature response')
            trials['curved']=y,w
    if model.offsets>1:
        x=chirp(s)
        trials['chirp']=x,model.metrics(x)['worst']
    return trials


def groups(points):
    items=sorted(range(len(points)), key=lambda i:(key(points[i]),points[i]['power_dbm']))
    return [list(it)for _,it in groupby(items,key=lambda i:key(points[i]))]


def controls(m):
    if m.offsets==1:return None
    x=chirp(m.scene)
    return dict(analytic=m.metrics(x,analytic_schedule(m.scene)),assigned=m.metrics(x))


def summarise(model,x):
    c=stationarity(model,x)
    z=model.metrics(x,c['schedule'])
    c['last']=float(z['worst']/DB)
    return z,c


def study(files,indices,law,cap):
    points=files[0]
    collected={i:candidates(files,i,law)for i in indices}
    models={i:Echo(points[i],KINDS[law])for i in indices}
    trials={};solutions={}
    # First cross-evaluate the same finite pool at every transmit power.
    store={(i,n):v for i in indices for n,(v,y)in collected[i].items()}
    # After each forward solve, add its phases before increasing power.
    # This prevents any loss relative to simply reusing a lower-power design.
    for i in indices:
        model=models[i]
        def score(x):
            return DB*float(min(model.choose(x)[0]))
        pool={tag:score(x)for tag,x in store.items()}
        best=max(pool,key=pool.get)
        seed=store[best]
        v0=pool[best]
        step=accelerate(model,seed,cap)
        x=np.array(step['x'])
        z,c=summarise(model,x)
        need(abs(v0-step['first']*DB)<1.e-7 and abs(z['worst']-step['end']*DB)<1.e-7,'extra budget')
        extra=None
        if not c['passed']:
            # Do not pass a nonstationary warm start to the next power
            # without trying an explicit angular curvature calculation.
            new=second_order(model,x,80)
            extra=dict(initial=z['worst'],before=x.tolist(),start=c,cap=80,
                 steps=new['steps'],calls=new['calls'],reason=new['reason'],trace=new['trace'])
            x=np.asarray(new['x'])
            z,c=summarise(model,x)
            need(abs(new['initial']*DB-extra['initial'])<1.e-7 and
                 abs(new['terminal']*DB-z['worst'])<1.e-7 and z['worst']>=extra['initial']-1.e-7,
                 'curvature continuation')
        need(z['worst']>=v0-1.e-7 and z['worst']<=ceiling(model)+1.e-7,'attainable interval')
        if solutions:
            prev=next(reversed(solutions))
            delta=points[i]['power_dbm']-points[prev]['power_dbm']
            need(delta>0 and pool[prev,'forward']>=solutions[prev]['solution']['worst']-1.e-7,
                 'positive noise monotonicity')
        opposite=next(r for r in KINDS if r!=law)
        other=Echo(points[i],KINDS[opposite]).metrics(x,z['schedule'])['worst']
        phi,theta=model.angles(x)
        store[i,'forward']=x
        solutions[i]=dict(level=model.eta,available=len(pool),local={n:y for n,(u,y)in collected[i].items()},
             origin=list(best),before=v0,cap=cap,steps=step['steps'],calls=step['calls'],reason=step['reason'],
             changes=step['changes'],corrections=step['corrections'],history=step['history'],
             curvature=extra,phi=pack(phi),theta=pack(theta),solution=z,certificate=c,other=other,controls=controls(model))
    return solutions


def run(first,last,root=SENSE,work=HERE,cap=1200,timeout=300):
    t=time.perf_counter()
    files=inputs(root,work);points=files[0];g=groups(points)
    need(0<=first<last<=len(g),'group interval')
    rows=[]
    for j in range(first,last):
        indices=g[j]
        for i in indices:validate(points[i],files[3][i])
        by={k:study(files,indices,k,cap)for k in KINDS}
        rows.extend(dict(index=i,scene=points[i],group=j,designs={k:v[i]for k,v in by.items()})for i in indices)
        if time.perf_counter()-t>timeout:break
    return dict(first=first,stop=j+1,total=len(g),rows=rows,seconds=time.perf_counter()-t)


if __name__=='__main__':
    import json
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=1)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    z=run(a.start,a.stop,timeout=math.inf)
    for r in z['rows']:
        print(r['index'],[(v['origin'],v['solution']['worst'],v['certificate']['passed'])
                          for v in r['designs'].values()])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(z['rows'],f,allow_nan=False)
