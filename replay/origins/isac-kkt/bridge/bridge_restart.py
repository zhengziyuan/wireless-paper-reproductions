"""A matched restart test for sensitivity to local optima.

The primary H and T controls remain unchanged. Both sides obtain the
same families of feasible starts and one additional solve with the same
caps. No scores from another study enter candidate selection.
"""
import argparse
import json
from pathlib import Path

import numpy as np

from bridge_model import (CASES, Case, HERE, NAMES, DRAWS, need, scene,
                          turn_pose, closest, controls, vector)
from field_replay import arrays, metrics, bank, WANTED
from solve_bridge import search, TOL, encode
from design import prepare_w, phases, stable
from polish import refine, Refinement

CHALLENGES = tuple(c for c in CASES if c.sign in ('H','T'))
STEPS = 180
RADIUS_STEPS = 24


def before(folder):
    saved = {}
    for c in CHALLENGES:
        obj = json.loads((folder/'states'/c.file).read_bytes())
        need(obj['case']==c.title and obj['seeds']==list(DRAWS),'cold state mapping')
        w,p,r = controls(obj)
        saved[c] = w,p,r
    return saved


def original(case,mirror):
    if mirror and not case.point.ris:
        return Case(case.b,case.scheme,'H' if case.sign=='T' else 'T')
    return Case(case.b,case.scheme,case.sign,mirror)


def axis(u,roll):
    """Point each normal towards a sum of useful rays in its upper half."""
    x,y,z = u.T
    height = np.maximum(z,0.)
    tilt = np.arctan2(x,np.hypot(y,height))
    pitch = np.arctan2(-y,height)
    return np.stack((pitch,tilt,np.full(len(x),roll)),axis=1)


def choices(x,a,j,k,t,roll):
    # The strongest of a user's two taps is chosen before any scoring.
    gain = a.taps[:,0,2*k:2*k+2]
    index = 2*k+np.argmax(abs(gain),axis=1)
    primary = a.u[np.arange(x.size),index]
    return axis(primary+a.u[:,2*x.k+t]+a.u[:,j-2],roll)


def candidates(target,states):
    x = scene(target)
    poses = target.point
    for b in (2,0):
        for name in NAMES[:4]:
            if not poses.contains(Case(target.b,name,'H').point):
                continue
            for parity in ((False,True) if Case(b,name,'H').point.ris else (target.mirror,)):
                for sign in 'HT':
                    donor = original(Case(b,name,sign),parity)
                    w,p,r = states[donor]
                    # A horizontal mirror case is the opposite sign on
                    # the original draw. It is represented exactly once.
                    other = turn_pose(r) if parity!=target.mirror else r
                    old = scene(donor).channels(r)[1]
                    dest = x.channels(other)
                    q = closest(old,dest[1],p)
                    for phase,rule in ((p,'copy'),(q,'align')):
                        yield rule,donor.number,w,phase,other,dest
                    f = x.field(dest,q)
                    yield 'align-beam',donor.number,prepare_w(x,f),q,other,dest
    if x.limits.any():
        for j in (0,1):
            for k in (0,1):
                for t in np.flatnonzero(WANTED):
                    for roll in (0.,np.pi/4):
                        pose = np.column_stack((choices(x,x.bs,j,k,t,roll),
                                                choices(x,x.ris,j,k,t,-roll)))
                        pose = np.clip(pose,-x.limits,x.limits)
                        dest = x.channels(pose)
                        for u in (k,x.k+t):
                            p = phases(x,dest,u)
                            w = prepare_w(x,x.field(dest,p))
                            yield 'targeted',-1,w,p,pose,dest


def select(target,states):
    x = scene(target)
    state = [a.copy() for a in states[target]]
    y = x.diagnostics(*state)
    best = y['utility'].copy()
    donor = np.full(x.size,target.number,int)
    source = np.full(x.size,'incumbent',dtype='<U16')
    index = np.zeros(x.size,int)
    count = np.zeros(x.size,int)
    for number,(method,tag,w,p,r,cache) in enumerate(candidates(target,states),1):
        metric = x.metrics(w,x.field(cache,p))
        allowed = stable(x,cache)&(metric['overlap']>1.e-14)&(metric['inv']>0)
        count += allowed
        choose = allowed&(metric['utility']>best+1.e-9)
        for dest,item in zip(state,(w,p,r),strict=True):
            dest[choose] = item[choose]
        source[choose] = method
        donor[choose] = tag
        index[choose] = number
        best[choose] = metric['utility'][choose]
    z = dict(candidates=number,admissible=count.tolist(),winner=index.tolist(),rule=source.tolist(),
             donor=donor.tolist(),initial=y['utility'].tolist(),seeded=best.tolist())
    return x,state,z


def checked(case,state):
    w,p,r = state
    a = arrays(bank(),r,case.b,case.mirror)
    q = metrics(a,case.sign,w,p)
    need(q['guard'].all(),'independent overlap')
    x = scene(case)
    need(np.max(abs(r)-x.limits)<1.e-10 and np.max(abs(abs(p)-1))<1.e-9 and
         np.max(abs((abs(w)**2).sum((1,2))-1))<1.e-9,'independent restart feasibility')
    return q


def solve_again(target,states):
    x,start,report = select(target,states)
    seed = checked(target,start)
    need(np.max(abs(seed['utility']-report['seeded']))<1.e-8,'seed field')
    v,info,_ = refine(x,start,Refinement(steps=STEPS))
    controls2 = []
    status = []
    for i,z in enumerate(zip(*v,strict=True)):
        y = x.subset(np.array([i]))
        value,record = search(y,z,cap=RADIUS_STEPS,tol=TOL)
        controls2.append(value)
        status.append(record)
    state = tuple(np.stack(z) for z in zip(*controls2,strict=True))
    f = x.diagnostics(*state)
    metrics2 = checked(target,state)
    w,p,r = state
    need(np.max(abs(f['utility']-metrics2['utility']))<1.e-8 and
         np.min(metrics2['utility']-seed['utility'])>-1.e-8,'monotone reevaluation')
    return dict(number=target.number,case=target.title,setup=target.point.vector(),seeds=list(DRAWS),
                w=vector(w),phase=vector(p),euler=r.tolist(),menu=report,
                refine_steps=info['steps'].tolist(),refine_stop=info['small_stop'].tolist(),
                joint=info['utility'].tolist(),
                trust={k:[v[k] for v in status] for k in
                       ('steps','trials','reason','binding','horizon','slack')},
                terminal={k:f[k].tolist() for k in ('utility','rate','nmse','precoder',
                                                    'phases','rotation')})


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--root',default=HERE,type=Path)
    cli.add_argument('--cases',type=int,nargs='+',choices=[c.number for c in CHALLENGES])
    args = cli.parse_args()
    states = before(args.root)
    folder = args.root/'restart'
    folder.mkdir(exist_ok=True)
    for case in CHALLENGES:
        if args.cases is not None and case.number not in args.cases:
            continue
        name = folder/case.file
        need(not name.exists(),'use a fresh output folder')
        q = solve_again(case,states)
        with name.open('xb') as handle:
            handle.write(encode(q).encode('ascii'))
        print(case.title,np.mean(q['terminal']['utility']))


if __name__=='__main__':
    main()
