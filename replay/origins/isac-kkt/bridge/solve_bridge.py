"""Cold, symmetric solver budget for the two bridge conventions.

Only the local surface-side bridge packet changes. The original solver
modules are used intact. Search, local and field below are private function
bindings. Nothing is assigned in the shared modules or written to them.
"""
import argparse
import json
from pathlib import Path
from types import FunctionType
import numpy as np

from bridge_model import CASES, DRAWS, HERE, Outward, scene, need, vector, controls
from design import optimize, Policy
from polish import refine, Refinement
import second_order as order
import newton_phase as newton

BLOCK = Policy(outer=12)
REFINE = Refinement(steps=360)
CAP = 140
TOL = 1.e-5


def packet(A,i,a,active):
    g,d,z = order.aperture(A,i,a,active)
    # d contains the values and all 3 + 6 derivatives. Conjugate
    # all of them together, leaving the signs of visibility untouched.
    return g,(d.conj() if isinstance(A,Outward) else d),z


def bind(f,**deps):
    """Give a pure function a separate table of named dependencies."""
    need(f.__closure__ is None and deps.keys() <= f.__globals__.keys(),'solver dependencies')
    return FunctionType(f.__code__,dict(f.__globals__,**deps),f.__name__,f.__defaults__)


field = bind(order.field,aperture=packet)
local = bind(order.local,field=field)
search = bind(newton.search,local=local)


def real_metrics(info,keys):
    return {k:info[k].tolist() for k in keys}


def solve(number,ids=DRAWS):
    case = CASES[number]
    x = scene(case,ids)
    w0,a,h = optimize(x,BLOCK)
    w1,b,g = refine(x,w0,REFINE)
    need(np.max(abs(h[-1]-g[0]))<1.e-8,'same state between stages')
    rows = []
    finals = []
    for i,state in enumerate(zip(*w1,strict=True)):
        y = x.subset(np.array([i]))
        q,item = search(y,state,cap=CAP,tol=TOL)
        need(item['after']>=item['before']-1.e-9 and
             abs(item['before']-g[-1,i])<=1.e-8,'continuation from same command')
        finals.append(q)
        rows.append(item)
    w,p,r = (np.stack(t) for t in zip(*finals,strict=True))
    check = x.diagnostics(w,p,r)
    need(np.min(check['overlap'])>1.e-14 and np.min(check['inv'])>0.,'profile scale')
    need(all(np.max(check[k])<1.e-9 for k in ('box','modulus','power_error')),'hardware')
    need(np.max(abs(check['utility']-np.array([t['after']for t in rows])))<1.e-8,
         'batch and per-row scores')
    output = dict(version=1,number=number,case=case.title,setup=case.point.vector(),seeds=list(ids),
                  w=vector(w),phase=vector(p),euler=r.tolist(),
                  ao=real_metrics(a,('first','seeded','outer','stop','beam_trials','phase_trials',
                                     'rotation_trials','utility')),
                  joint=real_metrics(b,('steps','calls','small_stop','misses','utility')),
                  trust={k:[v[k] for v in rows] for k in
                         ('steps','trials','reason','binding','horizon','slack')},
                  end=real_metrics(check,('utility','rate','nmse','overlap','inv',
                                           'precoder','phases','rotation')))
    # Round-trip actual angles and complex values, including near grazing.
    need(all(np.array_equal(u,v) for u,v in zip((w,p,r),controls(json.loads(encode(output))),
                                                strict=True)),'command representation')
    return output


def encode(obj):
    return json.dumps(obj,allow_nan=False,ensure_ascii=True,separators=(',',':'))+'\n'


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('out',type=Path,help='new result root')
    cli.add_argument('--cases',nargs='+',type=int,choices=range(len(CASES)),default=range(len(CASES)))
    args = cli.parse_args()
    states = args.out/'states'
    states.mkdir(parents=True,exist_ok=True)
    need(len(set(args.cases))==len(args.cases),'unique case numbers')
    for i in args.cases:
        target = states/CASES[i].file
        need(not target.exists(),'output already exists')
        item = solve(i)
        with target.open('xb') as f:
            f.write(encode(item).encode('ascii'))
        print(i,item['case'],len(item['seeds']),np.mean(item['end']['utility']))


if __name__=='__main__':
    main()
