"""Recheck two retained channel states. Optional full-budget solving needs the full checkout."""
import argparse
from pathlib import Path
import sys
import json
import numpy as np
from chapter_summary import HERE, ORDER, load_rows
from instant import need, read, close
from archive import advance
from rebuild import scene,decode
from two_phase import derivative
from check_lift import check_one
from check_new import terminal_error,gates
from exchange import from_recovery,from_new,export


def solver_imports():
    original=HERE.parents[3]/'strict'/'hotspot-satcom'
    replay=HERE.parents[1]/'hotspot-satcom'
    if not (original/'run.py').is_file():
        raise FileNotFoundError('Use a full checkout for --compute')
    sys.path[:0]=[str(replay),str(original)]


def confirm(config,records,point,repaired,current):
    i=point['index']
    j=current['index']
    need(i==repaired['index']==12 and j==353,'example identity')
    need(repaired['passed']and all(current['passes']),'example decisions')
    gap=check_one(config,point,repaired['phase'])
    report=gates(current)
    packets={i:from_recovery(point,repaired),j:from_new(current)}
    for n,outcome in ((i,point),(j,current)):
        meta=advance(config,outcome['prior'],outcome['after'])
        item=records[n]
        need(meta['after']==item['rng']['after'],'full random stream')
        f,_=scene(config,outcome['prior'])
        for key,beam,obs in zip(ORDER,packets[n]['beams'],item['observations'],strict=True):
            phi=None if key=='NoRIS'else f['phi0']if key=='RandRIS'else decode(beam['phi'])
            err,_=terminal_error(f,decode(beam['w']),phi,obs)
            need(err<1.e-8,'receiver')
            if key=='TwoStage':
                v,g=derivative(f,phi)
                close(v,item['phase'][1],'phase criterion')
                need(abs(float(np.linalg.norm(g))-beam['residual'])<1.e-10,'phase residual')
    return packets,dict(restored_gap=gap,new_diagnostics=report)


def compute(config,original,point,current):
    solver_imports()
    from repair import phase_step
    from chapter_trajectory import resume
    from chapter_baselines import benchmarks
    from records import repaired, review
    from fresh import sample
    from check_new import verify
    r=phase_step(config,point)
    ao=resume(config,original,point,r)
    b=benchmarks(config,point)
    z=repaired(dict(index=12,phase=r,ao=ao,baselines=b))
    need(review(z,12),'repaired example')
    trial=dict(index=353,prior=current['prior'])
    sample(config,353,current['prior'],trial)
    new=verify(config,current['prior'],trial)
    return z,new


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mat',type=Path,help='write a new file for the native checks')
    p.add_argument('--compute',action='store_true',help='solve the saved failure and a fresh full sample')
    args=p.parse_args()
    records=load_rows()
    config=read(HERE/'configuration.json')
    point,original=read(HERE/'point-12.json'),read(HERE/'prefix-12.json')
    repaired=read(HERE/'recovery-12.json')
    current=read(HERE/'sample-353.json')
    z,report=confirm(config,records,point,repaired,current)
    print(json.dumps(report,indent=2))
    if args.mat:
        print(export(args.mat,config,[records[i]for i in (12,353)],z,{}))
    if args.compute:
        for item in compute(config,original,point,current):
            old=records[item['index']]
            print(item['index'],item['flags'],'new sum and change from saved sum')
            for tag,a,b in zip(ORDER,item['observations'],old['observations'],strict=True):
                print(tag,a[1],a[1]-b[1])
