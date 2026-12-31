"""Executable all-panel experiment. IDs in this module are zero-based."""
from pathlib import Path
import argparse
import json
import time
from dataclasses import asdict
import numpy as np
from plan import layout
from channels import need
from design import optimize, Policy
from polish import refine, Refinement

# The outer block budget and the additional joint steps are separate.
# A cap yields a feasible finite-budget result, never a stopping pass.
BLOCKS = Policy(outer=12)
JOINT = Refinement(steps=360)
ALL_SEEDS = tuple(range(1,101))
KEYS = ('seed','initial','seeded','outer','block_stop','block_last',
        'w_calls','phase_calls','angle_calls','phase_misses','angle_misses','restarts',
        'w_gain','phase_gain','angle_gain','block_rate','block_nmse','block_utility',
        'block_w','block_phase','block_rotation','iterations','joint_stop','last',
        'calls','misses','dropped','restricted','rate','nmse','utility','inv','overlap','power_error',
        'modulus','box','w_residual','phase_residual','rotation_residual')


def window(trace,step=1):
    h = np.asarray(trace)
    return dict(mean=h[::step].mean(1).tolist(),
                max_loss=float(np.maximum(0.,h[:-1]-h[1:]).max()),
                final=float(h[-1].mean()))


def record(seed,a,b):
    table = np.column_stack((seed,a['first'],a['seeded'],a['outer'],a['stop'],a['final_change'],
           a['beam_trials'],a['phase_trials'],a['rotation_trials'],a['phase_misses'],
           a['rotation_misses'],a['restarts'],a['beam_gain'],a['phase_gain'],a['rotation_gain'],
           a['rate'],a['nmse'],a['utility'],a['precoder'],a['phases'],a['rotation'],
           b['steps'],b['small_stop'],b['last'],b['calls'],b['misses'],b['dropped'],b['restricted'],
           b['rate'],b['nmse'],b['utility'],b['inv'],b['overlap'],b['power_error'],
           b['modulus'],b['box'],b['precoder'],b['phases'],b['rotation']))
    need(table.shape==(len(seed),len(KEYS)) and np.isfinite(table).all(),'complete row')
    return table


def fields(tbl):
    return dict(zip(KEYS,tbl.T,strict=True))


def solve(number,ids=ALL_SEEDS,blocks=BLOCKS,joint=JOINT):
    point = layout()[0][number]
    x = point.active(ids)
    t = time.perf_counter()
    start,a,h = optimize(x,blocks)
    middle = time.perf_counter()
    state,b,g = refine(x,start,joint)
    elapsed = time.perf_counter()-middle
    need(np.max(abs(h[-1]-g[0]))<1.e-8,'same state before polishing')
    table = record(x.seed,a,b)
    y = fields(table)
    w,p,r = state
    report = dict(id=number,setup=point.vector(),n=len(w),ao_seconds=middle-t,
                  joint_seconds=elapsed,ao=window(h),joint=window(g,10),
                  means={k:float(z.mean())for k,z in y.items()},
                  worst={k:float(y[k].max())for k in ('power_error','modulus','box',
                         'w_residual','phase_residual','rotation_residual')})
    report['scale_checks'] = b['scale_checks']
    # Binary exchange is optional and local. The release stores compact
    # tables and representative solutions, not a copy of every solver state.
    payload = dict(id=number,config=np.asarray(point.vector(),float),
                   w=w,phase=p,angle=r,records=table)
    return report,payload


def export(path,payloads):
    from scipy.io import savemat
    with path.open('xb')as fd:
        savemat(fd,dict(jobs=np.array(payloads,dtype=object),keys=np.array(KEYS,dtype=object)),
                do_compression=True,oned_as='row')


def read_packet(path):
    from scipy.io import loadmat
    v = loadmat(path,simplify_cells=True)
    need(tuple(v['keys'])==KEYS,'record fields')
    return v['jobs']if isinstance(v['jobs'],list) else [v['jobs']]


def profile():
    return dict(blocks=asdict(BLOCKS),joint=asdict(JOINT),version=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('id',type=int,nargs='+',help='configuration IDs from plan.py')
    parser.add_argument('--seeds',type=int,nargs='+',help='positive stream indices from 1 to 100')
    parser.add_argument('--exchange',type=Path,help='new optional MATLAB exchange file')
    args = parser.parse_args()
    ids = args.seeds if args.seeds is not None else ALL_SEEDS
    need(len(ids)==len(set(ids)),'unique realizations')
    jobs = []
    for item in args.id:
        need(0<=item<len(layout()[0]),'configuration')
        report,state = solve(item,ids)
        print(json.dumps(report,allow_nan=False))
        if args.exchange is not None:
            jobs.append(state)
    if args.exchange is not None:
        export(args.exchange,jobs)


if __name__=='__main__':
    main()
