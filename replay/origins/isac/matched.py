"""Sensitivity check for aperture and user counts on common propagation paths.

Drawing an M by K random beam before the rays shifts the stream when the
dimensions change. Here only the initialization columns vary as before.
"""
from dataclasses import asdict
from pathlib import Path
import numpy as np
from channels import need, inputs
from model import Scene
from plan import layout, STANDARD
from experiments import ALL_SEEDS, BLOCKS, JOINT, optimize, refine, record, fields


# Ends of both axes already use these same rays and are reused directly.
ORIGINALS = tuple(range(60,84))+tuple(range(90,114))


def problem(index,ids=ALL_SEEDS):
    base = ORIGINALS[index]
    axis = 'array' if base<90 else 'users'
    point = layout()[0][base]
    draws = inputs(point.m,point.k,ids)
    mother = inputs(8,3 if axis=='array' else 6,ids)
    for k in ('bu','ru','bu_gain','ru_gain'):
        draws[k] = mother[k][:,:point.k]
    for k in ('br','rb','br_gain'):
        draws[k] = mother[k]
    return Scene(draws,point.shape,point.b,point.power,point.rho,
                 (point.bs,point.ris)),point,base


def trial(index,ids=ALL_SEEDS):
    x,p,base = problem(index,ids)
    state,a,_ = optimize(x,BLOCKS)
    (w,t,r),b,_ = refine(x,state,JOINT)
    table = record(x.seed,a,b)
    need((b['utility']>=a['utility']-1.e-9).all(),'matched monotone')
    return dict(id=450+index,config=np.asarray(p.vector()+[1],float),
                w=w,phase=t,angle=r,scale_checks=b['scale_checks'],records=table)


def means(raw,paired):
    rows = []
    items,keys = layout()
    for axis in ('array','users'):
        domain = range(4,9) if axis=='array'else range(2,7)
        for label in STANDARD:
            prior = None
            prefix_best = None
            for x in domain:
                i = keys[axis,x,label]
                cap = items[i]
                orig = raw[i]
                y = paired[i] if i in ORIGINALS else orig
                u = y['rate']-cap.rho*y['nmse']
                v = orig['rate']-cap.rho*orig['nmse']
                stats = dict(axis=axis,scheme=label,x=x,id=i,
                    raw=float(v.mean()),matched=float(u.mean()),matched_rate=float(y['rate'].mean()),
                    matched_nmse=float(y['nmse'].mean()),stop=int(y['joint_stop'].sum()))
                if prior is not None:
                    stats.update(delta=float((u-prior).mean()),paired_se=float(np.std(u-prior,ddof=1)/10))
                if axis=='users':
                    # A zero digital column for each new user preserves all
                    # existing rates and sensing beams at the same channel.
                    prefix_best = u if prefix_best is None else np.maximum(prefix_best,u)
                    stats.update(feasible_prefix=float(prefix_best.mean()),
                                 lower_user_wins=int((u+1.e-8<prefix_best).sum()))
                prior = u
                rows.append(stats)
    return rows


if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('index',type=int,choices=range(len(ORIGINALS)))
    parser.add_argument('--seeds',type=int,nargs='+')
    args = parser.parse_args()
    q = trial(args.index,args.seeds or ALL_SEEDS)
    metric = fields(q['records'])
    print(q['id'],q['config'],metric['utility'].mean(),metric['joint_stop'].sum())
