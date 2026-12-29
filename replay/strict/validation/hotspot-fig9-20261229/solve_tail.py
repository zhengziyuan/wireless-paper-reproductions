"""Replay the final check or solve an interrupted sample from the compact evidence."""
import argparse
from pathlib import Path
import sys
from instant import HERE, read, need
from completed import complete,IDS


def inputs(i):
    setup=read(HERE/'setup.json')
    prefix=read(HERE/f'prefix-{i}.json')
    p=read(HERE/'recovery.json')['records'][IDS.index(i)]
    phase=read(HERE/f'phase-{i}.json')
    need(p['index']==phase['index']==i and p['iteration']==len(prefix['prefix'])+1,'phase index')
    active=dict(prefix['active'],before=p['before'],after=p['active'])
    previous=dict(active_update=active,attempted_iteration=p['iteration'],retained_history=p['history'],
                  solver_diagnostics=prefix['prefix'])
    setup['tuned_not_reported'].update(prefix['controls'])
    return setup,previous,p,phase


def calculate(i,fresh=False):
    cfg,prev,p,start=inputs(i)
    if fresh:
        package=HERE.parents[3]/'strict/hotspot-satcom'
        need((package/'core.py').is_file(),'full checkout required')
        sys.path.insert(1,str(package))
        from continuation import resume
        from benchmarks import benchmarks
        tail=resume(cfg,prev,p,start)
        bench=benchmarks(cfg,p)
    else:
        tail=read(HERE/f'tail-{i}.json')
        bench=read(HERE/f'baselines-{i}.json')
    bound=read(HERE/'completed.json')['prefix_bounds'].get(str(i))
    return complete(p,tail,bench,bound,cfg)


if __name__=='__main__':
    cmd=argparse.ArgumentParser(description=__doc__)
    cmd.add_argument('index',type=int,choices=IDS)
    cmd.add_argument('--solve',action='store_true')
    args=cmd.parse_args()
    print('Rates in AO, TwoStage, NoRIS, RandRIS, AO20, AO100 order')
    print(calculate(args.index,args.solve))
