"""Run the matched hardware sensitivity study for Figures 4, 5, 11 and 12.

Use one process. The launch reads only program sources, never older curves,
commands, witnesses, matrices or graphics. Start and stop are zero-based.
"""
import argparse
import json
import sys
import time
from pathlib import Path

from pointing import HERE,PROFILES,fields,mount,need
from wave_solve import (SEEDS,POWER,METHODS,banks,Channel,solve,Problem,pack,multistart,
                        certify,adaptive,two_stage,check)
from clean_model import designs

sys.path.insert(0,str(HERE.parent/'guarded'))
from price_path import Prices


def cases():
    grid=banks()
    keys={'M':{},'S':{}}
    for fig,_,cfg in designs():
        if fig not in (4,5,11,12):
            continue
        letter='S' if cfg.single else 'M'
        index=grid['single'if cfg.single else 'multi'][cfg]
        keys[letter][index]=cfg
    rows=[(f'{letter}{j:03d}',j,cfg) for letter,group in keys.items()for j,cfg in sorted(group.items())]
    need((len(keys['M']),len(keys['S']))==(24,96),'complete protection grid')
    return rows


def solve_one(profile,key,index,cfg):
    raw,rotation=fields(cfg,'sphere')if profile=='sphere'else mount(cfg,profile)
    ch=Channel(cfg,False,raw)
    direct=Channel(cfg,True,raw)
    base=direct.moments(direct.default)
    starts=Channel(cfg,False,dict(raw,r=raw['r']*rotation))
    record={}
    guard=Prices()
    guard.case=key
    with guard.installed():
        for i,fast in enumerate((None,False,True)):
            if cfg.single and fast is False:
                continue
            problem=Problem(base,None if fast is None else base.mr(fast))
            initial=certify(problem,solve(problem))
            if not cfg.single:
                name=POWER[i]
                record[name]=pack(name,initial,None,None)
            if i==0:
                step=lambda v:adaptive(ch,initial,v*rotation)
                name='AP-AO'
            else:
                if not cfg.single:
                    hold=Problem(ap,ap.mr(fast))
                    pa=METHODS[i+3]
                    record[pa]=pack(pa,certify(hold,solve(hold)),None,None)
                step=lambda v:two_stage(ch,fast,initial,v*rotation)
                name=METHODS[i+5]
            answer,angles,meta=multistart(step,starts,SEEDS)
            state=ch.moments(angles)
            if i==0:
                ap=state
            fixed=Problem(state,None if i==0 else state.mr(fast))
            record[name]=pack(name,certify(fixed,answer),angles,meta)
    result=dict(id=index,key=key,profile=profile,settings=cfg.fields(),attempts=SEEDS,
                methods=record,pricing=guard.stats())
    check(result,cfg,profile,[ch,direct])
    return result


def run(profile,first,stop,limit=None):
    grid=cases()
    need(profile in (*PROFILES,'sphere')and 0<=first<stop<=len(grid),'profile and range')
    before=time.monotonic()
    for j in range(first,stop):
        yield solve_one(profile,*grid[j])
        if limit and time.monotonic()-before>limit:
            return


def store(path,row):
    path.mkdir(exist_ok=True,parents=True)
    with (path/(row['key']+'.json')).open('x',encoding='utf8') as f:
        json.dump(row,f,separators=(',',':'),allow_nan=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('target',type=Path)
    parser.add_argument('--profile',choices=(*PROFILES,'sphere','all'),default='tilted')
    parser.add_argument('--first',type=int,default=0)
    parser.add_argument('--stop',type=int,default=1)
    args=parser.parse_args()
    for tag in (PROFILES if args.profile=='all'else [args.profile]):
        for row in run(tag,args.first,args.stop):
            store(args.target/tag,row)
            print(row['key'],tag,*(f"{k}={v['value']:.7g}"for k,v in row['methods'].items()),flush=True)
