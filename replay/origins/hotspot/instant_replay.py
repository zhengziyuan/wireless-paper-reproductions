"""Reduced uplink design for a single instantaneous CSI configuration."""
from pathlib import Path
import time
import argparse
import json
import numpy as np
from channel import link,config,need,TOTAL
from instant_solver import run,base_power,P

MODES=('Direct','Random','Joint')


def pack(z):
    return dict(real=z.real.tolist(),imag=z.imag.tolist())


def summary(r):
    y=r['rates'];path=r['path']
    idx=(0,min(len(y)-1,17))
    samples=[dict(draw=i,W=pack(r['W'][i]),angles=r['theta'][i].tolist(),rates=y[i].tolist(),
             weights=r['weights'][i].tolist(),prices=r['prices'][i].tolist(),trace=path[i].tolist())for i in idx]
    capped=~r['stopped']&~r['blocked']
    return dict(means=path.mean(axis=0).tolist(),se=float(np.std(path[:,-1],ddof=1)/np.sqrt(len(y))),
        per_user=y.mean(axis=0).tolist(),samples=samples,mean_calls=float(r['evaluations'].mean()),
        power_error=float(np.max(abs(r['power']-P))),margin=float(r['margin'].min()),
        stopped=int(r['stopped'].sum()),capped=int(capped.sum()),blocked=int(r['blocked'].sum()),
        last_relative=float(np.max(np.abs(path[:,-1]-path[:,-2])/np.maximum(1.,abs(path[:,-2])))),
        maximum_gap=float(r['gap'].max()),maximum_angle=float(r['angle'].max()),
        per_channel_rates=y.tolist(),at20=path[:,20].tolist(),at100=path[:,100].tolist(),
        stop=r['stopped'].astype(int).tolist(),steps=r['steps'].tolist(),
        ids_blocked=np.flatnonzero(r['blocked']).tolist())


def compare(panel,index,n=TOTAL):
    need(2<=n<=TOTAL,'size')
    cfg=config(panel,index)
    H,G,B,theta=link(cfg,0,n)
    t=time.perf_counter()
    z=base_power(H,16-cfg['user'])
    times={'base':time.perf_counter()-t}
    result={};panels={}
    for mode in MODES:
        start=time.perf_counter()
        r=run(H,G,B,theta,z,mode)
        times[mode]=time.perf_counter()-start
        result[mode]=summary(r)
        panels[mode]=r['path'][:,-1]
    paired={}
    for a,b in [('Random','Direct'),('Joint','Direct'),('Joint','Random')]:
        d=panels[a]-panels[b]
        paired[a+'-'+b]=dict(mean=float(d.mean()),se=float(d.std(ddof=1)/np.sqrt(n)),
                      positive=int(sum(d>1.e-7)),negative=int(sum(d<-1.e-7)))
    spec={k:v for k,v in cfg.items()if k not in ('locations','params')}
    return dict(**spec,n=n,elapsed=times,baseline_max_power=float(z.sum(axis=1).max()),
                results=result,paired=paired)


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--panel',choices=('4a','4b','8a','8b','9','7'),default='4b')
    arg.add_argument('--index',type=int,default=6)
    arg.add_argument('--samples',type=int,default=TOTAL)
    arg.add_argument('--output',type=Path)
    x=arg.parse_args()
    q=compare(x.panel,x.index,x.samples)
    for m,r in q['results'].items():
        print(m,'fixed-budget rate',r['means'][-1],'SE',r['se'],'stopped',r['stopped'],'of',q['n'])
    if x.output:
        with x.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)


if __name__=='__main__':main()
