"""Matched starting points and controlled coefficient comparisons.

The fixed-array controls reproduce the recovered update sequence under
explicit finite budgets. Their shortened phase loop is an independent
implementation. The archived numerical means remain separate.
"""
from dataclasses import asdict
from pathlib import Path
import numpy as np

from budget import table,core_metrics,MEASURES
from channels import need
from plan import layout
from experiments import ALL_SEEDS,BLOCKS,JOINT
from design import optimize,ordinary,full_power
from polish import refine
from model import choose
from beam import quadratic,candidate
from frozen import Budget,PANEL,move

SETS={'cold':PANEL,'legacy':tuple(range(424,449,6))*2}
OFFSET={'cold':800,'legacy':820}
# Keep 50 beam steps. Use the same, explicitly reduced phase and cycle
# budgets for both signs of the controlled comparison.
PROBE=Budget(cycles=32,beam=50,phase=16,angle=0)


def conventional(number,uncorrected,ids,profile=PROBE):
    """Fixed geometry, one scale per pass, and rejection after the W block."""
    point=layout()[0][number]
    need(point.bs==point.ris==0 and point.b==0 and point.rear,'archived geometry')
    x=point.active(ids)
    w,theta,r=ordinary(x)
    size=x.size
    old=np.ones(size)
    history=[]
    active=np.ones(size,bool)
    counters={k:np.zeros(size,int) for k in ('outer','rejected','phase_misses','clipped')}
    def scale(vals,prior):
        a=vals['overlap']
        b=np.sum(vals['pattern']**2,axis=1)
        defined=(a>=1.e-12)&(b>=1.e-12)
        unconstrained=np.divide(b,a,out=prior.copy(),where=defined)
        updated=np.clip(unconstrained,1.e-8,1.e8)
        counters['clipped'][:]+=active&(~defined|(updated!=unconstrained))
        return updated
    cache=x.channels(r)
    f=x.field(cache,theta)
    initial=x.metrics(w,f)
    old=scale(initial,old)
    score=x.metrics(w,f,beta=old)['utility']
    history.append(score.copy())
    for j in range(1,profile.cycles+1):
        loc=np.flatnonzero(active)
        if not len(loc):
            break
        y=x if len(loc)==size else x.subset(loc)
        f0=f[loc]
        W0=w[loc]
        trial=W0
        beta=old[loc]
        direction=-1. if uncorrected else 1.
        for _ in range(profile.beam):
            eig,C,g,L=quadratic(y,f0,trial,1./beta,uncorrected)
            trial,_,_=candidate(y,eig,C,g,trial,L,direction)
        now=y.metrics(trial,f0,beta=beta)
        accept=(now['utility']>=score[loc])&(now['overlap']>1.e-14)
        counters['rejected'][loc]+=~accept
        w[loc]=choose(accept,trial,W0)
        p,_,_,miss=move(y,w[loc],theta[loc],r[loc],beta,profile,False)
        counters['phase_misses'][loc]+=miss
        theta[loc]=p
        f=x.field(cache,theta)
        old=scale(x.metrics(w,f),old)
        nxt=x.metrics(w,f,beta=old)['utility']
        need(np.all(nxt>=score-1.e-8),'monotone outer step')
        counters['outer'][loc]=j
        history.append(nxt.copy())
        if j>=3:
            active&=abs(nxt-score)/(1.+abs(score))>=1.e-5
        score=nxt
    raw=x.diagnostics(w,theta,r)
    state=(full_power(x,w),theta,r)
    final=x.diagnostics(*state)
    need(np.max(raw['power'])<=point.power+1.e-9 and
         np.min(final['utility']-raw['utility'])>=-1.e-8,'normalization')
    metrics=dict(initial=initial['utility'],raw_power=raw['power'],before_rescaling=raw['utility'],
       raw_rate=raw['rate'],raw_nmse=raw['nmse'],stop=(~active).astype(int),**counters)
    return state,final,metrics,dict(budget=asdict(profile),means=np.asarray(history).mean(1).tolist(),
        coefficients='archived'if uncorrected else 'corrected')


def assess(mode,index,ids=ALL_SEEDS):
    number=SETS[mode][index]
    point=layout()[0][number]
    if mode=='cold':
        x=point.active(ids)
        attempts=[]
        start,b,h=optimize(x,BLOCKS,screen=False,fallback=attempts)
        state,final,g=refine(x,start,JOINT)
        metrics=dict(initial=b['first'],block_utility=b['utility'],block_stop=b['stop'].astype(int),
                     stop=final['small_stop'].astype(int),steps=final['steps'],misses=final['misses'])
        info=dict(block=h.mean(1).tolist(),joint=g[::10].mean(1).tolist(),curvature_retry=attempts,
                  scale_checks=final['scale_checks'])
    else:
        state,final,metrics,info=conventional(number,index<5,ids)
    result=core_metrics(ids,final)
    result.update(metrics)
    need(min(final['overlap'])>1.e-14 and min(final['inv'])>0.,'finite scale')
    packet=dict(id=OFFSET[mode]+index,config=np.asarray(point.vector(),float),
        w=state[0],phase=state[1],angle=state[2],records=np.column_stack([result[k] for k in MEASURES]))
    info.update(id=packet['id'],number=number,n=len(ids))
    return table(result),info,packet


if __name__=='__main__':
    import argparse
    from budget import load_table
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('family',choices=SETS)
    p.add_argument('index',type=int)
    p.add_argument('--seeds',nargs='+',type=int)
    args=p.parse_args()
    need(0<=args.index<len(SETS[args.family]),'family index')
    t,description,state=assess(args.family,args.index,args.seeds or ALL_SEEDS)
    print(description)
    for key,y in load_table(t).items():
        print(key,float(y.mean()))
