"""Post hoc control for a genuine negative, admissible log contribution.

Regenerate draw 76 up to its first strict/domain split. Both policies have
exactly the same inputs, beam and candidate array at this point. Keep the
beam, SDP factor, selected angles and all 2,001 minima and scores so that
both selections can be checked without inferring tiny values from 1+b.
"""
import argparse
from pathlib import Path
import numpy as np

from selection import (qt, solve_step, snap, POWER, TARGET, K, CYCLES,
                       PROPOSALS, need, HERE)
from rounding_tables import dump, read


def replay(root=qt.STRICT):
    draw=76
    library=qt.solvers(root)
    with qt.limits(POWER,TARGET):
        arrays,_,_=qt.inputs()
        h,g,r,t=(x[draw] for x in arrays[:4])
        protected=h[:K]
        d=h[K:]
        cascade=r[:,:,None]*g[None]
        phase=np.exp(1j*t)
        w,_=qt.initial(h,g,r,t)
        score=qt.physical(d+phase@cascade,protected,w)[1]
        point=(phase,w,None,score)
        for cycle in range(1,CYCLES+1):
            s=solve_step(library,d,cascade,protected,point,draw,cycle,np.zeros(3))
            if s['idx'][0]!=s['idx'][1]:
                break
            point=s['follow'][0]
        else:
            raise ValueError('No selector split on this numerical path')
    need(s['domain'].all(), 'all candidates in the domain')
    minimum=s['b'].min(axis=1)
    idx=s['idx'][1]
    q=dict(draw=draw,cycle=cycle,state=snap(s,cycle),
           strict_accepted=int(s['strict'][1:].sum()),domain_accepted=int(s['domain'][1:].sum()),
           negative_user=int(s['b'][idx].argmin()+1),minimum=minimum.tolist(),
           scores=s['scores'].tolist(),physical=[v[3] for v in s['follow']])
    check(q)
    return q


def check(q):
    need(q['draw']==76 and q['cycle']==q['state']['cycle'],'identity')
    state=q['state']
    low=np.asarray(q['minimum'])
    value=np.asarray(q['scores'])
    need(low.shape==value.shape==(1+PROPOSALS,) and np.isfinite(value).all(),'challengers')
    need(low[0]>0. and low[1:].max()<0. and low.min()>-1.,'strict and domain')
    need(q['strict_accepted']==0 and q['domain_accepted']==PROPOSALS,'counts')
    strict=int(np.where(low>0.,value,0.).argmax())
    free=int(value.argmax())
    need([strict,free]==list(state['choices']) and strict==0 and free>0,'winners')
    for idx,b,score in zip((0,strict,free),state['b'],state['scores'],strict=True):
        need(min(b)==low[idx] and score==value[idx],'selected log terms')
        need(abs(np.log1p(b).sum()/np.log(2.)-score)<1.e-10,'selected sum')
    need(state['b'][2][q['negative_user']-1]==low[free] and low[free]<-1.e-4,'negative example')
    for j,rate in enumerate(q['physical']):
        need(abs(sum(state['users'][j])-rate)<1.e-8 and rate>=state['scores'][1+j]-1.e-8,
             'physical rates')
    need(value[free]>value[0]+1.e-4 and q['physical'][1]>q['physical'][0]+1.e-4,'single-step gain')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--output',type=Path)
    cli.add_argument('--stored',action='store_true')
    a=cli.parse_args()
    q=read(HERE/'decision.json') if a.stored else replay()
    check(q)
    print(q['draw'],q['cycle'],q['state']['choices'],q['physical'])
    if a.output:
        with a.output.open('x',encoding='utf8',newline='') as f:
            f.write(dump(q))
