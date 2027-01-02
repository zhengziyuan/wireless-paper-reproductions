"""Run a new paired experiment on one reconstructed instantaneous-CSI layout."""
from pathlib import Path
import argparse
import json
import time
import numpy as np
from channel import need,config,link,TOTAL,combine
from instant_solver import run,base_power,P,scale,dot
from screen import validate
from joint import joint
from phase_design import phase_only,passive
from alternating import alternate
from instant_replay import pack

MODES=('Direct','Random','TwoStage','Alternating','Joint')
LIMIT=600
HERE=Path(__file__).resolve().parent


def decode(z):
    return np.asarray(z['real'])+1j*np.asarray(z['imag'])


def compact(q,ids,restart=False):
    rows=q['rates'];path=q['path'];n=len(rows)
    samples=[]
    for ix in (0,min(n-1,17)):
        samples.append(dict(draw=int(ids[ix]),W=pack(q['W'][ix]),angles=q['theta'][ix].tolist(),
           rates=rows[ix].tolist(),weights=q['weights'][ix].tolist(),prices=q['prices'][ix].tolist(),
           value=float(path[ix,-1]),gap=float(q['gap'][ix]),angle=float(q['angle'][ix])))
    pending=[]
    if restart:
        for i in np.flatnonzero(~q['stopped']):
            pending.append(dict(draw=int(ids[i]),angles=q['theta'][i].tolist(),weights=q['weights'][i].tolist(),
                       rate=float(path[i,-1]),gap=float(q['gap'][i]),angle=float(q['angle'][i])))
    err=abs(q['power']-P)
    return dict(means=path.mean(axis=0).tolist(),per_user=rows.mean(axis=0).tolist(),
        per_user_positive=(rows>1.e-7).mean(axis=0).tolist(),samples=samples,
        at_end=stats(path[:,-1]),max_power_error=float(err.max()),worst_margin=float(q['margin'].min()),
        gap=float(q['gap'].max()),angle=float(q['angle'].max()),
        stopped=int(q['stopped'].sum()),blocked=ids[q['blocked']].tolist(),
        budget=ids[~q['stopped']&~q['blocked']].tolist(),mean_steps=float(q['steps'].mean()),
        mean_calls=float(q['evaluations'].mean()),restarts=int(np.sum(q.get('restarts',0))),
        alternating_rejections=int(np.sum(q.get('rejections',0))),restart=pending,
        iteration_quantiles=np.quantile(q['steps'],[.1,.5,.9,1.],method='inverted_cdf').tolist())


def stats(vals):
    return dict(mean=float(vals.mean()),se=float(vals.std(ddof=1)/np.sqrt(len(vals))),
                quantiles=np.quantile(vals,[.1,.5,.9],method='inverted_cdf').tolist())


def comparisons(v):
    out={}
    for a,b in [('Joint','Direct'),('Random','Direct'),('TwoStage','Random'),('Joint','TwoStage'),
                ('AO20','Random'),('Alternating','AO20'),('Alternating','TwoStage'),
                ('Joint','Alternating'),('Joint','Joint100')]:
        d=v[a]-v[b]
        out[a+'-'+b]=dict(**stats(d),positive=int(sum(d>1.e-7)),negative=int(sum(d<-1.e-7)))
    return out


def study(panel,index,n=TOTAL,refine=True):
    need(2<=n<=TOTAL,'size')
    cfg=config(panel,index)
    start=time.perf_counter()
    h,g,b,t=link(cfg,0,n)
    k=16-cfg['user']
    q=base_power(h,k,True)
    ids,admission=validate(h,q,k)
    need(len(ids)>1,'too few feasible channels')
    h,g,b,t,q=[x[ids]for x in (h,g,b,t,q)]
    elapsed=dict(setup=time.perf_counter()-start)
    report={};raw={};stops={}
    for mode in MODES:
        start=time.perf_counter()
        if mode=='Alternating':
            y=alternate(h,g,b,t,q)
            raw['AO20']=y['path'][:,20]
            elapsed['AO_phase']=y['phase_time']
            ao=y
        elif mode=='Joint':
            y=joint(h,g,b,t,q,LIMIT)
            raw['Joint20']=y['path'][:,20]
            raw['Joint100']=y['path'][:,100]
        elif mode=='TwoStage':
            phase,checkpoint=phase_only(h,g,b,t)
            elapsed['phase']=time.perf_counter()-start
            y=run(h,g,b,phase,q,'Random',iterations=LIMIT)
            preliminary=dict(steps=float(checkpoint['steps'].mean()),stops=int(checkpoint['stopped'].sum()),
                blocked=ids[checkpoint['blocked']].tolist(),
                budget=ids[~checkpoint['stopped']&~checkpoint['blocked']].tolist(),
                maximum=float(checkpoint['error'].max()),before=float(checkpoint['before'].mean()),
                after=float(checkpoint['after'].mean()),absolute=float(checkpoint['raw'].max()),
                active_stopped=int(y['stopped'].sum()))
            # Retain a failed phase test even when the active step passes.
            y['stopped']&=checkpoint['stopped']
            y['blocked']|=checkpoint['blocked']
        else:
            y=run(h,g,b,t,q,mode,iterations=LIMIT)
        elapsed[mode]=time.perf_counter()-start
        report[mode]=compact(y,ids,mode in ('Joint','Direct','Random'))
        stops[mode]=y['stopped']
        if mode in ('Alternating','Joint'):
            score,grad=passive(h,g,b,y['theta'],y['W'])
            need(max(abs(score-y['path'][:,-1]))<1.e-7,'physical angle check')
            residual=np.linalg.norm(grad,axis=1)
            report[mode]['fixed_W_max']=float(residual.max())
            report[mode]['fixed_W_small']=int(sum(residual<=1.e-4))
        raw[mode]=y['path'][:,-1]
        if panel in ('4b','7') and cfg['user']==6:
            # Per-user observations at the selected design for distributions.
            report[mode]['users']=y['rates'].round(9).tolist()
    ok=np.logical_and.reduce(list(stops.values()))
    paired=comparisons(raw)
    mask=['Direct','Random','TwoStage','AO20','Alternating','Joint20','Joint100','Joint']
    rates={m:raw[m].round(9).tolist()for m in mask}
    output=dict(panel=panel,index=index,layout=cfg['layout'],users=cfg['user'],M=cfg['M'],n=n,
                beta=cfg['beta'],gain=cfg['gain'],admission=admission,elapsed=elapsed,
                phase=preliminary,methods=report,raw=rates,paired=paired,
                common_passed=int(ok.sum()),conditional=comparisons({k:y[ok]for k,y in raw.items()})if ok.sum()>=2 else None)
    if refine:
        from supplement import extend
        extra,users=extend((h,g,b,t,q,ids),ao)
        if panel in ('4b','7') and cfg['user']==6:extra['per_user']=users
        output['refinements']=extra
    return output


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--panel',choices=('4a','4b','7','8a','8b','9'),default='4b')
    p.add_argument('--index',type=int,default=6)
    p.add_argument('--samples',type=int,default=TOTAL)
    p.add_argument('--output',type=Path)
    x=p.parse_args()
    q=study(x.panel,x.index,x.samples)
    for m,c in q['methods'].items():
        print(m,c['at_end']['mean'],'SE',c['at_end']['se'],'stopped',c['stopped'],'of',q['admission']['admitted'])
    for m,c in q['refinements']['methods'].items():
        print(m,c['at_end']['mean'],'SE',c['at_end']['se'],'stopped',c['stopped'],'of',q['admission']['admitted'])
    if x.output:
        with x.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)


if __name__=='__main__':main()
