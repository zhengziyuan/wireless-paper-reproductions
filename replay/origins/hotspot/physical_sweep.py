"""Optimization under a physical panel model with recovered feed locations."""
import time
import json
import argparse
from pathlib import Path
import numpy as np
from channel import need,TOTAL
from transfer import grid,parameters,describe,generate,limits
from instant_study import stats,pack,LIMIT
from instant_solver import run
from alternating import alternate
from trust_phase import solve
from joint import joint

HERE=Path(__file__).resolve().parent
BASIC=('Direct','Random','Trust','Alternating','Joint')


def samples(a,ids):
    s=[]
    for j in (0,min(17,len(ids)-1)):
        s.append(dict(draw=int(ids[j]),angles=a['theta'][j].tolist(),weights=a['weights'][j].tolist(),
            prices=a['prices'][j].tolist(),beam=pack(a['W'][j]),rates=a['rates'][j].tolist(),
            gap=float(a['gap'][j]),angle=float(a['angle'][j])))
    return s


def solve_stage(h,g,b,t,p,c):
    phase,report=solve(h*c,g*c,b,t)
    z=run(h,g,b,phase,p,'Random',iterations=LIMIT)
    active=z['stopped'].copy()
    z['stopped']&=report['stopped']
    z['blocked']|=report['blocked']
    z['phase']=dict(scale=c,mean_steps=float(report['steps'].mean()),
        max_norm=float(report['raw'].max()),curvature=float(report['curvature'].max()),
        active_pass=int(sum(active)),phase_pass=int(sum(report['stopped'])))
    return z


def experiment(panel,index,n=TOTAL):
    need((panel,index)in grid(),'use 8a index 4 for 9 index 7 and archive 4a index 6 for scale index 7')
    cfg=parameters(panel,index)
    info=describe(cfg)
    with limits(info['watts'],info['threshold']):
        (h,g,b,t,p),ids,admit=generate(cfg,n)
        raw={};summary={};times={}
        methods=BASIC if panel=='scale' else (*BASIC,'Normalized')
        users={}
        for key in methods:
            before=time.perf_counter()
            if key=='Alternating':
                z=alternate(h,g,b,t,p)
                raw['AO20']=z['path'][:,20]
            elif key=='Joint':
                z=joint(h,g,b,t,p,LIMIT)
            elif key in ('Trust','Normalized'):
                z=solve_stage(h,g,b,t,p,1. if key=='Trust' else np.sqrt(info['watts']/25.))
            else:
                z=run(h,g,b,t,p,key,iterations=LIMIT)
            times[key]=time.perf_counter()-before
            raw[key]=z['path'][:,-1]
            need(np.max(abs(z['rates'].sum(axis=1)-raw[key]))<1.e-7,'physical scores')
            pending=~z['stopped']
            summary[key]=dict(samples=samples(z,ids),mean=stats(raw[key]),
                user=z['rates'].mean(axis=0).tolist(),silent=(z['rates']<1.e-7).mean(axis=0).tolist(),
                min_margin=float(z['margin'].min()),max_error=float(abs(z['power']-info['watts']).max()),
                stops=int(sum(z['stopped'])),blocked=ids[z['blocked']].tolist(),
                limited=ids[pending&~z['blocked']].tolist(),gap=float(z['gap'].max()),
                angle=float(z['angle'].max()),steps=float(z['steps'].mean()),
                evaluations=float(z['evaluations'].mean()),phase=z.get('phase'))
            if panel in ('4a','4b')and index==6:
                users[key]=z['rates'].round(9).tolist()
                if key=='Alternating':users['AO20']=z['at20'].round(9).tolist()
                summary[key]['mean_path']=z['path'].mean(axis=0).tolist()
        return dict(panel=panel,index=index,n=n,description=info,admission=admit,seconds=times,
                    methods=summary,raw={k:v.round(9).tolist()for k,v in raw.items()},users=users)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',type=int,default=11,choices=range(len(grid())))
    p.add_argument('--draws',type=int,default=1000)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    q=experiment(*grid()[a.case],a.draws)
    print(q['panel'],q['index'],q['admission'])
    for k,m in q['methods'].items():print(k,m['mean']['mean'],m['stops'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:
            json.dump(q,f,allow_nan=False)
