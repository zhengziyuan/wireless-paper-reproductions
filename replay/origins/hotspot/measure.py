"""Paired timing of the two surface optimizers on the 20 dB ring experiment."""
from pathlib import Path
import argparse
import json
import sys
import os
import time
import numpy as np
import scipy
from channel import need,TOTAL
from transfer import parameters,describe,generate,limits
from instant_solver import run
from instant_study import LIMIT
from alternating import alternate
from trust_phase import solve

HERE=Path(__file__).resolve().parent
TRIALS=3


def benchmark(u):
    cfg=parameters('4b',u)
    pars=describe(cfg)
    baseline=json.loads((HERE/'transferred'/f'case-{5+u:02}.json').read_bytes())
    need(baseline['description']==pars and baseline['n']==TOTAL,'different operating point')
    items=[]
    cpu=time.process_time
    with limits(pars['watts'],pars['threshold']):
        (h,g,b,t,p),ids,gate=generate(cfg,TOTAL)
        need(len(ids)==TOTAL and gate['excluded']==[],'full batch')
        # One full method call per measurement. Alternate the execution order.
        for repeat in range(TRIALS):
            order=['Trust','Alternating']
            if (repeat+u)%2:order.reverse()
            for slot,key in enumerate(order):
                start=time.perf_counter()
                c0=cpu()
                if key=='Alternating':
                    z=alternate(h,g,b,t,p,timer=cpu)
                    phase=z['phase_time']
                else:
                    a=cpu()
                    theta,test=solve(h,g,b,t)
                    phase=cpu()-a
                    z=run(h,g,b,theta,p,'Random',iterations=LIMIT)
                    z['stopped']&=test['stopped']
                total=cpu()-c0
                wall=time.perf_counter()-start
                need(0<phase<=total and wall>0,'clock')
                need(z['stopped'].sum()==baseline['methods'][key]['stops'],'stop mask')
                error=float(np.max(abs(z['rates'].sum(axis=1)-baseline['raw'][key])))
                need(error<2.e-7,'timed scores')
                items.append(dict(method=key,repeat=repeat,order=slot,total=total,phase=phase,
                                  elapsed=wall,max_difference=error))
        log=dict(users=u,n=TOTAL,records=items)
        if u==6:
            # The 120-cycle trace has a separate scope and never enters Fig. 3.
            z=alternate(h,g,b,t,p,cap=120)
            traj=z['path']
            need(np.max(abs(traj[:,100]-baseline['raw']['Alternating']))<2.e-7,'step 100')
            need(np.max(abs(traj[:,20]-baseline['raw']['AO20']))<2.e-7,'step 20')
            log.update(trace=traj.mean(axis=0).tolist(),
                trace_se=(traj.std(axis=0,ddof=1)/np.sqrt(TOTAL)).tolist(),
                step_histogram=np.bincount(z['steps'],minlength=121).tolist(),
                stops120=int(sum(z['stopped'])),
                step100_difference=float(np.max(abs(traj[:,100]-baseline['raw']['Alternating']))))
        return log


def environment():
    return dict(system=sys.platform,python=sys.version.split()[0],numpy=np.__version__,
        scipy=scipy.__version__,cpu_clock=time.get_clock_info('process_time').implementation,
        thread_limits={k:os.environ.get(k)for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS',
            'MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')})


def review(records):
    need([q['users']for q in records]==list(range(1,7)),'timing coverage')
    rows=[]
    for q in records:
        need(q['n']==1000 and len(q['records'])==2*TRIALS,'repetitions')
        for i in range(TRIALS):
            v=[r for r in q['records']if r['repeat']==i]
            need({r['order']for r in v}=={0,1} and {r['method']for r in v}=={'Trust','Alternating'},'paired order')
            for r in v:
                need(0<r['phase']<=r['total'] and r['elapsed']>0 and 0<=r['max_difference']<2.e-7,'timed record')
        for key in ('Trust','Alternating'):
            for field in ('total','phase','elapsed'):
                ms=np.array([r[field]for r in q['records']if r['method']==key])*1000/q['n']
                rows.append(dict(users=q['users'],method=key,component=field,
                    runs=TRIALS,mean=float(ms.mean()),minimum=float(min(ms)),maximum=float(max(ms)),
                    unit='ms/channel'))
    t=records[-1]
    need(len(t['trace'])==len(t['trace_se'])==121 and min(np.diff(t['trace']))>=-1.e-11,'trajectory')
    need(sum(t['step_histogram'])==1000 and 0<=t['stops120']<=1000,'steps')
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--users',type=int,choices=range(1,7))
    a=p.parse_args()
    if a.users:
        print(environment())
        print(benchmark(a.users))
    else:
        rows=review(json.loads((HERE/'duration.json').read_bytes())['trials'])
        for row in rows:print(row)
