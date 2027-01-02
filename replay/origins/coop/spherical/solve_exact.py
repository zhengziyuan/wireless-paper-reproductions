"""Optimize the same paper controls with finite distances on all paths.

The solver reads only program sources and constructs the original starting
commands before the first update. It never reads earlier states or curves.
Use --first 0 --stop 216 for all configurations.
"""
from pathlib import Path
import argparse
import time

from dense_links import HERE,channels,FullProblem,phase_block,np,need
from stage_prices import checked,Prices
from angles import maximize,mr_objective,AO_TOL,AO_CAP,phase_summary
from wave_solve import multistart,pack,SEEDS,METHODS,ARCH,POWER,codes,write_group


class Record:
    def __init__(self):
        self.events=[]
        self.log=[]
        self.trials=0

    def begin(self):
        self.trials+=1
        return self.trials-1

    def transmit(self,problem,seed,step,previous=None):
        value=checked(problem,previous,self.events,seed,step)
        self.log.append([seed,step,value['value'],value['gap']])
        return value

    def output(self):
        return dict(events=self.events,power=self.log)


def alternating(ch,base,v,book):
    beam=base['v']
    phase=v.copy()
    last=None
    seed=book.begin()
    values=[];tasks=[];checks=[]
    delta=None
    closed=False
    for j in range(AO_CAP):
        group=[]
        for u in range(ch.u):
            phase[u],item=maximize(phase_block(ch,beam,u),phase[u])
            group.append(item['final'])
            tasks.append(item)
        trial=book.transmit(FullProblem(ch.moments(phase)),seed,j+1,last)
        y=trial['value']
        need(y>=min(group)-1.e-6*max(1.,y),'fixed-command power step')
        beam=trial['v']
        values.append(y);checks.append(trial['gap'])
        if last is not None:delta=abs(y-last['value'])/max(last['value'],1.e-8)
        last=trial
        if delta is not None and delta<AO_TOL:
            closed=True
            break
    grad=max(float(np.linalg.norm(phase_block(ch,beam,u)(phase[u])[1]))for u in range(ch.u))
    meta=dict(outer=len(values),converged=closed,relative=delta,progress=values,
              endpoint_phase_gradient=grad,max_power_gap=max(checks),**phase_summary(tasks))
    return last,phase,meta


def two_phase(ch,tts,base,v,book):
    """Keep the two power refreshes and the smoothing ladder of the reference."""
    seed=book.begin()
    phase,first=maximize(mr_objective(ch,base['v'],tts,1.),v.copy())
    steps=[first]
    def refresh(k):
        state=ch.moments(phase)
        return book.transmit(FullProblem(state,state.mr(tts)),seed,k)
    mid=refresh(1)
    mu=1.
    while mu>=.001:
        phase,step=maximize(mr_objective(ch,mid['v'],tts,mu),phase)
        steps.append(step)
        mu*=.5
    answer=refresh(2)
    meta=dict(refresh=mid['value'],max_power_gap=max(mid['gap'],answer['gap']),
              progression=[r['final']for r in steps],**phase_summary(steps))
    return answer,phase,meta


def solve_case(index):
    category,idx,cfg=codes()[index]
    key=('S'if cfg.single else 'M')+format(idx,'03d')
    ch,direct,start,rotation=channels(cfg)
    dummy=direct.moments(direct.default)
    results={};journal={}
    guarded=Prices();guarded.case=key
    with guarded.installed():
        for k,tts in enumerate((None,False,True)):
            if cfg.single and tts is False:continue
            method='AP-AO'if k==0 else METHODS[k+5]
            log=Record()
            base=log.transmit(FullProblem(dummy,None if k==0 else dummy.mr(tts)),-1,0)
            if not cfg.single:
                results[POWER[k]]=pack(POWER[k],base,None,None)
            if k==0:
                operation=lambda p:alternating(ch,base,p*rotation,log)
            else:
                if not cfg.single:
                    pa=METHODS[k+3]
                    power=log.transmit(FullProblem(held,held.mr(tts)),-1,1)
                    results[pa]=pack(pa,power,None,None)
                operation=lambda p:two_phase(ch,tts,base,p*rotation,log)
            best,command,summary=multistart(operation,start,SEEDS)
            if k==0:held=ch.moments(command)
            results[method]=pack(method,best,command,summary)
            journal[method]=log.output()
    need(set(results)==set(ARCH if cfg.single else METHODS),'complete methods')
    return dict(id=idx,key=key,settings=cfg.fields(),profile='exact',attempts=SEEDS,
                methods=results,history=journal,prices=guarded.stats())


def search(first,stop,seconds=None):
    need(0<=first<stop<=216,'range')
    t=time.monotonic()
    for index in range(first,stop):
        yield solve_case(index)
        if seconds is not None and time.monotonic()-t>seconds:break


def store(folder,records):
    for label in ('single','multi'):
        items=[z for z in records if label==('single' if z['settings']['single']else 'multi')]
        if items:write_group(folder,label,items)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--stop',type=int,default=1)
    args=p.parse_args()
    all_rows=[]
    for item in search(args.first,args.stop):
        print(item['key'],item['methods']['AP-AO']['value'],flush=True)
        all_rows.append(item)
    store(args.directory,all_rows)
