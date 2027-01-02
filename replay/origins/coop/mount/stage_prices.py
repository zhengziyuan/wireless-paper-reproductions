"""Guard every fixed-phase AP power step, including intermediate solves.

This diagnostic leaves the original three-start protocol unchanged. Only
a failed numerical gap permits a restart and extra supporting inequalities.
"""
from pathlib import Path
import argparse
import json
import numpy as np

from pointing import need,mount,fields,PROFILES
from solve_mounts import (Channel,Problem,solve,certify,multistart,Prices,
                          cases,banks,SEEDS,pack,METHODS)
from angles import ap_objective,maximize,AO_CAP,AO_TOL,phase_summary
from power import TOL

FOCUS=(('sphere','M006'),('sphere','S079'),('sphere','S086'),('narrow','M066'))


def all_cases():
    nominal=[('sphere',letter+f'{i:03d}',i,cfg)
        for group,letter in [('multi','M'),('single','S')]for cfg,i in banks()[group].items()]
    extra=[(p,key,i,cfg)for p in PROFILES for key,i,cfg in cases()]
    need(len(nominal)==216 and len(extra)==480,'fixed AP grid')
    return nominal+extra


def details(q):
    return dict(feasible=q['value'],upper=q['upper'],gap=q['gap'],closed=q['certified'],
                status=q['solver_status'],steps=q['steps'],
                cuts=q.get('price_correction',{}).get('rounds',0))


def checked(problem,previous,events,seed,index):
    first=solve(problem,start=previous)
    if first['certified']:
        return first
    attempts={'initial':first,'cuts':certify(problem,first)}
    if previous is not None:
        restart=solve(problem)
        attempts['reset']=restart
        if not restart['certified']:
            attempts['reset_cuts']=certify(problem,restart)
    method=max(attempts,key=lambda a:(attempts[a]['certified'],attempts[a]['value']))
    result=attempts[method]
    events.append(dict(seed=seed,step=index,chosen=method,records={a:details(b)for a,b in attempts.items()}))
    need(result['certified'] and result['value']>=first['value']-1.e-8,
         ('uncertified AP block or dropped feasible value',events[-1]))
    need(max(a['value']for a in attempts.values())<=min(a['upper']for a in attempts.values())+1.e-8,
         'compatible brackets')
    return result


def alternate(ch,base,initial,events,seed,history):
    beam=base['v']
    phase=initial.copy()
    last=None
    progress=[];steps=[];gaps=[]
    delta=None
    closed=False
    for it in range(AO_CAP):
        vals=[]
        for i in range(ch.u):
            phase[i],result=maximize(ap_objective(ch,beam,i),phase[i])
            vals.append(result['final'])
            steps.append(result)
        trial=checked(Problem(ch.moments(phase)),last,events,seed,it+1)
        value=trial['value']
        gaps.append(trial['gap'])
        need(value>=min(vals)-1.e-6*max(1.,value),'downlink value after beam update')
        beam=trial['v']
        progress.append(value)
        if last is not None:
            delta=abs(value-last['value'])/max(last['value'],1.e-8)
        last=trial
        if delta is not None and delta<AO_TOL:
            closed=True
            break
    end=max(np.linalg.norm(ap_objective(ch,beam,i)(phase[i])[1])for i in range(ch.u))
    meta=dict(outer=len(progress),converged=closed,relative=delta,progress=progress,
              endpoint_phase_gradient=float(end),max_power_gap=max(gaps),**phase_summary(steps))
    history.append(dict(values=progress,gaps=gaps))
    return last,phase,meta


def recompute(tag,key,idx,cfg):
    raw,rotation=fields(cfg,'sphere')if tag=='sphere'else mount(cfg,tag)
    ch=Channel(cfg,False,raw)
    direct=Channel(cfg,True,raw)
    start=Channel(cfg,False,dict(raw,r=raw['r']*rotation))
    log=Prices();log.case=key
    events=[];history=[]
    with log.installed():
        base=checked(Problem(direct.moments(direct.default)),None,events,-1,0)
        operation=lambda p:alternate(ch,base,p*rotation,events,len(history),history)
        answer,phase,flow=multistart(operation,start,SEEDS)
        out={'AP-AO':pack('AP-AO',answer,phase,flow)}
        need(answer['certified']and all(r['ok']for r in flow['trials']),
             ('phase or solver stop',tag,key,flow))
        if not cfg.single:
            state=ch.moments(phase)
            for j,tts in enumerate((False,True)):
                method=METHODS[j+4]
                problem=Problem(state,state.mr(tts))
                power=certify(problem,solve(problem))
                need(power['certified'],'recomputed PA')
                out[method]=pack(method,power,None,None)
    return dict(profile=tag,key=key,id=idx,settings=cfg.fields(),methods=out,
                events=events,history=history,pricing=log.stats())


def run(focus=False):
    for z in all_cases():
        if not focus or z[:2]in FOCUS:
            yield recompute(*z)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--focus',action='store_true')
    args=parser.parse_args()
    args.output.mkdir(parents=True)
    for z in run(args.focus):
        p=args.output/(z['profile']+'-'+z['key']+'.json')
        with p.open('x',encoding='utf8')as f:
            json.dump(z,f,separators=(',',':'),allow_nan=False)
        print(p.name,len(z['events']),z['methods']['AP-AO']['value'],flush=True)
