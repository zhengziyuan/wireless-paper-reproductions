"""Run the full statistical service solver at predeclared pitch controls."""
import argparse
from pathlib import Path
import json
import numpy as np

from spacing import geometry,protected,summarize,designs,PITCHES,HERE,P,HIGH,need,model,protect
from shared_model import projector,link
from shared_study import METHODS,one,physical,score_sample,pack


def read(f):
    return json.loads(f.read_bytes())


def vector(x):
    return np.asarray(x['real'])+1j*np.asarray(x['imag'])


def rules(folder):
    return summarize([read(folder/f'bound-{mm:04d}.json')for mm in PITCHES])


def solve(mm):
    cfg=geometry(mm)
    C,_=protected(mm)
    bound=protect(C,HIGH,P)
    need(bound['feasible'] and bound['required']<P,'strict residual budget')
    gate=dict(target=HIGH,**bound)
    reference=model(cfg)
    T=projector(reference)
    err=float(np.max(abs(T-projector(reference,160))))
    need(err<1.e-10,'quadrature check')
    result={}
    # Rank starts by the long-term design criterion only. The 1000
    # channel samples below have no role in admission or selection.
    for label in METHODS:
        z=model(cfg,label!='NoRIS')
        records=[one(z,T,gate,label,s)for s in range(50)]
        index=int(np.argmax([q[0]['score']for q in records]))
        summary,p,W,r=records[index]
        result[label]=dict(index=index,score=summary['score'],phase=pack(p),W=pack(W),
                 sinr=r.tolist(),trials=[v[0]for v in records])
    draws=link(cfg,0,1000)
    for label,q in result.items():
        q['mc']=score_sample(draws,label,vector(q['phase']),vector(q['W']),15,HIGH)
    return dict(mm=mm,U=1,K=15,target=HIGH,watts=P,starts=50,error=err,designs=result)


def verify(q):
    mm=q['mm']
    cfg=geometry(mm)
    need((q['U'],q['K'],q['target'],q['watts'],q['starts'])==(1,15,HIGH,P,50),'case 13')
    need(set(q['designs'])==set(METHODS) and 0<=q['error']<1.e-10,'all methods')
    draws=link(cfg,0,1000)
    summary=[];base=None
    for label in METHODS:
        d=q['designs'][label]
        trials=d['trials']
        need([t['seed']for t in trials]==list(range(50)),'50 starts')
        for t in trials:
            stop=(t['active_gap']<=1.e-5 and t['phase_norm']<=1.e-6 and
                  (label!='AO' or (t['change'] is not None and t['change']<1.e-4)))
            need(stop==t['stopped'] and t['power_error']<1.e-7 and
                 t['protection_margin']>=-1.e-8,'physical return and stopping conditions')
        i=int(np.argmax([t['score']for t in trials]))
        need(i==d['index'],'long-term selection')
        phase=vector(d['phase']);W=vector(d['W'])
        need(W.shape==(16,16) and abs(np.vdot(W,W)-P)<1.e-7 and
             phase.shape==(25,) and max(abs(abs(phase)-1.))<1.e-10,'power and phases')
        value,r=physical(model(cfg,label!='NoRIS'),phase,W)
        need(min(r[:15])>=HIGH-1.e-8 and max(abs(value-d['score']),abs(value-trials[i]['score']),
              max(abs(r-d['sinr'])))<1.e-7,'protected service and physical rates')
        mc=score_sample(draws,label,phase,W,15,HIGH)
        for k,a in mc.items():
            need(np.max(abs(np.array(a)-d['mc'][k]))<1.e-7,'independent draw replay')
        samples=np.array(mc['samples'])
        if base is None:base=samples
        diff=samples-base
        summary.append(dict(mm=mm,method=label,chosen=i,all_stopped=sum(r['stopped']for r in trials),
              chosen_stopped=int(trials[i]['stopped']),min_protected=min(r[:15]),
              moment_rate=value,mean_rate=mc['mean'],rate_se=mc['se'],
              paired_gain=diff.mean(),paired_se=diff.std(ddof=1)/np.sqrt(1000.),
              protected_outage_max=max(mc['outage'])))
    return summary


def all_cases(folder):
    return [solve(t)for t in designs(rules(folder))]


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bounds',type=Path,default=HERE)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    choices=designs(rules(a.bounds))
    if a.output:a.output.mkdir(parents=True)
    for mm in choices:
        name=f'layout-{mm:04d}.json'
        if a.output:
            d=solve(mm)
            (a.output/name).write_text(json.dumps(d,allow_nan=False),encoding='utf8')
        else:d=read(HERE/name)
        for row in verify(d):print(row)
