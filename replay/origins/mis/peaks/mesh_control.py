"""Measure discrete-grid overfitting at unchanged positions and power floors.

Use one protected continuous phase pair as the initial feasible point. Each
proposed update sees the design scan and the original power constraints.
The dense scan and angular subdivision serve only as independent tests.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from active_polish import recover,trust_metric,carry
from equalize import refine
from exchange_step import state,simplex_subproblem,MIN_DUAL
from floor_steps import signals,certificate
from peak_model import ROOT,Grid,SCALE,SIZE,extract,need,read,pack,physical
from peak_check import check
from ridge_refine import geometry
from tangent_step import increment,initial


def optimize(data,cap=480,wall=None):
    need(data['mode']in ('grid','sector') and 'floor'in data['test'],'protected input')
    begin=perf_counter()
    x,slots=extract(data)
    model=Grid(slots)
    base=np.array(data['test']['floor']['minimum'])
    y=state(model,x)
    score=float(y['low']*SCALE)
    need(abs(score-data['point']['min_db'])<1.e-8,'initial full scan')
    if data['mode']=='grid':
        old,w,floor=initial(data)
        weights=carry(old,y,w);beta=np.array(floor['multipliers'])
    else:
        weights=np.zeros(len(y['level']))
        weights[int(np.argmin(y['level']))]=1.
        beta=np.zeros(9)
    radius=.12
    calls=resets=steps=accepted=repairs=corrections=streak=switches=0
    history=[]
    reason='iteration_cap'
    for i in range(cap+1):
        m=y['low'];n=len(y['level'])
        h,T=signals(model,x,base)
        need(min(h)>=-1.e-9,'preserved per-direction signal')
        c=np.r_[y['level']-m,h];J=np.vstack((y['J'],T))
        a,unit,count,gap=simplex_subproblem(J,c,np.eye(SIZE),1.,np.r_[weights,beta],n)
        steps+=count
        norm=float(np.linalg.norm(a@J));slack=float(a@c)
        row=dict(iteration=i,db=float(SCALE*m),active=int(sum(a[:n]>MIN_DUAL)),
                 norm=norm,slack=slack,radius=radius,qp_gap=gap,qp_pivots=count)
        if i<5 or i%10==0 or i==cap:history.append(row)
        if norm<3.e-8 and abs(slack)<2.e-9:
            reason='residual'
            break
        if i==cap:break
        if wall is not None and perf_counter()-begin>wall:
            reason='wall_budget'
            break
        if streak>=8:
            reason='limited_model_gain'
            break
        _,_,_,_,_,H,_=increment(model,x,y,a[:n],base,a[n:],decompose=False)
        eig,V,rank=geometry(J,n,a,H)
        M,shift=trust_metric(eig,V,a@J,radius)
        proposal,d,num,qgap=simplex_subproblem(J,c,M,1.,a,n)
        steps+=num
        length=float(np.linalg.norm(d))
        if length>radius:d*=radius/length
        row.update(metric_pivots=num,metric_gap=qgap,rank=rank,
                   smallest=float(eig[0]),negative=int(sum(eig<0.)),shift=shift,
                   length=float(np.linalg.norm(d)))
        for fallback in (False,True):
            if fallback:
                # At a change of active set the local curvature metric
                # can be unreliable. Try the unit-metric inequality step.
                switches+=1
                proposal=a
                d=unit*min(1.,radius/max(float(np.linalg.norm(unit)),1.e-16))
            z,fraction,back,next_state,trials,fixes,pivots,rep=recover(
                    model,x,base,y,proposal,d,H,norm)
            calls+=trials;corrections+=fixes;steps+=pivots;repairs+=rep
            if z is not None:break
        row.update(fraction=fraction,back=back,unit_step=fallback)
        if z is None:
            resets+=1;streak+=1
            radius=max(2.e-6,.35*radius)
            weights=a[:n];beta=a[n:]
            continue
        need(next_state['low']>=m-1.e-11,'nondecreasing scanned ratio')
        weights=carry(y,next_state,proposal[:n]);beta=proposal[n:]
        x=z;y=next_state;accepted+=1;streak=0
        if back or fallback or fraction<.2:radius=max(.00001,.68*radius)
        elif fraction>.6:radius=min(.45,1.38*radius)
    if history[-1]['iteration']!=i:history.append(row)
    p,t=model.model.angles(x)
    point,dense=physical(x,slots)
    test=certificate(y,a[:n],h,T,a[n:],base)
    need(abs(point['min_db']-m*SCALE)<1.e-7 and point['min_db']>=score-1.e-8,
         'independent grid check')
    need(min(np.array(point['desired'])/base)>=1.-1.e-9,'retained target floors')
    return dict(mode='grid',source=data['source'],initial=score,final=dict(hard_db=float(SCALE*m)),
        cap=cap,accepted=accepted,resets=resets,calls=calls,pivots=steps,unit_attempts=switches,
        iterations=i,power_repairs=repairs,corrections=corrections,trace=history,reason=reason,
        phi=pack(p),theta=pack(t),point=point,dense=dense,test=test)


def run(source,cap=480,wall=None):
    q=optimize(read(source),cap,wall)
    q['warm']=source.name
    fixed=None
    if q['test']['gradient']<.001 and q['test']['slack']<2.e-5:
        try:t=refine(q,50,1.e-8)
        except (np.linalg.LinAlgError,ValueError)as error:q['polish']=str(error)
        else:
            if t['reason']=='first_order'and t['test']['gradient']<q['test']['gradient']:
                fixed=t;q['polish']='first_order'
            else:q['polish']='declined'
    else:q['polish']='far_from_stationary'
    return q,fixed


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path,nargs='?',default=ROOT/'floor851-fixed.json')
    p.add_argument('--cap',type=int,default=480)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    step,fixed=run(a.source,a.cap)
    if a.output:a.output.mkdir(parents=True,exist_ok=False)
    for label,z in [('step',step),('polished',fixed)]:
        if z is None:continue
        report=check(z)
        print(label,z['reason'],report['grid_db'],report['dense_db'],report['lower_db'],
              report['upper_db'],report['certificate'])
        if a.output:
            with (a.output/(label+'.json')).open('x',encoding='utf8')as f:json.dump(z,f,allow_nan=False)
