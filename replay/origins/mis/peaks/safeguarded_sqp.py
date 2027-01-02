"""Refine a protected schedule with a fresh angular search before every commit.

Branch continuation supplies cheap correction steps. The actual update must
improve the broader search, with an explicit record of any newly exposed
competitor that also changes the score at the unchanged input phases.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from active_polish import Follow,carry,recover,trust_metric,hints
from exchange_step import state,simplex_subproblem,MIN_DUAL
from floor_steps import signals,certificate
from tangent_step import initial,increment
from ridge_refine import geometry
from peak_model import SIZE,SCALE,read,need,pack,extract,physical
from peak_check import check
from equalize import refine
from tracking import Tracked


def extend(local,y,extra):
    if not extra:
        local.install(y)
        return
    coords=np.vstack((y['angle'],np.array([s['angles']for s in extra])))
    owners=np.r_[y['owner'],[s['target']for s in extra]]
    _,ids=np.unique(np.column_stack((owners,np.round(coords,6))),axis=0,return_index=True)
    local.install(dict(angle=coords[ids],owner=owners[ids]))


def optimize(start,cap=950,wall=None):
    need(start['mode']=='sector' and 'floor'in start['test'],'protected sector input')
    begin=perf_counter()
    x,slots=extract(start)
    old,w,power=initial(start)
    base=np.array(power['minimum']);b=np.array(power['multipliers'])
    anchors=np.array(start['anchors'])
    wide=Tracked(slots,anchors,start.get('promoted',()))
    wide.current=start['test']['active']
    local=Follow(wide)
    y=state(wide,x)
    first=float(SCALE*y['low'])
    radius=.09;warm=[]
    accepted=resets=rejected=exchanges=calls=repairs=corrections=major=pivots=streak=0
    trace=[];changes=[];reason='iteration_cap'
    major=1;best=None
    for i in range(cap+1):
        n=len(y['level']);m=y['low']
        h,T=signals(wide,x,base)
        need(min(h)>=-1.e-9,'restored signal levels')
        J=np.vstack((y['J'],T))
        c=np.r_[y['level']-m,h]
        dual=np.r_[carry(old,y,w),b]
        a,_,count,gap=simplex_subproblem(J,c,np.eye(SIZE),1.,dual,n)
        norm=float(np.linalg.norm(a@J));slack=float(a@c)
        pivots+=count
        record=dict(iteration=i,db=float(SCALE*m),norm=norm,slack=slack,
                    radius=radius,qp_gap=gap,active=int(sum(a[:n]>MIN_DUAL)))
        if i<5 or i%10==0 or i==cap:trace.append(record)
        if best is None or m>best[0]+1.e-10 or (m>best[0]-1.e-10 and norm<best[1]):
            best=(m,norm,x.copy(),certificate(y,a[:n],h,T,a[n:],base),i,record)
        if norm<=3.e-8 and abs(slack)<1.e-9:
            reason='residual'
            break
        if i==cap:break
        if wall is not None and perf_counter()-begin>wall:
            reason='wall_budget'
            break
        if streak>=10:
            reason='limited_model_gain'
            break
        extend(local,y,warm)
        _,_,_,_,_,H,_=increment(local,x,y,a[:n],base,a[n:],decompose=False)
        lam,V,rank=geometry(J,n,a,H)
        M,shift=trust_metric(lam,V,a@J,radius)
        proposal,d,count,qgap=simplex_subproblem(J,c,M,1.,a,n)
        pivots+=count
        length=float(np.linalg.norm(d))
        if length>radius:d*=radius/length
        record.update(rank=rank,negative=int(sum(lam<0.)),shift=shift,
                      minimum_curvature=float(lam[0]),length=length,metric_gap=qgap)
        z,ratio,back,trial,ncalls,ncorr,npiv,j=recover(local,x,base,y,proposal,d,H,norm)
        calls+=ncalls;repairs+=j;corrections+=ncorr;pivots+=npiv
        record.update(local_fraction=ratio,back=back)
        old=y;w=a[:n];b=a[n:]
        if z is None:
            resets+=1;streak+=1
            radius=max(2.e-6,.36*radius)
            continue
        wide.current=hints(y,a[:n])+hints(trial)
        wide.begin()
        full=state(wide,z)
        major+=1
        discovery=wide.check_trials(x,y,a[:n])
        if discovery is not None:
            y=state(wide,x)
            major+=1;exchanges+=1
            changes.append(dict(iteration=i,loss_db=float(SCALE*max(0.,m-y['low']))))
            radius=max(.02,min(.1,radius))
            warm=[];streak=0
            continue
        gain=full['low']-m
        reference=trial['low']-m
        record.update(broad_gain=float(gain*SCALE),local_gain=float(reference*SCALE))
        if gain<max(1.e-15,.04*reference):
            rejected+=1;streak+=1
            extra=hints(full)
            warm=(warm+extra)[-500:]
            radius=max(2.e-6,.58*radius)
            continue
        x=z;y=full;accepted+=1;streak=0
        w=proposal[:n];b=proposal[n:];warm=[]
        if back or ratio<.20 or gain<.5*reference:
            radius=max(2.e-6,.7*radius)
        elif ratio>.60:
            radius=min(.25,1.38*radius)
    m,norm,x,test,chosen,saved=best
    if not any(v['iteration']==chosen for v in trace):
        trace.append(saved)
        trace.sort(key=lambda v:v['iteration'])
    p,t=wide.model.angles(x)
    point,dense=physical(x,slots)
    need(min(np.array(point['desired'])/base)>1.-1.e-9,'feasible checkpoint')
    return dict(mode='sector',source=start['source'],anchors=anchors.tolist(),
            promoted=wide.known,tracked=True,oversampled=True,broad_guard=True,
            initial=first,final=dict(hard_db=float(SCALE*m)),cap=cap,
            accepted=accepted,calls=calls,pivots=pivots,resets=resets,
            exchanges=exchanges,rejected=rejected,iterations=i,broad_searches=major,
            corrections=corrections,power_repairs=repairs,adjustments=changes,
            trace=trace,chosen=chosen,reason=reason,
            edge_fallback=wide.fallback+local.fallback,peak_searches=wide.screened+local.screened,
            test=test,phi=pack(p),theta=pack(t),point=point,dense=dense)


def run(path,cap=950,wall=None):
    z=optimize(read(path),cap,wall)
    z['warm']=path.name
    fixed=None
    if z['test']['gradient']<.001 and z['test']['slack']<2.e-5:
        try:trial=refine(z,45,1.e-8)
        except (np.linalg.LinAlgError,ValueError)as error:z['polish']=str(error)
        else:
            if trial['reason']=='first_order'and trial['test']['gradient']<z['test']['gradient']:
                fixed=trial;z['polish']='first_order'
            else:z['polish']='declined'
    else:z['polish']='far_from_stationary'
    return z,fixed


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('--cap',type=int,default=950)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    step,fixed=run(a.source,a.cap)
    if a.output:a.output.mkdir(parents=True,exist_ok=False)
    for label,q in [('step',step),('fixed',fixed)]:
        if q is None:continue
        report=check(q)
        print(label,q['reason'],report['lower_db'],report['upper_db'],report['certificate'])
        if a.output:
            with (a.output/(label+'.json')).open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)
