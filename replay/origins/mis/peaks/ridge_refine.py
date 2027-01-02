"""Preserve active tangent curvature while recovering the per-target floors."""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from scipy.linalg import qr,eigh
from peak_model import SIZE,SCALE,Grid,extract,physical,read,need,pack,witnesses
from exchange_step import simplex_subproblem,MIN_DUAL
from tangent_step import increment,initial,propose
from floor_steps import certificate
from ridge_search import RidgeSearch
from peak_check import check


def geometry(J,n,a,H):
    """Tangent for equal ratio changes and zero change at binding floors."""
    use=np.flatnonzero(a[:n]>1.e-9)
    use=np.delete(use,np.argmax(a[use]))
    fixed=n+np.flatnonzero(a[n:]>1.e-9)
    C=np.vstack((J[use]-a[:n]@J[:n],J[fixed]))
    rank=0
    if len(C):
        basis,R,_=qr(C.T,mode='economic',pivoting=True,check_finite=False)
        rank=int(np.count_nonzero(abs(np.diag(R))>1.e-9))
        Q=basis[:,:rank]
        X=H@Q
        # Project B onto the common tangent without explicitly building
        # a null-space basis. Unit metric on the removed normal directions.
        U=X@Q.T
        H=H-U-U.T+(Q@(Q.T@X+np.eye(rank)))@Q.T
    lam,V=eigh(.5*(H+H.T),check_finite=False,driver='evd')
    return lam,V,rank


def solve(start,preflight,cap,wall=None,fine=False,track=False):
    begin=perf_counter()
    old,w,power=initial(start)
    x,slots=extract(start)
    grid=start['mode']=='grid'
    anchors=[q['angle']for q in preflight['peaks']]
    if track:
        from tracking import Tracked
        model=Tracked(slots,anchors)
    elif fine:
        from fine_peaks import FineSearch
        model=FineSearch(slots,anchors)
    else:model=Grid(slots)if grid else RidgeSearch(slots,anchors)
    if power is None:
        base=None;b=np.zeros(0)
    else:
        base=np.asarray(power['minimum']);b=np.asarray(power['multipliers'])
    accepted=calls=resets=repairs=pivots=corrections=0
    trace=[];reason='iteration_cap'
    last=-np.inf;radius=.3;damping=.02;consecutive=0
    revised=[];discoveries=0
    for i in range(cap+1):
        y,J,h,c,dual,H,_=increment(model,x,old,w,base,b,decompose=False)
        n=len(y['level'])
        m=y['low']
        if m<last-1.e-9 and track:
            revised.append(dict(iteration=i,loss_db=float(SCALE*(last-m))))
        else:need(m>=last-1.e-9,'working minimum')
        if i==0:
            first=float(m*SCALE)
            require_low=preflight['grid_db']if grid else preflight['lower_db']
            need(first>=require_low-1.e-8,'initial enclosure')
        last=m
        a,d,steps,gap=simplex_subproblem(J,c,np.eye(SIZE),1.,dual,n)
        pivots+=steps
        norm=float(np.linalg.norm(a@J));slack=float(a@c)
        if i<5 or i%10==0 or i==cap:
            info=dict(iteration=i,db=float(m*SCALE),norm=norm,slack=slack,qp_gap=gap,
                    active=int(sum(a[:n]>MIN_DUAL)),floors=int(sum(a[n:]>MIN_DUAL)),
                    radius=radius,damping=damping,pivots=steps)
            trace.append(info)
        else:info={}
        if norm<2.e-7 and abs(slack)<1.e-8:
            reason='residual'
            break
        if i==cap:break
        if wall is not None and perf_counter()-begin>wall:
            reason='wall_budget'
            break
        lam,V,rank=geometry(J,n,a,H)
        damping=max(damping,.25*norm/radius,5.e-7)
        M=(V*(1./np.maximum(lam,damping)))@V.T
        trial,d,count,error=simplex_subproblem(J,c,.5*(M+M.T),1.,a,n)
        pivots+=count
        length=float(np.linalg.norm(d))
        info.update(rank=rank,negative=int(np.sum(lam<0.)),eigenvalue=float(lam[0]),
                    metric_pivots=count,metric_gap=error,length=length)
        d*=min(1.,radius/max(length,1.e-16))
        if track:model.begin()
        z,back,ratio,evaluations,j,fix=propose(model,x,y,J,trial,h,d,base)
        calls+=evaluations;repairs+=j
        old=y;w=trial[:n];b=trial[n:]
        info.update(back=back,actual_fraction=ratio,corrected=fix)
        if track and model.check_trials(x,y,a[:n])is not None:
            # A proposed ray exposes a better opponent even at x. Retain
            # the current phases, add the rival, and solve the new model.
            discoveries+=1
            radius=max(.05,radius)
            damping=min(.04,damping)
            consecutive=0
            continue
        if z is None:
            if consecutive>=3 or resets>=15:
                reason='limited_model_gain'
                break
            damping=min(2.,max(.01,3.*damping))
            radius=max(.0001,radius*.35)
            resets+=1;consecutive+=1
            continue
        x=z;accepted+=1;consecutive=0
        corrections+=int(fix)
        if back or ratio<.25:
            damping=min(1.,1.65*damping)
            radius=max(.0005,.65*radius)
        elif ratio>.55:
            radius=min(.9,1.32*radius)
            damping=max(5.e-7,.55*damping)
    if base is None:
        test=witnesses(dict(y,weight=a,grad=a@J))
    else:test=certificate(y,a[:n],h,J[n:],a[n:],base)
    p,t=model.model.angles(x)
    point,dense=physical(x,model.slots)
    if base is not None:need(min(np.array(point['desired'])/base)>1.-1.e-9,'retained powers')
    if grid:need(abs(point['min_db']-SCALE*m)<1.e-7,'finite scan')
    result=dict(source=start['source'],mode=model.mode,cap=cap,initial=first,
         final=dict(hard_db=float(SCALE*m)),test=test,point=point,dense=dense,anchors=anchors,
         phi=pack(p),theta=pack(t),accepted=accepted,calls=calls,pivots=pivots,
         resets=resets,corrections=corrections,power_repairs=repairs,reason=reason,trace=trace,
         edge_fallback=getattr(model,'fallback',0),peak_searches=getattr(model,'screened',0),
         extra_starts=getattr(model,'extra_starts',0))
    if track:
        result.update(tracked=True,adjustments=revised,exchanges=discoveries,
                      promoted=model.known,profiles=model.profiles)
    return result


def improve(path,cap,wall=None,fine=False,track=False):
    start=read(path)
    before=check(start,.001)
    candidate=solve(start,before,cap,wall,fine,track)
    if fine or track:candidate['oversampled']=True
    candidate['warm']=path.name
    after=check(candidate,.001)
    if start['mode']=='grid':
        keep=after['grid_db']>=before['grid_db']-1.e-9
    else:keep=after['lower_db']>=before['upper_db']
    candidate['larger_peak_ratio']=bool(keep)
    return candidate,before,after


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('--cap',type=int,default=600)
    p.add_argument('--output',type=Path)
    p.add_argument('--fine',action='store_true')
    p.add_argument('--track',action='store_true')
    a=p.parse_args()
    q,before,after=improve(a.source,a.cap,fine=a.fine,track=a.track)
    print(q['reason'],q['larger_peak_ratio'],q['test']['gradient'],q['test']['slack'])
    print(before['lower_db'],before['upper_db'],after['lower_db'],after['upper_db'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)
