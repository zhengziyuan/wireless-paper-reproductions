"""Local max-min SQP with periodic full angular exchanges and normal recovery.

Reuse local stationary branches between full scans. Correct all newly tight
inequalities after a step and regularize the reduced Hessian by a trust shift.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from peak_model import N,SIZE,SCALE,physical,pack,extract,read,need
from moving_peaks import RAD,moments
from robust_angles import EdgeSearch
from tracking import Tracked
from tangent_step import increment,initial
from exchange_step import state,active,simplex_subproblem,MIN_DUAL
from floor_steps import signals,restore,certificate
from ridge_refine import geometry
from equalize import refine
from peak_check import check


class Follow(EdgeSearch):
    """Track stationary rays from a periodic broad search."""
    def __init__(self,wide):
        # Reuse the immutable array and placement geometry.
        self.__dict__.update(vars(wide))
        self.screened=0
        self.fallback=0

    def install(self,y):
        points=y['angle']*RAD
        target=y['owner']
        owners=[];angles=[];blocks=[]
        for k,_,b in self.rect:
            mask=(target==k)&np.all(points>=b[:2]-1.e-10,axis=1)&np.all(points<=b[2:]+1.e-10,axis=1)
            if np.any(mask):
                owners.extend([k]*int(mask.sum()))
                angles.extend(np.clip(points[mask],b[:2],b[2:]))
                blocks.extend([b]*int(mask.sum()))
        self.targets_used=np.asarray(owners)
        self.location=np.asarray(angles)
        self.bounds=np.asarray(blocks)
        need(len(owners)>=len(y['owner']),'local branches')

    def seed_candidates(self,w):
        owner=self.targets_used
        z=moments(self.location,w[owner].reshape(-1,20,20),False)
        levels=np.zeros(len(w))
        np.maximum.at(levels,owner,np.exp(.25*z))
        return owner,self.location,self.bounds,levels


def trust_metric(lam,V,g,radius):
    """Choose a scalar shift by a norm constraint on the reduced step."""
    c=V.T@g
    shift=max(0.,2.e-7-lam[0])
    if np.linalg.norm(c/(lam+shift))>radius:
        low=shift;high=shift+np.linalg.norm(c)/radius+1.e-12
        for _ in range(38):
            mid=.5*(low+high)
            if np.linalg.norm(c/(lam+mid))>radius:low=mid
            else:high=mid
        shift=high
    M=(V*(1./(lam+shift)))@V.T
    return .5*(M+M.T),float(shift)


def carry(old,y,a):
    k=np.flatnonzero(a>MIN_DUAL)
    index=active(old,y,k)
    ok=index>=0
    w=np.zeros(len(y['level']))
    np.add.at(w,index[ok],a[k[ok]])
    return w


def recover(model,x,base,y,a,d,H,norm):
    """Resolve all near-active rows at the proposal using a proximal QP."""
    m=y['low'];n=len(y['level'])
    first=y['J']@d
    curvature=float(d@H@d)
    calls=repairs=corrections=pivots=0
    for back in range(5):
        scale=.5**back
        pred=float(min(y['level']-m+scale*first)-.5*scale**2*curvature)
        if pred<=2.e-15:continue
        distance=float(np.linalg.norm(d))*scale
        z=x+scale*d
        old=y;alpha=a[:n];beta=a[n:]
        best=None
        for loop in range(4):
            # Correct the floors even when the linearization misses them.
            z,steps,minimum=restore(model,z,base)
            repairs+=steps
            if minimum< -1.e-10:break
            v=state(model,z);calls+=1
            gain=v['low']-m
            if gain>=.04*pred and (best is None or gain>best[1]):
                best=(z.copy(),float(gain),v)
                if gain>=.75*pred:break
            if loop==3:break
            h,T=signals(model,z,base)
            w=carry(old,v,alpha)
            J=np.vstack((v['J'],T))
            c=np.r_[v['level']-v['low'],h]
            step=min(1.,max(.003,.08*distance/max(1.e-8,norm)))
            u,s,count,gap=simplex_subproblem(J,c,np.eye(SIZE),step,np.r_[w,beta],len(w))
            pivots+=count
            # Skip overlarge corrections and retry at a shorter step.
            if np.linalg.norm(s)>.65*distance or gap>1.e-6:break
            z=z+s
            corrections+=1
            old=v;alpha=u[:len(w)];beta=u[len(w):]
        if best is not None:
            return best[0],best[1]/pred,back,best[2],calls,corrections,pivots,repairs
    return None,0.,back,None,calls,corrections,pivots,repairs


def hints(y,a=None):
    if a is None:indices=np.flatnonzero(y['level']<y['low']+.005)
    else:indices=np.flatnonzero(a>MIN_DUAL)
    return [dict(target=int(y['owner'][i]),angles=y['angle'][i].tolist())for i in indices]


def optimize(start,cap=660,period=7,wall=None):
    need(start['mode']=='sector'and 'floor'in start['test'],'protected continuous record')
    begin=perf_counter()
    x,slots=extract(start)
    center=x.copy()
    need(cap>0 and period>0,'search limits')
    old,w,power=initial(start)
    base=np.array(power['minimum'])
    b=np.array(power['multipliers'])
    anchors=np.array(start['anchors'])
    wide=Tracked(slots,anchors,start.get('promoted',()))
    wide.current=start['test']['active']
    local=Follow(wide)
    radius=.20
    updates=resets=calls=repairs=corrections=major=pivots=attempts=0
    streak=0
    stop='iteration_cap'
    history=[];changes=[]
    force=True;best=None;last=-np.inf
    for i in range(cap+2):
        due=wall is not None and perf_counter()-begin>wall
        full=force or due or i>=cap or i%period==0 or np.linalg.norm(x-center)>.40
        force=False
        instance=wide if full else local
        y,J,h,c,dual,H,_=increment(instance,x,old,w,base,b,decompose=False)
        m=y['low'];n=len(y['level'])
        if i==0:first=float(SCALE*m)
        if full:
            local.install(y)
            center=x.copy()
            major+=1
        if m<last-1.e-10:
            changes.append(dict(iteration=i,loss_db=float((last-m)*SCALE),full=bool(full)))
        last=m
        a,_,count,gap=simplex_subproblem(J,c,np.eye(SIZE),1.,dual,n)
        norm=float(np.linalg.norm(a@J));slack=float(a@c)
        pivots+=count
        record=dict(iteration=i,full=bool(full),db=float(SCALE*m),norm=norm,slack=slack,
                    radius=radius,qp_gap=gap,active=int(sum(a[:n]>MIN_DUAL)))
        if full or i<4 or i%10==0:history.append(record)
        if full and (best is None or m>best[0]+1.e-10 or (abs(m-best[0])<=1.e-10 and norm<best[1])):
            best=(m,norm,x.copy(),certificate(y,a[:n],h,J[n:],a[n:],base),i)
        if norm<5.e-8 and abs(slack)<1.e-9:
            if full:
                stop='residual'
                break
            force=True
        if full and (i>=cap or due or streak>=5):
            if due:stop='wall_budget'
            elif streak>=5:stop='limited_model_gain'
            break
        old=y;w=a[:n];b=a[n:]
        if force:continue
        lam,V,rank=geometry(J,n,a,H)
        M,shift=trust_metric(lam,V,a@J,radius)
        trial,d,count,tgap=simplex_subproblem(J,c,M,1.,a,n)
        pivots+=count
        length=float(np.linalg.norm(d))
        if length>radius:d*=radius/length
        record.update(rank=rank,minimum_curvature=float(lam[0]),shift=shift,
                      negative=int(sum(lam<0.)),predicted_norm=length,metric_gap=tgap)
        z,ratio,back,v,ncalls,ncorr,npiv,fix=recover(local,x,base,y,trial,d,H,norm)
        calls+=ncalls;repairs+=fix;corrections+=ncorr;pivots+=npiv
        attempts+=1
        record.update(fraction=ratio,back=back)
        wide.current=hints(y,a[:n])
        if z is None:
            resets+=1;streak+=1;force=True
            radius=max(1.e-6,.3*radius)
            continue
        wide.current+=hints(v)
        x=z;w=trial[:n];b=trial[n:]
        local.install(v)
        updates+=1;streak=0
        if back or ratio<.2:radius=max(1.e-5,.65*radius)
        elif ratio>.62:radius=min(.6,1.45*radius)
    m,norm,x,test,chosen=best
    p,t=wide.model.angles(x)
    point,dense=physical(x,slots)
    need(min(np.array(point['desired'])/base)>1.-1.e-9,'protected candidate')
    return dict(mode='sector',source=start['source'],anchors=anchors.tolist(),
            promoted=wide.known,tracked=True,oversampled=True,
            initial=first,final=dict(hard_db=float(SCALE*m)),cap=cap,period=period,
            accepted=updates,calls=calls,pivots=pivots,resets=resets,attempts=attempts,
            iterations=i,broad_searches=major,corrections=corrections,power_repairs=repairs,
            adjustments=changes,trace=history,chosen=chosen,reason=stop,
            edge_fallback=wide.fallback+local.fallback,peak_searches=wide.screened+local.screened,
            test=test,phi=pack(p),theta=pack(t),point=point,dense=dense)


def run(path,cap=660,period=7,wall=None):
    z=optimize(read(path),cap,period,wall)
    z['warm']=path.name
    q=None
    if z['test']['gradient']<.001 and z['test']['slack']<2.e-5:
        try:trial=refine(z,45,1.e-8)
        except (np.linalg.LinAlgError,ValueError)as e:z['polish']=str(e)
        else:
            if trial['reason']=='first_order' and trial['test']['gradient']<z['test']['gradient']:
                q=trial;z['polish']='first_order'
            else:z['polish']='declined'
    else:z['polish']='far_from_stationary'
    return z,q


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('--cap',type=int,default=660)
    p.add_argument('--period',type=int,default=7)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    z,point=run(a.source,a.cap,a.period)
    if a.output:a.output.mkdir(parents=True,exist_ok=False)
    for label,q in [('step',z),('fixed',point)]:
        if q is None:continue
        v=check(q)
        print(label,q['reason'],v['lower_db'],v['upper_db'],v['certificate'])
        if a.output:
            with (a.output/(label+'.json')).open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)
