"""Injective echo scheduling, coherent phase initialization and free refinement."""
from pathlib import Path
import argparse
import numpy as np
from scipy.optimize import linear_sum_assignment
from aperture import HERE,need,pack,unpack
from sensing import Echo,chirp,targets
from sense_grid import cases,KINDS
from second_pass import accelerate
from maximin import stationarity

DB=10./np.log(10.)
MATCH_STEPS=24
FIXED=120
FREE=750


def assignment(cost):
    a,b=linear_sum_assignment(cost)
    if len(a)!=len(cost):return None
    need(np.all(a==np.arange(len(a)))and len(np.unique(b))==len(a),'one offset per look')
    return b


def bottleneck(q):
    """Maximize the weakest assigned level and break ties by the sum."""
    k,n=q.shape
    need(n>=k and np.isfinite(q).all(),'matching dimensions')
    values=np.unique(q)
    lo=0;hi=len(values)
    while hi-lo>1:
        mid=(hi+lo)//2
        r=assignment((q<values[mid]).astype(float))
        if min(q[np.arange(k),r])>=values[mid]:
            lo=mid
        else:
            hi=mid
    y=assignment(np.where(q>=values[lo],-q,np.inf))
    need(min(q[np.arange(k),y])==values[lo],'bottleneck optimum')
    if hi<len(values):
        t=assignment((q<values[hi]).astype(float))
        need(min(q[np.arange(k),t])<values[hi],'no higher matching')
    return y


def branches(model,x):
    """One distance-based and two field-based matching rules."""
    d=model.first[0]-model.second[0]
    g=np.indices((d+1,d+1)).reshape(2,-1).T
    detector=model.fields(*model.angles(x))
    proposals=[
        ('nearest',assignment(np.sum((g[None,:,:]-d*model.direction[:,None,:])**2,axis=2))),
        ('bottleneck',bottleneck(model.payout(detector))),
        ('amplitude',bottleneck(abs(detector)))]
    unique={}
    for rule,idx in proposals:
        unique.setdefault(tuple(idx.tolist()),rule)
    return [(key,np.array(z))for z,key in unique.items()]


def build(model,x,slots,iterations=MATCH_STEPS):
    """Coordinate ascent on sum of intended voltage magnitudes."""
    p,t=model.angles(x)
    ij=(model.target[:,None],model.idx[slots])
    track=[]
    for i in range(iterations+1):
        B=model.A.copy()
        B[ij]*=t
        f=B@p
        track.append(float(np.sum(abs(f))))
        if i==iterations:break
        witness=np.exp(-1j*np.angle(f))
        # Fixed witness. Each independent phase aligns a linear term.
        p=np.exp(-1j*np.angle(witness@B))
        coeff=witness@(model.A[ij]*p[ij[1]])
        t=np.exp(-1j*np.angle(coeff))
    need(min(np.diff(track))>=-1.e-8,'coherent ascent')
    need(np.max(abs((model.A@model.full(p,t).T)[model.target,slots]-f))<1.e-8,'offset field')
    return np.angle(np.r_[p,t]),track


class Branch:
    def __init__(self,model,indices):
        self.base=model
        self.idx=indices
        self.m,self.k=model.m,model.k

    def gradient(self,x,order):
        need(np.array_equal(order,self.idx),'fixed assignment')
        return self.base.gradient(x,order)

    def choose(self,x):
        v=self.base.payout(self.base.fields(*self.base.angles(x)))
        return v[self.base.target,self.idx],self.idx


def one(model,fixed=FIXED,free=FREE):
    need(model.offsets>=model.k,'requires enough offsets')
    x=chirp(model.scene)
    a= model.metrics(x)
    jobs=branches(model,x)
    best=-np.inf;logs=[]
    for name,order in jobs:
        z,track=build(model,x,order)
        fixed_model=Branch(model,order)
        first=accelerate(fixed_model,z,cap=fixed)
        g=np.array(first['x'])
        vv=model.metrics(g)
        need(vv['worst']>=DB*first['end']-1.e-7,'free selection at fixed phases')
        step=accelerate(model,g,cap=free)
        y=np.array(step['x'])
        sol=model.metrics(y)
        check=step['certificate']
        need(abs(sol['worst']-DB*step['end'])<1.e-7 and sol['worst']>=vv['worst']-1.e-7,'improvement')
        if sol['offset_count']<model.k:need(sol['worst']<0.,'two echoes on a shared look')
        if sol['worst']>best:
            best=sol['worst'];winner=name
            result=sol;phi,theta=model.angles(y);certificate=check
        logs.append(dict(name=name,positions=order.tolist(),coherent=track,
                  fixed_initial=DB*first['first'],fixed_end=DB*first['end'],
                  fixed_steps=first['steps'],fixed_status=first['reason'],
                  free_initial=vv['worst'],free_steps=step['steps'],free_status=step['reason'],
                  free_final=sol['worst'],gradient=check['gradient'],slack=check['slack'],passed=check['passed']))
    return dict(initial=a,selected=winner,trials=logs,solution=result,phi=pack(phi),theta=pack(theta),
          certificate=certificate)


def experiment(scene):
    out={}
    for tag,unit in KINDS.items():
        base=Echo(scene,unit)
        if base.offsets<base.k:
            need(base.offsets==1,'unplanned collision control')
            out[tag]=None
            continue
        out[tag]=one(base)
    return dict(scene=scene,designs=out)


def validate(scene,row):
    need(row['scene']==scene,'configuration')
    for tag,law in KINDS.items():
        y=row['designs'][tag];model=Echo(scene,law)
        if y is None:
            need(model.offsets==1 and model.offsets<model.k,'skipped static case')
            continue
        x=np.angle(np.r_[unpack(y['phi']),unpack(y['theta'])])
        r=model.metrics(x)
        c=y['certificate']
        f,G=model.gradient(x,np.array(c['schedule']))
        w=np.array(c['multipliers'])
        need(abs(sum(w)-1.)<1.e-8 and min(w)>=-1.e-10,'multipliers')
        need(max(abs(r['worst']-y['solution']['worst']),abs(r['worst']-DB*min(f)),
           abs(r['worst']-max(a['free_final']for a in y['trials'])))<1.e-7,'physical worst')
        need(abs(np.linalg.norm(w@G)-c['gradient'])<1.e-8 and
             abs(w@(f-min(f))-c['slack'])<1.e-8,'independent stop test')
        need(c['passed']==(c['gradient']<=1.e-5 and c['slack']<=1.e-6),'status')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',type=int,choices=range(150),default=85)
    a=p.parse_args()
    scene=cases()[a.case]
    q=experiment(scene)
    validate(scene,q)
    for key,s in q['designs'].items():
        if s is not None:print(key,s['solution']['worst'],s['selected'],s['certificate']['passed'])
