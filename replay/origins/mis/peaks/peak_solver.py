"""Angular trust-region optimization with an exact smoothed log-ratio Hessian."""
import argparse
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from scipy.linalg import eigh
from peak_model import (N,M,SIZE,Grid,ROOT,SCALE,TOL,COMP,extract,physical,witnesses,
                        read,need,pack)

TEMPERATURE=(.002,.0005,.00012,.00003,7.5e-6,1.5e-6,3.e-7,6.e-8)
START=ROOT.parent/'contrast'/'path-analytic-70-2.json'


def quadratic(g,H):
    # Rotating the entire first layer changes no magnitude. Add unit
    # curvature along that one gauge direction and zero the roundoff there.
    A=H.copy()
    A[:N,:N]+=1./N
    b=g.copy();b[:N]-=b[:N].mean()
    ev,U=eigh(A,check_finite=False,driver='evd')
    return ev,U,U.T@b


def constrained(basis,radius):
    """Solve min .5 d^T H d - g^T d in a Euclidean ball, including hard cases."""
    ev,U,b=basis
    tiny=2.e-15*max(1.,float(ev[-1]))
    shift=max(0.,tiny-ev[0])
    def local(t):
        return b/np.maximum(tiny,ev+t)
    z=local(shift)
    length=np.linalg.norm(z)
    if length>radius:
        low=shift
        high=shift+np.linalg.norm(b)/radius+tiny
        for _ in range(56):
            t=.5*(low+high)
            if np.linalg.norm(local(t))>radius:low=t
            else:high=t
        z=local(high)
    elif ev[0]<-tiny:
        remainder=np.sqrt(max(0.,radius**2-float(z[1:]@z[1:])))
        z[0]=np.copysign(remainder,b[0])
    expected=float(b@z-.5*ev@(z*z))
    return U@z,expected


def snapshot(y):
    return dict(hard_db=SCALE*y['low'],soft_db=SCALE*y['soft'],n=len(y['level']),
        gradient=float(np.linalg.norm(y['grad'])),slack=float(y['weight']@(y['level']-y['low'])))


def stage(model,x,mu,cap,radius=1.):
    start=model.loss(x,mu,1)
    current=x.copy()
    attempts=0;accepted=0;passes=0
    stop='iteration_cap'
    y=start
    min_curvature=None
    trace=[]
    for it in range(cap):
        y=model.loss(current,mu)
        norm=np.linalg.norm(y['grad'])
        if norm<=min(2.e-7,max(1.e-8,.1*mu)):
            stop='gradient'
            break
        basis=quadratic(y['grad'],y['H'])
        min_curvature=float(basis[0][0])
        previous=y['soft']
        for back in range(16):
            d,predicted=constrained(basis,radius)
            if predicted<=1.e-15:
                stop='roundoff'
                break
            tries=current+d
            attempts+=1
            value=model.loss(tries,mu,0)['soft']
            ratio=float((value-previous)/predicted)
            if ratio<.25:
                radius*=.25
            elif ratio>.75 and np.linalg.norm(d)>=.9*radius:
                radius=min(4.,radius*2.)
            if ratio>.05:
                current=tries
                accepted+=1
                if back:passes+=1
                if it<2 or (it+1)%20==0:
                    trace.append([it,float(value*SCALE),float(norm),float(radius),ratio,min_curvature])
                break
        else:
            stop='radius'
            break
        if stop=='roundoff':break
    y=model.loss(current,mu,1)
    need(y['soft']>=start['soft']-1.e-9,'nondecreasing smoothed objective')
    return current,dict(mu=mu,start=snapshot(start),end=snapshot(y),
             trials=attempts,accepted=accepted,shortened=passes,reason=stop,
             last_curvature=min_curvature,radius=float(radius),trace=trace)


def design(model,x,temperatures,cap,seconds=None):
    begin=perf_counter()
    history=[]
    radius=1.
    start=x.copy()
    initial=model.loss(x,temperatures[0],1)
    check=model.finite(x,temperatures[0])
    for j,mu in enumerate(temperatures):
        x,report=stage(model,x,mu,cap,max(.01,radius))
        history.append(report)
        radius=report['radius']
        if seconds is not None and perf_counter()-begin>seconds:break
    y=model.loss(x,mu)
    ev=quadratic(y['grad'],y['H'])[0]
    p,t=model.model.angles(x)
    point,dense=physical(x,model.slots)
    if model.mode=='grid':
        need(abs(point['min_db']-SCALE*y['low'])<1.e-8,'full fixed-schedule grid')
    return dict(mode=model.mode,cap=cap,temperatures=list(temperatures),initial=snapshot(initial),
         derivatives=check,completed=len(history),history=history,test=witnesses(y),
         final=snapshot(y),mu=mu,minimum_cost_curvature=float(ev[0]),largest_cost_curvature=float(ev[-1]),
         phi=pack(p),theta=pack(t),point=point,dense=dense)


def solve(source=START,cap=90,stages=8,seconds=None):
    data=read(source)
    x,slots=extract(data)
    model=Grid(slots)
    ans=design(model,x,TEMPERATURE[:stages],cap,seconds)
    ans.update(source=source.name)
    return ans


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=START)
    parser.add_argument('--cap',type=int,default=90)
    parser.add_argument('--stages',type=int,default=len(TEMPERATURE),choices=range(1,len(TEMPERATURE)+1))
    parser.add_argument('--output',type=Path)
    a=parser.parse_args()
    q=solve(a.source,a.cap,a.stages)
    print(q['initial'],q['final'],q['point']['min_db'],q['dense']['min_db'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)
