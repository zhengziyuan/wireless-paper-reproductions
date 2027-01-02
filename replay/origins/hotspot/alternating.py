"""Alternating ascent in power shares and surface phases with exact price updates."""
import numpy as np
import time
from channel import combine,need
from instant_solver import evaluate,norm2,mv,dot,downlink,residuals,simplex
from joint import update


def alternate(H,G,R,theta,p0,cap=100,tol=1.e-5,*,timer=time.perf_counter,capture=None):
    n,m=theta.shape;u=R.shape[1]
    s=np.full((n,u),1./u)
    t=theta.copy()
    y=evaluate(H,G,R,t,s,p0)
    level=y['rate']
    trace=np.zeros((n,cap+1))
    trace[:,0]=level
    alpha=np.full(n,1./u**2)
    unit=np.eye(m)
    A=np.tile(unit,(n,1,1))
    calls=np.ones(n,int);steps=np.zeros(n,int)
    failed=np.zeros((n,2),int)
    done=np.zeros(n,bool)
    phase_time=0.
    prefix=None
    for it in range(1,cap+1):
        gap,grad=residuals(y,s,True)
        finished=(gap<=tol)&(grad<=tol)
        done|=finished
        steps[~done]+=1
        for block in (0,1):
            clock=timer()
            residual=residuals(y,s,True)[block]
            ids=np.flatnonzero((~done)&(residual>tol))
            if not len(ids):continue
            if block:
                direction=mv(A[ids],y['gp'][ids])
                direction/=np.maximum(1.,np.max(abs(direction),axis=1)/np.pi)[:,None]
            for line in range(24):
                a,b=s[ids],t[ids]
                if block:
                    b+=direction
                    predicted=dot(direction,y['gp'][ids])
                else:
                    a=simplex(a+alpha[ids,None]*y['gs'][ids])
                    predicted=dot(a-s[ids],y['gs'][ids])
                z=evaluate(H[ids],G[ids],R[ids],b,a,p0[ids],True,y['p'][ids])
                calls[ids]+=1
                accepted=z['rate']>=level[ids]+1.e-4*np.maximum(0.,predicted)
                ok=ids[accepted]
                if len(ok):
                    if block:
                        dg=y['gp'][ok]-z['gp'][accepted]
                        A[ok]=update(A[ok],direction[accepted],dg)
                        t[ok]=b[accepted]
                    else:
                        d=a[accepted]-s[ok];h=y['gs'][ok]-z['gs'][accepted]
                        slope=dot(d,h)
                        step=np.where(slope>1.e-24,norm2(d)/np.maximum(slope,1.e-24),2.*alpha[ok])
                        alpha[ok]=np.clip(step,1.e-9,1.)
                        s[ok]=a[accepted]
                    for key,arr in y.items():
                        if key!='steps':arr[ok]=z[key][accepted]
                ids=ids[~accepted]
                if not len(ids):break
                if block:direction=direction[~accepted]*.5
                else:alpha[ids]*=.5
            if len(ids):
                # Retain the input to this block. Retry on the next full cycle.
                failed[ids,block]+=1
                if block:A[ids]=unit
                else:alpha[ids]=1./u**2
            if block:phase_time+=timer()-clock
        trace[:,it]=level
        if capture is not None and it==100:
            # A read-only snapshot for comparing two continuations on the
            # very same power, phase and realization. Neither state is reset.
            capture.update(theta=t.copy(),weights=s.copy(),evaluations=calls.copy(),
                           score=level.copy(),steps=steps.copy())
        if it==20:
            # Check the original budget point with its own active solution.
            _,prefix,_,_=downlink(combine(H,G,R,t),y,16-u)
            need(max(abs(prefix.sum(axis=1)-level))<1.e-7,'AO20 beams')
        if np.all(done):
            trace[:,it:]=level[:,None]
            break
    W,rates,margin,power=downlink(combine(H,G,R,t),y,16-u)
    gap,ang=residuals(y,s,True)
    stopped=(ang<=tol)&(gap<=tol)
    need(np.all(np.diff(trace,axis=1)>=0.) and max(abs(level-rates.sum(axis=1)))<1.e-7,'alternating return')
    return dict(rates=rates,power=power,margin=margin,gap=gap,angle=ang,W=W,theta=t,weights=s,prices=y['p'],
                stopped=stopped,path=trace,evaluations=calls,blocked=np.zeros(n,bool),steps=steps,
                rejections=failed,phase_time=phase_time,at20=rates if prefix is None else prefix)
