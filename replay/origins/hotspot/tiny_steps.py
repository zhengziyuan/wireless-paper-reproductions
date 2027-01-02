"""Refine the remaining surrogate residuals in the 25 W control bank.

Like phase_finish.py, measure the change before rounding two large scores.
The original flags retain their meaning. A second-order test of the passive
stage and a simplex test of the active stage are separate requirements.
"""
import json
import numpy as np
from check_finish import (ROOT,FAMILY,read,check,need,config,settings,rows,
                        link,derivatives,combine,penalty,base_power)
from channel_finish import optimize
from phase_finish import difference


def pending(folder=ROOT):
    for panel,j in settings():
        lines=read(folder/'continued'/f'{panel}-{j}.json')
        if not any(not t['passed']for t in lines):continue
        q,v,_=rows(panel,j,folder/'channels')
        for y in lines:
            if not y['passed']:
                check(y,q,v)
                yield y,q,v


def issue(y):
    need(y['method']=='Trust' and not y['phase']['passed'] and
         y['phase']['curvature']<0 and y['phase']['norm']>1.e-6,'exclusive phase miss')
    k=config(y['panel'],y['index'])
    i=y['draw']
    h,g,b,_=link(k,i,i+1)
    protected=16-k['user']
    a=np.array([y['angles']])
    C=combine(h,g,b,a)[:,protected:]
    T=b*np.exp(1j*a[:,None,:])
    A=penalty(h,protected)
    _,s,Z=derivatives(C,g,T,A)
    need(np.linalg.eigvalsh(Z[0])[-1]<0.,'concave neighborhood')
    u=np.linalg.solve(-Z[0],s[0])
    return (h,g,b,base_power(h,protected)),a,C,T,A,s,Z,protected,u


def prove(y,z):
    data,a,C,T,A,s,Z,k,u=issue(y)
    h,g,b,p=data
    t=np.array([z['angles']]);step=(t-a)[0]
    need(np.max(abs(step-u))<2.e-14,'Newton step')
    delta=difference(C[0],T[0],g[0],A[0],step)
    predicted=float(step@(s[0]+.5*Z[0]@step))
    need(delta>0. and abs(predicted-delta)<.01*delta,'strict surrogate increase')
    need(z['passed']and z['phase']['norm']<=1.e-6 and z['phase']['curvature']<0.,
         'original threshold')
    return dict(panel=y['panel'],index=y['index'],draw=y['draw'],step=float(np.linalg.norm(step)),
        gain=delta,predicted=predicted,rate_change=z['rate']-y['rate'],
        before=y['phase']['norm'],after=z['phase']['norm'])


def solve(folder=ROOT):
    out=[]
    for y,q,v in pending(folder):
        data,a,C,T,A,s,Z,k,u=issue(y)
        h,g,b,p=data
        t=a+u[None]
        _,ds,H=derivatives(combine(h,g,b,t)[:,k:],g,b*np.exp(1j*t[:,None,:]),A)
        phase=dict(norm=float(np.linalg.norm(ds)),curvature=float(np.linalg.eigvalsh(H[0])[-1]),
                   steps=y['phase']['steps']+1,passed=True)
        z=optimize(data,t,np.array([y['shares']]),y['method'])
        z=dict(y,**z,first_gap=z['path'][0]['physical']-y['reference'],passed=True,phase=phase)
        check(z,q,v)
        out.append(dict(comparison=prove(y,z),solution=z))
    return out


def validate(out,folder=ROOT):
    for entry,(y,q,v) in zip(out,pending(folder),strict=True):
        z=entry['solution']
        need(all(y[k]==z[k]for k in ('panel','index','draw','method','reference')),'same input')
        check(z,q,v)
        r=prove(y,z)
        for k,b in entry['comparison'].items():
            if k in ('panel','index','draw'):need(r[k]==b,'trial')
            elif k in ('predicted','gain'):need(abs(r[k]-b)<=.01*b,'cancellation-free change')
            else:need(abs(r[k]-b)<=1.e-10,'recorded change')
    return len(out)


if __name__=='__main__':
    print('Verified phase corrections',validate(read(ROOT/'tiny-steps.json')))
