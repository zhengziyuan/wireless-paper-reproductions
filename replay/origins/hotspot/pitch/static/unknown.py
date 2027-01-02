"""One common downlink, fixed before the spacing is observed.

The inner search may return earlier than convergence. The acceptance test
only needs prices, unit physical directions, power shares and the actual
continuous channel. Neither the optimizer trace nor a pointwise plot can
replace those witnesses.
"""
import math
import json
import argparse
from pathlib import Path
from mixture import Field,need,F,HIGH,NOISE,np
from downlink import Design,USERS,FEEDS
from simplex import stationary
from service import advantage

BAND=2.e-7
COST_TESTS={500:(0,2,5,10,12,14,15,16),
            950:(0,2,5,10,15,20,25,30,35,40,42,43,44)}


def prices(active,p,upper,e,h):
    return dict(questions=[list(a)for a in active],mix=p.tolist(),high=upper,
                separation=float(np.min(e[:,-1]-e[:,-2])),log=h)


def command(V,q,test):
    return dict(real=V.real.tolist(),imag=V.imag.tolist(),powers=q.tolist(),**test)


def unpack(solution):
    return np.array(solution['real'])+1j*np.array(solution['imag']),np.array(solution['powers'])


def design(field,c,r,*,limit=14,gap=BAND,tol=2.e-8,target=False):
    active=[(j,float(t)) for t in ([c-r,c,c+r] if r else [c]) for j in range(USERS)]
    upper=math.inf
    lower=-math.inf
    summary=[]
    bound=physical=None
    status='limit'
    for step in range(limit):
        m=Design(field,active)
        p,V,high,e,h=stationary(m,end=2.e-11)
        if high<upper:
            bound=prices(active,p,high,e,h)
            upper=high
        q=m.fixed(V)
        row=dict(count=len(active),steps=sum(t[1]for t in h),high=high,low=None)
        summary.append(row)
        if target and upper<NOISE-2.e-9:
            status='excluded'
            break
        if q is None:
            status='no extraction'
            break
        q/=q.sum()
        test=advantage(field,c,r,V,q,tolerance=tol)
        row.update(low=test['lower'],user=test['user'],pitch=test['pitch'])
        if test['lower']>lower:
            physical=command(V,q,test)
            lower=test['lower']
        need(lower<=upper,'primal-dual order')
        if target and lower>NOISE+2.e-9:
            status='admitted'
            break
        if not target and upper-lower<=gap:
            status='enclosed'
            break
        pair=(test['user'],test['pitch'])
        if pair in active:
            status='repeated'
            break
        active.append(pair)
    return dict(c=c,r=r,status=status,goal='threshold' if target else 'cost',
                dual=bound,physical=physical,history=summary)


def classify(solution):
    if solution['dual']['high']<NOISE-2.e-9:
        return -1
    if solution['physical'] is not None and solution['physical']['lower']>NOISE+2.e-9:
        return 1
    return 0


def width(field,c):
    """Localize the transition. Only the two certified endpoints are needed."""
    a,b={500:(15.,16.),950:(42.,44.)}[c]
    yes=no=None
    trace=[]
    while True:
        if yes is None:
            r=a
        elif no is None:
            r=b
        elif b-a<=.0001:
            break
        else:
            r=(a+b)*.5
        case=design(field,c,r,target=True,gap=2.e-9,tol=1.e-9)
        flag=classify(case)
        hi=case['dual']['high']
        lo=None if case['physical'] is None else case['physical']['lower']
        trace.append([r,flag,lo,hi,len(case['history'])])
        need(flag!=0,('inconclusive point',c,r,lo,hi))
        if flag>0:
            need(r<b,'upper starting point')
            yes=case
            a=r
        else:
            need(r>a,'lower starting point')
            no=case
            b=r
    return dict(admitted=yes,excluded=no,history=trace)
