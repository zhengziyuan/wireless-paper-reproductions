"""Compare stopped designs at identical inputs with power-feasible alternatives."""
import numpy as np
from math import fsum,log1p,log
from weighted import NAMES,WEIGHTS,need
from checks import inputs,decode


def evaluate_beam(data,record):
    h,s,t,limit=data
    w=decode(record)
    # This test uses direct interference, full complex beams, and a strict
    # interior power cap on the *alternative*. It never changes a saved row.
    signal=np.abs(h.conj().T@w)**2
    power=fsum(float(v)**2 for v in np.abs(w).ravel())
    need(0<power<=limit+1.e-7,'power ball')
    scale=min(1.,(1.-1.e-12)*limit/power)
    need(power*scale<limit,'interior comparison')
    def achieved(r):
        return fsum(log1p(r*y[j]/(.001+r*fsum(x for i,x in enumerate(y) if i!=j)))
                    for j,y in enumerate(signal))/log(2.)
    rate=achieved(1.)
    # The fitted amplitude scales with the power. NMSE therefore cancels
    # the common positive factor exactly.
    z=(np.abs(s.conj().T@w)**2).sum(axis=1)
    t2=fsum(t*t)
    a=fsum(t*z)
    b=fsum(z*z)
    need(a*scale>1.e-14 and b>0 and t2==2,'target overlap')
    e=1.-a*a/(t2*b)
    need(abs(e-record['nmse'])<1.e-9 and abs(rate-record['rate'])<1.e-8,'beam fields')
    return rate,achieved(scale),e,scale


def test(rows,lane):
    need(lane in NAMES and len(rows)==len(WEIGHTS),'labels')
    current=np.zeros((37,100))
    other=np.zeros_like(current)
    error=np.zeros_like(current)
    passes=np.zeros_like(current,dtype=bool)
    min_scale=1.
    for g in range(100):
        data=inputs(700+g)
        for j,group in enumerate(rows):
            v=group[g]
            need(v['index']==700+g,'channel')
            r=v[lane]
            passes[j,g]=r['full']
            u,a,e,scale=evaluate_beam(data,r)
            min_scale=min(min_scale,scale)
            current[j,g]=u
            other[j,g]=a
            error[j,g]=e
    counts=[]
    winners=[]
    for j,rho in enumerate(WEIGHTS):
        base=current[j]-rho*error[j]
        gains=other-rho*error-base
        valid=passes.copy()
        valid[j,:]=False
        beaten=(gains>1.e-6)&valid&passes[j]
        select=beaten.any(axis=0)
        counts.append(int(select.sum()))
        for k in np.flatnonzero(select):
            q=int(np.argmax(np.where(beaten[:,k],gains[:,k],-np.inf)))
            winners.append(dict(index=j,weight=rho,channel=int(k),alternative=WEIGHTS[q],
                                rate=float(other[q,k]),nmse=float(error[q,k]),
                                target=float(base[k]),gain=float(gains[q,k])))
    return dict(stopped=int(passes.sum()),counts=counts,beaten=sum(counts),min_power_factor=min_scale,
                different_channels=len(set(r['channel']for r in winners)),
                largest=sorted(winners,key=lambda r:-r['gain'])[:10])


def compare(rows):
    return {lane:test(rows,lane) for lane in NAMES}

