"""Compare two scalar power solvers on the same 500 beam subproblems.

Timing starts after the Hermitian eigendecomposition and right-hand side.
It includes the change of basis and the final back-transform. These times
are local diagnostics and exclude channel generation and other AO blocks.
"""
import json
import time
import numpy as np
from beam import ldt,quadratic,trust_region
from frozen import bisection
from channels import need
from design import ordinary
from model import norm,apply
from plan import layout


def inputs():
    for i in range(424,449,6):
        p=layout()[0][i]
        x=p.active(range(1,101))
        w,phi,r=ordinary(x)
        f=x.field(x.channels(r),phi)
        inv=x.metrics(w,f)['inv']
        (d,U),C,g,L=quadratic(x,f,w,inv)
        Q,_=ldt(x,f,w)
        rhs=C+apply(L,w)-g
        yield d,U,L,rhs,Q,x.watts


def compare(rounds=21):
    cases=list(inputs())
    errors=[]
    def run_new():
        return [trust_region((a,b),rhs,l,p)for a,b,l,rhs,q,p in cases]
    def run_old():
        return [bisection((a+l[:,None],b),rhs,p)for a,b,l,rhs,q,p in cases]
    new,old=run_new(),run_old()
    for (_,_,L,rhs,Q,P),(w,mu),base in zip(cases,new,old,strict=True):
        worst=float(norm(w-base).max())
        check=float((norm(Q@w+apply(mu+L,w)-rhs)/np.maximum(1.,norm(rhs))).max())
        active=int((mu>0).sum())
        excess=float(np.maximum(0.,norm(w)**2-P).max())
        need(worst<1.e-8 and check<1.e-9 and excess<1.e-10,'dual check')
        errors.append(dict(m=w.shape[1],active=active,error=worst,residual=check,excess=excess))
    timing=np.zeros((rounds,2))
    for j in range(rounds):
        for i in ((0,1) if j%2==0 else (1,0)):
            f=(run_old,run_new)[i]
            t=time.perf_counter()
            result=f()
            timing[j,i]=1000.*(time.perf_counter()-t)
            need(len(result)==5,'complete timing batch')
    med=np.median(timing,axis=0)
    return dict(samples=500,order=['bisection','Newton'],milliseconds=timing.tolist(),
        median=med.tolist(),factor=float(med[0]/med[1]),checks=errors)


if __name__=='__main__':
    print(json.dumps(compare(),indent=2))
