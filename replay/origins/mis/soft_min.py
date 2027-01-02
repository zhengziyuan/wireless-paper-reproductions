"""Numerical audit of the uncentred exponential on the returned powers."""
import math
import numpy as np
from aperture import HERE,read,need
from comm_grid import load,SNR
from comm_report import table
from compare import same,tabular


def inspect(code,q):
    # Restore the received power units before multiplying by the 0.01
    # plotted SNR coefficient. Hold the achieved power vector fixed.
    p=np.array(q['per_user'])/SNR
    m=float(min(p))
    need(m>0.,'positive profile')
    zero=None;sub=None;first=None
    mu=1000.
    peak=0.
    with np.errstate(under='ignore'):
        for step in range(1,41):
            words=np.exp(-p/mu)
            if sub is None and max(words)<np.finfo(np.float64).tiny:sub=step
            if zero is None and not any(words):zero=step;first=mu
            stable=np.exp((m-p)/mu)
            value=m-mu*math.log(sum(stable))
            probability=stable/sum(stable)
            need(abs(max(stable)-1.)<1.e-14 and abs(sum(probability)-1.)<1.e-12,'normalized exponentials')
            need(m-mu*math.log(len(p))-1.e-10<=value<=m+1.e-10,'smooth approximation')
            if max(words)>np.finfo(np.float64).tiny:
                peak=max(peak,abs(value+mu*math.log(sum(words))))
            mu=max(1.e-6,mu*.5)
    need(peak<1.e-8,'agree in normal range')
    return dict(case=code,minimum_raw=m,first_subnormal_or_zero=sub,first_zero=zero,
          temperature_at_zero=first,stable_cost=-value,largest_error=peak)


def outcome(folder=None):
    rows=[];summary={}
    for group in ['fixed','users','splits','map','extra']:
        z=load(group,folder)
        r=[inspect(k,q)for k,q in z.items()]
        steps=[t['first_zero']for t in r if t['first_zero'] is not None]
        need(steps,'no recorded underflow')
        summary[group]=dict(n=len(r),all_zero=len(steps),earliest=min(steps),latest=max(steps),
              median=float(np.median(steps)),minimum=min(t['minimum_raw']for t in r))
        rows+=r
    need(len(rows)==930,'coverage')
    return summary,table(rows)


if __name__=='__main__':
    summary,points=outcome()
    same(summary,read(HERE/'soft-min.json'))
    tabular(points,HERE/'soft-min.csv')
    print(summary)
