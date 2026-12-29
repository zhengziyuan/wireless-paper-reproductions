"""Build a compact record while preserving the original stopping decisions."""
import math
import numpy as np
from instant import need,check,terminal,numerical,physical,close,REL

ORDER=('AO','TwoStage','NoRIS','RandRIS','AO20','AO100')
SOURCE=('NoRIS','RandRIS','AO','TwoStage')


def stop(h):
    d=np.diff(h)
    r=d/np.maximum(np.abs(h[:-1]),1e-12)
    out=[len(d),float(r[-1]),float(min(r[:-1],default=REL)),float(d.min()),0,0]
    terminal(out)
    return out


def package(index,obs,checks,stops):
    physical_ok=[physical(r)for r in obs]
    regular=[terminal(r)for r in stops]
    numeric=[numerical(r)for r in checks]
    flags=[all(physical_ok[:4]),all(regular),*(all(z[j]for z in numeric[:4]) for j in (0,1))]
    flags.append(all(flags) and all(physical_ok[4:]) and all(map(all,numeric[4:])))
    out=dict(index=index,status='executed',flags=flags,observations=obs,checks=checks,stops=stops)
    check(out,index)
    return out


def repaired(q):
    ao=q['ao']
    b=q['baselines']
    i=q['index']
    stats=[ao['checks']]+[b[k]['checks']for k in ORDER[1:4]]
    # On the first recovery only whole-run maxima were retained for AO.
    # The two maxima also bound any prefix of this same trajectory.
    if 'budget_checks' in ao:
        endpoints=ao['budget_checks']
    else:
        need(i==12 and len(ao['history'])==24,'earlier endpoint record')
        later=sum(t['active']=='optimal_inaccurate' for t in ao['tail']if t['step']>20)
        m=ao['checks']
        endpoints=[[m[0],m[1],m[2]-later,40],m]
    stats+=endpoints
    obs=[ao['final']['observation']]+[b[k]['observation']for k in ORDER[1:4]]+[
         ao[k]['observation']for k in ORDER[4:]]
    s=[stop(ao['history'])]+[b[k]['stops']for k in ORDER[1:4]]
    rec=package(i,obs,stats,s)
    rec['traces']=[b[k]['history']for k in SOURCE[:2]]+[ao['history'],b['TwoStage']['history']]
    phase=b['TwoStage']['phase']
    rec['phase']=[phase[0],phase[-1],float(min(np.diff(phase)))]
    rec['cpu']=None
    return rec


def fresh(q):
    from fresh import combine
    z=q['AO']
    obs=[q[k]['observation']for k in ORDER[:4]]
    stats=[q[k]['checks']for k in ORDER[:4]]
    for k in (20,100):
        obs.append((z['endpoints'][str(k)] or z)['observation'])
        stats.append(combine(z['active'][:k],z['phase'][:k]))
    rec=package(q['index'],obs,stats,[q[k]['stops']for k in ORDER[:4]])
    rec['traces']=[q[k]['history']for k in SOURCE]
    phase=q['phase']['trace']
    rec['phase']=[phase[0],phase[-1],float(min(np.diff(phase)))]
    rec['cpu']=q['elapsed']
    return rec


def review(rec,i):
    status=check(rec,i)
    need(len(rec['traces'])==4,'four trajectories')
    for name,y in zip(SOURCE,rec['traces'],strict=True):
        k=ORDER.index(name)
        t=rec['stops'][k]
        need(t[0]==len(y)-1 and len(y)>=2 and all(map(math.isfinite,y)),'trace length')
        d=np.diff(y)
        r=d/np.maximum(abs(np.asarray(y[:-1])),1e-12)
        for observed,stored in zip((r[-1],min(r[:-1],default=REL),d.min()),t[1:4],strict=True):
            close(observed,stored,'signed relative threshold')
        close(y[-1],rec['observations'][k][1],'final rate')
        if name=='AO':
            for j,b in enumerate((20,100),4):
                close(y[min(t[0],b)],rec['observations'][j][1],'actual endpoint')
    need(rec['phase'][2]>=-1e-10 and rec['phase'][0]<=rec['phase'][1]+1e-10,'phase ascent')
    if rec['cpu'] is not None:
        v=rec['cpu']
        need(len(v)==6 and min(v)>=0 and v[2]>=v[3] and v[4]>=v[5],'time components')
    return status

