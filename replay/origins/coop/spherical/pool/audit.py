"""Recompute stopping tests and every comparable budget pair."""
import csv
import io
import math
from collections import Counter
from transfer import (ROOT,HERE,TOL,bank,same,groups,AP,FAST,load,need)
from angles import ANGLE_TOL,AO_TOL
from verify_exact import check_row

EPS=1.e-7


def older(rows,cfgs):
    """Test reported stopping levels, rather than trusting a success flag."""
    residual=power=relative=0.
    seen=hits=tries=0
    counters=Counter()
    for key,z in rows.items():
        for method,h in z['history'].items():
            sequence=h['power']
            common=[k for s,k,_,_ in sequence if s==-1]
            single=bool(cfgs[key].single)
            need(common==([0]if single or method==AP else [0,1]),'direct and PA anchors')
            power=max(power,max(v[3]for v in sequence))
            hits+=len(sequence)
            c=z['methods'][method]['control']
            for t in c['trials']:
                steps=[r for r in sequence if r[0]==t['seed']]
                valid=(t['residual']<=ANGLE_TOL and not t['failed'] and
                       all(-1.e-9<=s[-1]<=TOL for s in steps))
                residual=max(residual,t['residual'])
                if method==AP:
                    last=steps[-1][2]
                    prev=steps[-2][2]
                    gap=abs(last-prev)/max(prev,1.e-8)
                    need(abs(gap-t['relative'])<=1.e-12,'relative convergence')
                    relative=max(relative,gap)
                    valid=valid and gap<AO_TOL
                elif c['winner']==t['seed']:
                    counters['winner']+=1
                    need(steps[0][2]==c['refresh'],'first refresh')
                    if c['refresh']>steps[-1][2]+EPS*max(1.,steps[-1][2]):
                        counters['refresh']+=1
                        counters[key[0]+' '+method]+=1
                need(valid==t['ok'],'independent stopping check')
                seen+=1
            tries+=len(h['events'])
    need((seen,hits)==(1656,4383) and power<=TOL,'full steps')
    return dict(starts=seen,steps=hits,repairs=tries,gap=power,inner=residual,
                ap_relative=relative,early=dict(counters))


def validate_tables(rows,cfgs):
    now={'checks':[],'starts':[]}
    for key,cfg in cfgs.items():
        a,b=check_row(rows[key],cfg,int(key[1:]))
        now['checks'].extend(a)
        now['starts'].extend(b)
    for name,values in now.items():
        with (ROOT/(name+'.csv')).open(encoding='utf8',newline='')as f:
            for a,b in zip(csv.DictReader(f),values,strict=True):
                need(a.keys()==b.keys(),name+' columns')
                for k,v in b.items():
                    if isinstance(v,(str,int)):
                        need(a[k]==str(v),name+' '+k)
                    else:
                        need(math.isclose(float(a[k]),float(v),rel_tol=1.e-8,abs_tol=2.e-7),
                             (name,k,a[k],v))
    return {k:len(d)for k,d in now.items()}


def dominates(low,high):
    return same(low)==same(high)and low.power<=high.power and low.limit<=high.limit and (
        low.power<high.power or low.limit<high.limit)


def covers(cfgs):
    """Hasse diagram nodes shared by physical key, not by figure."""
    for left,a in cfgs.items():
        for right,b in cfgs.items():
            if dominates(a,b):
                adjacent=not any(dominates(a,c)and dominates(c,b)for c in cfgs.values())
                yield left,right,adjacent


def compare(rows,cfgs):
    for left,right,adjacent in covers(cfgs):
        a,b=rows[left]['methods'],rows[right]['methods']
        need(a.keys()==b.keys(),'budgets')
        for method in sorted(a):
            x,y=a[method]['value'],b[method]['value']
            yield dict(low=left,high=right,method=method,cover=int(adjacent),earlier=x,later=y,
                       diff=y-x,drop=int(y-x < -EPS*max(1.,x)))


def decreases(entries):
    groups={}
    for kind,tests in (('all',entries),('edges',[r for r in entries if r['cover']])):
        warn=[r for r in tests if r['drop']]
        worst=min(warn,key=lambda r:r['later']/r['earlier']) if warn else None
        groups[kind]=dict(tests=len(tests),drops=len(warn),worst=worst,
                          links=len({(r['low'],r['high'])for r in warn}),
                          methods=dict(Counter(r['method']for r in warn)))
    return groups


def base():
    data=load(ROOT)
    cfgs=bank()
    return dict(solver=older(data,cfgs),archive=validate_tables(data,cfgs),
                budget=decreases(list(compare(data,cfgs))))


if __name__=='__main__':
    import json
    print(json.dumps(base(),indent=2))
