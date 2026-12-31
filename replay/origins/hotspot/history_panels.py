"""Source-informed overlays for the historical channel banks.

These are comparisons of recorded operating points, never labels for a
completed solver run under different physical inputs.
"""
import csv
import io
import math
import statistics as st
from collections import defaultdict
from pathlib import Path
from instant_history import HERE,read,need


def axes(points,ref):
    records=[]
    for z in points:
        i=z['layout'];r=z['ratio'];k=z['method']
        if r in (15,99) and z['M']==25:continue
        if z['M']==20:
            panel='9'
            x=round(z['coefficient']*28)
            need(abs(z['coefficient']-x/28)<1.e-10 and 1<=x<=7,'scale order')
            source_value=x*600
            nominal=x*4000
        else:
            panel='8a' if z['U']==6 else '8b'
            nominal=3*round(math.log2(r))
            source_value=z['db']
            need(abs(nominal-source_value)<.1,'Rician index')
        src=ref[panel]
        j={'NoRIS20':0,'RandRIS20':1,'NoRIS1':0,'RandRIS1':1,'AO20':2,'AO100':4}[k]
        datum=dict(panel=panel,nominal=nominal,actual=source_value,layout=i,method=k,n=z['n'],mean=z['mean'])
        if nominal in src['x']:
            y=src['values'][j][src['x'].index(nominal)]
            delta=src['four_pixel_increment']
            datum.update(paper=y,allowance=delta,within=abs(z['mean']-y)<=delta)
        records.append(datum)
    return sorted(records,key=lambda t:(t['panel'],t['nominal'],t['method']))


def intervals(data,ref):
    moments=[]
    samples=[]
    for method,idx in [('NoRIS20',0),('RandRIS20',1),('AO20',2),('AO100',4)]:
        group=data[method]
        seq=sorted(group['final'])
        for p,y in zip(ref['5']['probabilities'],ref['5']['quantiles'][idx],strict=True):
            v=seq[math.ceil(p*len(seq))-1]
            samples.append(dict(method=method,probability=p,paper=y,empirical=v,n=len(seq),
                                within=abs(v-y)<=ref['5']['four_pixel_increment']))
        curve=group['mean_path']
        need(abs(curve[-1]-st.fmean(seq))<1.e-9,'mean of final rates')
        if idx==2:continue
        for a,b in zip(ref['2']['x'],ref['2']['values'][min(idx,2)],strict=True):
            v=curve[a-1]if a<=len(curve)else None
            moments.append(dict(method=method,index=a,paper=b,value=v,n=len(seq),
                         within=abs(v-b)<=ref['2']['four_pixel_increment']if v is not None else None))
    return dict(cdf=samples,series=moments)


def report(summary,ref,hub):
    q=intervals(hub,ref)
    for k,v in hub.items():
        [s]=[x for x in summary['points']if x['layout']==11 and x['ratio']==99 and x['method']==k]
        need(len(v['final'])==s['n'] and abs(st.fmean(v['final'])-s['mean'])<1.e-9,'common historical trials')
    q['axes']=axes(summary['points'],ref)
    return q



def main():
    src=HERE.parents[1]/'strict/validation/hotspot-instantaneous-20261229'
    data=read(HERE/'other-panels.json')
    q=report(read(HERE/'instant.json'),read(src/'reference.json')['readings'],data['bank'])
    from evidence import compare
    compare(q,data['report'],'derived historical readings')
    return q


if __name__=='__main__':
    z=main()
    for k,v in z.items():
        print(k,sum(t.get('within')is True for t in v),'within,',
                      sum(t.get('within')is not None for t in v),'compared')

