"""Reconstruct the historical rate convention and compare it with the paper.

Single-factor TwoStage records, when present, are kept as a separate run and
used ahead of the mixed-factor record. No plotted value is used for selection.
"""
from pathlib import Path
import csv
import io
import math
import json
import statistics as st
import numpy as np

from read_moments import need,values,mx
from single_beam import direct

HERE=Path(__file__).resolve().parent
REPLAY=HERE.parents[1]
GRID=REPLAY/'strict/validation/hotspot-fig10-grid-20261229'
POWER_DB={1:0,10:10,100:20}
ORD=('NoRIS','TwoStage','AO')


def read(p):
    return json.loads(p.read_bytes())


def compare_native(data,native):
    need(len(native['runs'])==len(data['series'])==41,'terminal arrays')
    gaps=[]
    for t,a in zip(data['series'],native['runs'],strict=True):
        err=[abs(t['peak']-a['peak']),mx(np.asarray(a['final'])-t['last']),mx(np.asarray(a['previous'])-t['previous'])]
        need(t['decreases']==a['decreases'] and max(err)<1.e-11,'stored numerical columns')
        gaps.append(max(err))
    checks=[]
    for v,a in zip(data['states'],native['states'],strict=True):
        need(v['U']==a['users'],'saved layouts')
        x=v['beam']
        if x is None:
            need(not a['power'] and not a['pairs'],'missing beam')
            continue
        d=np.atleast_2d(a['pairs'])
        other=np.atleast_2d(a['protected'])
        gap=max(abs(x['power']-a['power']),abs(x['cone_margin']-a['cone']),
                mx(d-np.asarray(x['hot'])),mx(other-np.asarray(x['other'])))
        prev=values(np.atleast_2d(a['old']))
        need(abs(abs(x['rate']-prev[0])-a['error'])<1.e-9 and gap<1.e-8,'power, cone and interference')
        checks.append(dict(id=v['id'],gap=gap,as_multiplied=prev,shift=abs(x['rate']-prev[0])))
    return dict(peak=max(gaps),states=checks)


def audit_states(states,comparison):
    other={a['id']:a for a in comparison['states']}
    result=[]
    for v in states:
        x=v['beam']
        if x is None:
            need(v['id']not in other,'missing state')
            continue
        s=np.asarray(x['hot'])
        z=np.asarray(x['other'])
        u=v['U']
        need(s.shape==(u,2) and z.shape==(16-u,2) and min(s.ravel())>=-1.e-9 and min(z.ravel())>=-1.e-9,
             'desired and other powers')
        zero,unit=values(s)
        guard=float(np.min(z[:,0]/(1+z[:,1])))
        need(max(abs(zero-x['zero']),abs(unit-x['unit']),abs(x['rate']-x['recorded_terminal']),
              abs(guard-x['min_protected']))<1.e-9,'per-state rates')
        a=other[v['id']]
        if v['kind']!='early':
            need(max(v['los_error'])<1.e-7 and x['factor']=='lower' and abs(zero-x['rate'])<1.e-8 and
                 x['recorded_sinr_error']<1.e-8 and a['gap']<1.e-8 and a['shift']<1.e-8,'recovered rate convention')
            need(abs(v['mu_G']-.04)<1.e-14 and v['beta_G']==100,'local setting')
        need(x['power']<=x['budget']+1.e-5 and x['phase_error']<1.e-7 and x['root_error']<1.e-7,'numerical arrays')
        result.append(dict(id=v['id'],U=u,satellite=v['beta_S'],kind=v['kind'],display=x['rate'],
             sir=zero,sinr=unit,delta=zero-unit,protected=guard,meets_target=guard>=x['target']-1.e-5,
             stack_margin=x['cone_margin'],same_phase=x['moment_difference']<1.e-7,root=x['factor'],
             previous=a['as_multiplied'][0],difference=a['shift']))
    return result


def native_direct(controls,baseline):
    peak=0.
    for y,z in zip(controls,baseline,strict=True):
        m=np.atleast_2d(z['table'])
        need((y['U'],y['db'])==(z['U'],z['db']) and m.shape==(y['U'],6),'layout')
        for row,a in zip(y['all'],m,strict=True):
            err=max(abs(row['zero']-a[0]),abs(row['rate']-a[1]))
            peak=max(peak,err)
            need(err<1.e-7 and min(a[2:4])>0 and a[4]<1.e-8 and a[5]<1.e-9,'independent bisection')
            need(abs(math.log2(1+a[2]/a[3])-a[0])<1.e-10 and abs(math.log2(1+a[2]/(a[3]+1))-a[1])<1.e-10,
                 'SIR and SINR')
    return peak


def trace_controls(scenes,controls,baseline):
    need([v['U']for v in scenes]==list(range(1,7)) and len(controls)==len(baseline)==18,'all settings')
    runs=[]
    for y in controls:
        u=y['U']
        v=direct(scenes[u-1],y['db'],u)
        # Independently resolve near ties by user order and compare values.
        for t,w in zip(y['all'],v['all'],strict=True):
            need(max(abs(t[k]-w[k])for k in ('rate','zero','min_protected','sinr'))<1.e-7,'control replay')
            need(max(t['root'],t['constraint'])<1.e-8 and t['inner']<=80,'literal diagonal constraint')
        winner=max(y['all'],key=lambda t:t['rate'])
        need(winner['served']==y['winner'],'unit-noise winner')
        runs.append(dict(U=u,db=y['db'],scheme='NoRIS',id='direct',n=None,returned=winner['zero'],
                         unit=winner['rate'],protected=winner['min_protected'],version='restricted'))
    return runs,native_direct(controls,baseline)


def report(scenes,data,ref):
    records=data['series']
    visits=set()
    audit=audit_states(data['states'],data['cross'])
    base,err=trace_controls(scenes,data['controls'],data['native_direct'])
    methods={(v['scheme'],v['U'],v['db']):v for v in base}
    entries=[]
    for z in records:
        key=z['scheme'],z['U'],POWER_DB[z['beta_S']]
        need(key[0] in ('AO','TwoStage') and z['steps'] in (30,40,50) and z['version']in ('joint','single'),'configuration')
        need((key,z['version'])not in visits,'duplicate record')
        visits.add((key,z['version']))
        last=z['last'];prev=z['previous']
        need(len(prev)==len(last)==50 and all(math.isfinite(y)and y>=0 for y in prev+last) and
             max(last+prev)<=z['peak']+1.e-12,'50 terminal values')
        v=dict(scheme=key[0],U=key[1],db=key[2],id=z['id'],version=z['version'],n=len(last),returned=max(last),
               mean=st.fmean(last),median=st.median(last),best=last.index(max(last))+1,
               last_changes=sum(abs(a-b)>=1.e-4*max(1.,abs(b))for a,b in zip(last,prev,strict=True)))
        entries.append(v)
        if key not in methods or v['version']=='single':methods[key]=v
    need(len(entries)==41 and sum(v['version']=='single'for v in entries)==8,'all archived blocks')
    refs={(v['scheme'],v['U'],v['satellite_db']):v for v in ref['rows']}
    need(len(methods)==51 and len(refs)==54 and refs.keys()-methods.keys()=={('AO',5,k)for k in (0,10,20)},'coverage')
    main=[]
    for db in (0,10,20):
        for u in range(1,7):
            for name in ORD:
                key=(name,u,db)
                z=refs[key]
                a=methods.get(key)
                reading=z['reference_rate'];delta=z['reading_allowance']
                out=dict(U=u,db=db,scheme=name,reference=reading,allowance=delta)
                if a is not None:
                    out.update(a,within=abs(a['returned']-reading)<=delta,signed=a['returned']-reading)
                main.append(out)
    totals={}
    for method in ORD:
        y=[x for x in main if x['scheme']==method and 'returned'in x]
        totals[method]=dict(available=len(y),match=sum(x['within']for x in y),
                     max_error=max(abs(t['signed'])for t in y),mean_abs_error=st.fmean(abs(t['signed'])for t in y))
    return dict(comparisons=main,all_runs=entries,beam_replay=audit,totals=totals,direct_gap=err)


def table(q):
    buf=io.StringIO()
    w=csv.writer(buf,lineterminator='\n')
    cols=['db','U','scheme','reference','allowance','id','version','n','returned','within','signed','unit','protected',
          'mean','median','best','last_changes']
    w.writerow(cols)
    w.writerows([[v.get(k)for k in cols]for v in q['comparisons']])
    return buf.getvalue()


def main():
    data=read(HERE/'records.json')
    previous=read(HERE/'statistical.json')
    z=report(read(HERE/'scenes.json'),data,read(GRID/'ieee-fig10-readings.json'))
    from evidence import compare
    compare(z,previous,'historical scores')
    need(table(previous)==(HERE/'statistical.csv').read_text('utf8'),'statistical panel')
    print('Figure 10',z['totals'])
    return z

if __name__=='__main__':main()
