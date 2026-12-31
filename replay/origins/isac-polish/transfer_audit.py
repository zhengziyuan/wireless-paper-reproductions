"""Recompute selection, target feasibility diagnostics and paired improvements."""
import csv
import io
import json
import math
from pathlib import Path
import numpy as np
from improve import (BASE,HERE,need,layout,read_grid,parse,check_geometry,
                     MEASURES,VALUES,JOINT)
from comparison import paired
from plan import GROUPS,STANDARD,SWEEP

RESIDUAL=('w_residual','phase_residual','rotation_residual')
METRICS=('utility','rate','nmse')
BANDS=(1.e-3,1.e-2,.1,1.)


def same(a,b,tol=1.e-8):
    a,b=np.asarray(a),np.asarray(b)
    need(a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all()
          and np.max(abs(a-b)/np.maximum(1.,abs(b)))<=tol,'numerical match')


def read_trials(folder=HERE):
    trials={}
    for file in sorted((folder/'scores').glob('changes-*.csv')):
        x=parse(file.read_text('utf8'))
        need(not set(trials).intersection(x),'unique destinations')
        trials.update(x)
    return trials


def source_sample(folder=HERE):
    samples={}
    for file in sorted((folder/'examples').glob('sample-*.json')):
        for z in json.loads(file.read_bytes()):
            key=z['id']
            need(key not in samples,'one case per nonempty destination')
            samples[key]=z
    return samples


def phase(y,tag):
    return dict(seed=y['seed'],**{k:y[tag+'_'+k]for k in VALUES})


def check_one(i,y,old,chosen,raw):
    points=layout()[0]
    z=points[i]
    source=chosen[i]['source']
    pos=np.flatnonzero(source!=i)
    need(not z.rear and len(pos)==len(y['seed']) and np.array_equal(y['id'],np.full(len(pos),i))
         and np.array_equal(y['seed'],pos+1) and np.array_equal(y['source'],source[pos]),
         'same transferred population')
    for a,j in enumerate(pos):
        k=int(source[j])
        s=points[k]
        need(k!=i and z.contains(s) and not s.rear and
             y['power_change'][a]==(z.dbm!=s.dbm) and y['weight_change'][a]==(z.rho!=s.rho)
             and y['range_change'][a]==((z.bs,z.ris)!=(s.bs,s.ris))
             and y['source_stop'][a]==raw[k]['joint_stop'][j],'compatible source')
    need(np.all(y['power_change']+y['weight_change']+y['range_change']>=1),'different setting')
    a,b=phase(y,'before'),phase(y,'after')
    for v in (a,b):
        check_geometry(v)
        need(all(np.min(v[key])>=0. for key in (*RESIDUAL,'box','modulus','power_error')),
             'nonnegative residuals and violations')
        same(v['utility'],v['rate']-z.rho*v['nmse'])
    for k in METRICS:
        need(np.max(abs(a[k]-chosen[i][k][pos]))<1.e-8,'inherited '+k)
    same(y['independent'],old['utility'][pos])
    du=b['utility']-a['utility']
    need(np.min(du)>=0. and np.min(a['utility']-y['independent'])>=-1.e-8 and
         y['attempt_delta'].min()>=-1.e-8,'retain the two prior designs')
    same(du,np.maximum(y['attempt_delta'],0.))
    keep=y['retained'].astype(bool)
    need(np.array_equal(y['retained'],(y['attempt_delta']<0.).astype(int)),'retention record')
    if keep.any():
        for k in VALUES:
            same(a[k][keep],b[k][keep])
    met=y['stop']==1
    need(np.array_equal(met,y['small']>=JOINT.window) and np.all(y['last']>=-1.e-10)
          and all(np.all(y[key]>=0)for key in ('calls','small','misses','restricted','dropped'))
          and all(np.all(y[key]<=y['steps'])for key in ('small','misses','restricted','dropped')),
          'line-search and stop counters')
    need(np.isin(y['stop'],[0,1]).all() and np.all(y['steps']>=1) and
         np.all(y['steps']<=JOINT.steps) and np.all(y['calls']<=JOINT.line*y['steps'])
         and np.all(y['steps']>=y['misses']) and np.all(y['small']>=0),'iteration counters')
    need(np.all((~met)|((y['small']>=JOINT.window)&(y['steps']>=JOINT.min_steps)
         &(y['last']<JOINT.relative)))and
         np.all(met|(y['steps']==JOINT.steps)|(y['misses']>=3)),'stop rule')
    return pos


def estimate(v):
    return [float(v.mean()),float(np.std(v,ddof=1)/math.sqrt(len(v)))]


def assemble(trials,primary=BASE):
    raw,chosen=read_grid(primary)
    points,_=layout()
    results={}
    required={i for i in range(390) if np.any(chosen[i]['source']!=i)}
    need(set(trials)==required,'all changed settings only')
    for i,z in enumerate(points[:390]):
        old={k:raw[i][k]for k in ('rate','nmse')}
        old['utility']=old['rate']-z.rho*old['nmse']
        first={k:chosen[i][k].copy()for k in METRICS}
        last={k:first[k].copy()for k in METRICS}
        if i in required:
            y=trials[i]
            pos=check_one(i,y,old,chosen,raw)
            for k in METRICS:
                first[k][pos]=y['before_'+k]
                last[k][pos]=y['after_'+k]
        results[i]=dict(independent=old,inherited=first,refined=last)
    return results


def combine(trials,indices):
    values=[trials[i]for i in indices if i in trials]
    if not values:
        return None
    return {k:np.concatenate([r[k]for r in values])for k in values[0]}


def quart(v):
    return np.quantile(v,[.5,.9,.99,1.]).tolist()


def diagnostics(y,select=None,full=False):
    if y is None:
        return dict(n=0)
    if select is not None:
        y={k:v[select]for k,v in y.items()}
    n=len(y['id'])
    if not n:
        return dict(n=0)
    gain=y['after_utility']-y['before_utility']
    ok=y['stop']==1
    caps=(~ok)&(y['steps']==JOINT.steps)
    a=phase(y,'before')
    b=phase(y,'after')
    norm0=np.maximum.reduce([a[k]for k in RESIDUAL])
    norm1=np.maximum.reduce([b[k]for k in RESIDUAL])
    out=dict(n=n,stops=int(ok.sum()),caps=int(caps.sum()),stalls=int((~ok&~caps).sum()),
        retained=int(y['retained'].sum()),gain=float(gain.mean()),quartiles=quart(gain),
        increases=[int((gain>t).sum()) for t in (1.e-8,1.e-3,.01,.1,1.)],
        maximum_component=[quart(norm0),quart(norm1)],
        reduced=int((norm1<norm0-1.e-8).sum()),increased=int((norm1>norm0+1.e-8).sum()),
        thresholds=list(BANDS),all_components_small=[
            [int((v<=t).sum())for t in BANDS] for v in (norm0,norm1)])
    if full:
        out.update(steps=quart(y['steps']),trial_count=int(y['calls'].sum()),
            residuals={k:[quart(a[k]),quart(b[k])]for k in RESIDUAL},
            total_steps=int(y['steps'].sum()),misses=int(y['misses'].sum()),
            restricted=int(y['restricted'].sum()),dropped=int(y['dropped'].sum()),
            attempt_minimum=float(y['attempt_delta'].min()),
            feasible=[{k:float(v[k].max())for k in ('power_error','modulus','box')}for v in (a,b)],
            minimum_overlap=[float(v['overlap'].min())for v in (a,b)],
            input_changes=[int(y[k+'_change'].sum())for k in ('power','weight','range')])
    return out


def source_label(y):
    return y['power_change']+2*y['weight_change']+4*y['range_change']


def cell(i,y,r):
    z=layout()[0][i]
    base=r['independent']
    before=r['inherited']
    after=r['refined']
    n=0 if y is None else len(y['seed'])
    m=0 if y is None else int(y['stop'].sum())
    cap=0 if y is None else int(((y['stop']==0)&(y['steps']==JOINT.steps)).sum())
    retained=0 if y is None else int(y['retained'].sum())
    out=dict(id=i,rho=z.rho,channels=100,transfers=n,stops=m,caps=cap,stalls=n-m-cap,
             retained=retained)
    for label,stage in r.items():
        for k in METRICS:
            v,s=estimate(stage[k])
            out[label+'_'+k]=v
            out[label+'_'+k+'_se']=s
    for k in METRICS:
        mean,se,higher,lower=paired(after[k]-before[k])
        out[k+'_gain']=mean
        out[k+'_gain_se']=se
        out[k+'_up']=higher
        out[k+'_down']=lower
    out['total_utility_gain']=float((after['utility']-base['utility']).mean())
    return out


def display(trials,scores):
    points,names=layout()
    rows=[cell(i,trials.get(i),scores[i])for i in range(390)]
    series=[]
    contrasts=[]
    for axis,(figures,grid) in GROUPS.items():
        if not figures:
            continue
        modes=SWEEP if axis=='range' else STANDARD
        for x in grid:
            first=names[axis,x,next(iter(modes))]
            for label in modes:
                i=names[axis,x,label]
                series.append(dict(axis=axis,coordinate=x,scheme=label,**rows[i]))
                if i==first or axis=='range':
                    continue
                pair=dict(axis=axis,coordinate=x,scheme=label,id=i,reference=first)
                for stage in ('inherited','refined'):
                    for key in METRICS:
                        a=scores[first][stage][key]
                        b=scores[i][stage][key]
                        p=paired(a-b)
                        for field,v in zip(('mean','se','up','down'),p,strict=True):
                            pair[f'{stage}_{key}_{field}']=v
                contrasts.append(pair)
    return rows,series,contrasts


def methods(trials,scores):
    _,names=layout()
    groups=[]
    for axis,(figures,grid) in GROUPS.items():
        if not figures:
            continue
        for label in (SWEEP if axis=='range'else STANDARD):
            ids=[names[axis,x,label]for x in grid]
            delta=np.array([scores[i]['refined']['utility']-scores[i]['inherited']['utility']for i in ids])
            probe=diagnostics(combine(trials,ids))
            keys=('n','stops','caps','stalls','retained')
            groups.append(dict(axis=axis,scheme=label,points=len(ids),channels=delta.size,
                 **{k:probe.get(k,0)for k in keys},
                 mean_gain=float(delta.mean()),median_setting_gain=float(np.median(delta.mean(1))),
                 min_setting_gain=float(delta.mean(1).min()),max_setting_gain=float(delta.mean(1).max()),
                 conditional_gain=probe.get('gain'),
                 median_residual_before=probe['maximum_component'][0][0]if probe['n']else None,
                 median_residual_after=probe['maximum_component'][1][0]if probe['n']else None,
                 small_before=probe['all_components_small'][0][1]if probe['n']else 0,
                 small_after=probe['all_components_small'][1][1]if probe['n']else 0))
    return groups


def csv_data(entries):
    file=io.StringIO()
    out=csv.DictWriter(file,fieldnames=entries[0],lineterminator='\n')
    out.writeheader()
    out.writerows(entries)
    return file.getvalue()


def summary(trials,scores):
    p=layout()[0]
    values=combine(trials,range(390))
    need(values is not None,'at least one transferred solution')
    flags=source_label(values)
    breakdown={}
    for tag in range(1,8):
        if not np.any(flags==tag):
            continue
        title='+'.join(v for k,v in enumerate(('power','weight','range'))if (tag>>k)&1)
        breakdown[title]=diagnostics(values,flags==tag)
    rho=np.array([p[i].rho for i in values['id']])
    branches={label:diagnostics(values,mask)for label,mask in [
        ('rho_below_10',rho<10.),('rho_equal_10',rho==10.),('rho_above_10',rho>10.),
        ('source_met',values['source_stop']==1),('source_missed',values['source_stop']==0),
        ('target_met',values['stop']==1),('target_missed',values['stop']==0)]}
    movements={}
    for k in ('power','weight','range'):
        movements[k]=diagnostics(values,values[k+'_change']==1)
    overall=diagnostics(values,full=True)
    totals=[]
    for title,test in [('all',lambda i:True),('rho10',lambda i:p[i].rho==10.)]:
        population=[i for i in range(390)if test(i)]
        n=100*len(population)
        delta=np.concatenate([scores[i]['refined']['utility']-scores[i]['inherited']['utility']
                              for i in population])
        totals.append(dict(group=title,n=n,mean=float(delta.mean()),minimum=float(delta.min()),
           maximum=float(delta.max()),increased=int((delta>1.e-8).sum())))
    return dict(population=39000,changed_settings=len(trials),all=overall,
        changes=breakdown,overlapping=movements,subsets=branches,including_unchanged=totals)


def analyze(trials,primary=BASE):
    values=assemble(trials,primary)
    rows,axes,pairs=display(trials,values)
    by_scheme=methods(trials,values)
    totals=summary(trials,values)
    return dict(settings=csv_data(rows),axes=csv_data(axes),pairs=csv_data(pairs),
                methods=csv_data(by_scheme),summary=totals),values


def recalc(folder=HERE,primary=BASE):
    return analyze(read_trials(folder),primary)[0]


def compare(value,other):
    if isinstance(value,dict):
        need(set(value)==set(other),'summary fields')
        for key in value:
            compare(value[key],other[key])
    elif isinstance(value,list):
        for left,right in zip(value,other,strict=True):
            compare(left,right)
    elif value is None or isinstance(value,str):
        need(value==other,'summary label')
    else:
        same(value,other,1.e-9)


def verify_tables(folder=HERE,primary=BASE):
    result=recalc(folder,primary)
    for name,table in result.items():
        if name=='summary':
            compare(table,json.loads((folder/'summary.json').read_bytes()))
        else:
            rows=csv.reader((folder/(name+'.csv')).read_text('utf8').splitlines())
            for a,b in zip(csv.reader(table.splitlines()),rows,strict=True):
                for x,y in zip(a,b,strict=True):
                    if x!=y:
                        same(float(x),float(y),1.e-9)
    return result['summary']


def verify_native(trials,folder=HERE):
    evidence=json.loads((folder/'native.json').read_bytes())
    need(evidence['checked']==len(trials)*2 and
         evidence['count']==sum(len(v['id'])for v in trials.values())*2,'before and after coverage')
    need(list(evidence['keys'])==list(MEASURES[1:]) and
         max(evidence['peak'][:8])<1.e-8 and max(evidence['peak'][8:])<1.e-6,'native diagnostics')
    rows=evidence['cases']
    need(len(rows)==evidence['checked'] and [q['id']for q in rows]==evidence['ids'] and
         sum(q['n']for q in rows)==evidence['count'],'native counts and IDs')
    errors=np.array([q['err']for q in rows])
    need(np.isfinite(errors).all()and np.min(errors)>=0.,'native per-field errors')
    same(np.max(errors,axis=0),evidence['peak'],1.e-14)
    seen=set()
    for v in rows:
        k=v['id']
        need(k not in seen and 2000<=k<4000,'distinct checks')
        seen.add(k)
        mode='before' if k<3000 else 'after'
        y=trials[k%1000]
        need(v['n']==len(y['seed']),'native population size')
        a=phase(y,mode)
        same([a[m].mean()for m in ('rate','nmse','utility')],v['means'])
    need(seen=={offset+i for offset in (2000,3000)for i in trials},'all native receipts')
    return evidence['count']


if __name__=='__main__':
    out=verify_tables()
    print('Changed settings',out['changed_settings'],'selected designs',out['all']['n'])
    print('Native checks',verify_native(read_trials()))
