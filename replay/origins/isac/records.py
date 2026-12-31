"""Portable per-seed records and finite candidate comparison.

Every candidate is a computed physical design. The only transfer across
power budgets is a single positive rescaling of the full complex beam matrix.
No observations from the article are inputs to the comparison.
"""
from pathlib import Path
from collections import defaultdict
import json
import math
import numpy as np
from channels import need, NOISE
from experiments import KEYS,fields,profile
from plan import layout

HERE = Path(__file__).resolve().parent
STEP = 12
REALIZATIONS = 100
EXTRA = ('signal_1','signal_2','interference_1','interference_2')
COMPACT = ('initial','seeded','outer','block_stop','w_calls','phase_calls','angle_calls',
           'phase_misses','angle_misses','restarts','block_rate','block_nmse','iterations',
           'joint_stop','last','calls','misses','restricted','rate','nmse','w_residual',
           'phase_residual','rotation_residual','overlap','power_error','modulus','box')
COUNTS = {'outer','block_stop','w_calls','phase_calls','angle_calls','phase_misses',
          'angle_misses','restarts','iterations','joint_stop','calls','misses','restricted'}
LOSSLESS = {'rate','nmse','overlap',*EXTRA}


def signals(point,table,w,p,r):
    """Per-stream power components on the only dimension that sweeps power."""
    if point.shape!=(2,2) or point.k!=2:
        return {}
    x = point.active(table[:,0].astype(int))
    score = x.metrics(w,x.field(x.channels(r),p))
    z = fields(table)
    need(np.max(abs(score['rate']-z['rate']))<1.e-8,'rescore signals')
    data = np.column_stack((score['signal'],score['interference']-NOISE))
    need(np.min(data)>=-1.e-14,'nonnegative power components')
    return dict(zip(EXTRA,np.maximum(0.,data.T)))


def inputs_row(point,payload):
    table = payload['records']
    a = fields(table)
    return {**{k:a[k]for k in COMPACT},
            **signals(point,table,payload['w'],payload['phase'],payload['angle'])}


def render_table(ids,results):
    """Canonical text, with full precision on all quantities for reuse."""
    names = list(COMPACT)
    has = any('signal_1'in results[i] for i in ids)
    if has:
        names.extend(EXTRA)
    out = [','.join(['id','seed']+names)]
    for i in ids:
        c = results[i]
        for j in range(REALIZATIONS):
            row = [str(i),str(j+1)]
            for k in names:
                if k not in c:
                    row.append('')
                elif k in COUNTS:
                    row.append(str(int(c[k][j])))
                elif k in LOSSLESS:
                    row.append(format(float(c[k][j]),'.17g'))
                else:
                    row.append(format(float(c[k][j]),'.8g'))
            out.append(','.join(row))
    return '\n'.join(out)+'\n'


def load_table(text):
    lines = text.strip().splitlines()
    columns = lines[0].split(',')
    check = ['id','seed',*COMPACT]
    need(columns==check or columns==check+list(EXTRA),'table fields')
    records = {}
    for i,line in enumerate(lines[1:]):
        a = line.split(',')
        need(len(a)==len(columns),'row width')
        seed = i%REALIZATIONS+1
        key = int(a[0])
        need(int(a[1])==seed,'seed sequence')
        if seed==1:
            need(key not in records,'unique table setting')
            records[key] = {k:[]for k,v in zip(columns[2:],a[2:])if v}
        actual = {k:float(v)for k,v in zip(columns[2:],a[2:])if v}
        need(set(actual)==set(records[key]),'same populated fields')
        for k,val in actual.items():
            records[key][k].append(val)
    need(len(lines)==1+len(records)*REALIZATIONS,'full sample count')
    return {i:{k:np.array(v)for k,v in row.items()}for i,row in records.items()}


def tables(folder=HERE/'scores'):
    data = {}
    for path in sorted(folder.glob('batch-*.csv')):
        q = load_table(path.read_text('utf8'))
        need(not set(q).intersection(data),'exclusive table')
        data.update(q)
    return data


def validate(data):
    points = layout()[0]
    need(set(data)==set(range(len(points))),'complete unique settings')
    for i,point in enumerate(points):
        y = data[i]
        extras = point.shape==(2,2) and point.k==2
        need(set(y)==(set(COMPACT)|set(EXTRA) if extras else set(COMPACT)),'power components')
        need(all(v.shape==(100,) and np.isfinite(v).all() for v in y.values()),'finite population')
        for key in COUNTS:
            need(np.min(y[key])>=0. and np.all(y[key]==np.floor(y[key])),'integer counter')
        for key in ('block_stop','joint_stop'):
            need(np.max(y[key])<=1.,'boolean status')
        need(all(y[key].min()>=0. for key in ('rate','nmse','overlap')) and
             y['nmse'].max()<1.+1.e-10 and y['overlap'].min()>1.e-14,'metric domain')
        need(all(np.max(y[key])<1.e-9 for key in ('power_error','modulus','box')),'feasibility')
        method = profile()
        a,b = method['blocks'],method['joint']
        need((y['outer']<=a['outer']).all() and (y['iterations']<=b['steps']).all() and
             np.all((y['outer']==a['outer'])|(y['block_stop']==1.)),'outer budget')
        need(np.all((y['joint_stop']==0)|(y['last']<b['relative']+1.e-13)),'last improvement')
        need(np.all((y['iterations']==b['steps'])|(y['joint_stop']==1)|(y['misses']>=3)),
             'explicit joint exit')
        block = y['block_rate']-point.rho*y['block_nmse']
        final = y['rate']-point.rho*y['nmse']
        tol = 2.e-6+point.rho*1.e-7
        need(np.all(y['seeded']>=y['initial']-tol) and np.all(block>=y['seeded']-tol)
             and np.all(final>=block-tol),'monotone recorded stages')
        if extras:
            need(np.max(np.abs(transfer(y,1.)-y['rate']))<1.e-9,'signal decomposition')


def transfer(row,ratio):
    """Interference and wanted power scale together. Thermal noise stays fixed."""
    return sum(np.log2(1.+ratio*row[f'signal_{k}']/(NOISE+ratio*row[f'interference_{k}']))
               for k in (1,2))


def reuse(data):
    """Envelope over compatible designs for each realization, before averaging."""
    items = layout()[0]
    candidates = defaultdict(list)
    for i,item in enumerate(items):
        candidates[item.family].append(i)
    chosen = {}
    for i,point in enumerate(items):
        rate,nmse = data[i]['rate'].copy(),data[i]['nmse'].copy()
        index = np.full(REALIZATIONS,i,int)
        best = rate-point.rho*nmse
        for j in candidates[point.family]:
            source = items[j]
            if i==j or not point.contains(source):
                continue
            row = data[j]
            r = row['rate'] if point.dbm==source.dbm else transfer(row,point.power/source.power)
            loss = row['nmse']
            value = r-point.rho*loss
            # Rescaling a beam changes absolute target overlap in direct
            # proportion to power. Keep the same numerical guard at the
            # destination, including when transferring down in power.
            ratio = point.power/source.power
            take = (value>best)&(row['overlap']*ratio>1.e-14)
            index[take] = j
            best[take] = value[take]
            rate[take] = r[take]
            nmse[take] = loss[take]
        chosen[i] = dict(rate=rate,nmse=nmse,utility=best,source=index)
    return chosen


def assert_nested(data,chosen):
    points = layout()[0]
    for i,x in enumerate(points):
        y = chosen[i]
        need(np.all(y['utility']>=data[i]['rate']-x.rho*data[i]['nmse']-1.e-10),'retain own design')
        for source in np.unique(y['source']):
            mask = y['source']==source
            ratio = x.power/points[source].power
            need(np.all(data[source]['overlap'][mask]*ratio>1.e-14),'transferred overlap')
        for j,z in enumerate(points):
            if i==j or not x.contains(z):
                continue
            w = chosen[j]
            if x.rho==z.rho and x.dbm>=z.dbm:
                need(np.min(y['utility']-w['utility'])>=-1.e-9,'nested feasible bounds')
            if x.rho>z.rho and x.dbm==z.dbm and z.contains(x):
                need(np.all(y['nmse']<=w['nmse']+1.e-9) and
                     np.all(y['rate']<=w['rate']+1.e-9),'weighted slope order')
