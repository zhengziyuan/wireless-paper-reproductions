"""One independent destination-side refinement per transferred ISAC design.

Input to a complete run is a fresh full study produced with --mat in the
sibling isac directory. No plotted ordinates are used. The reference
channel and the transferred beam are fixed before each optimization.
"""
from pathlib import Path
import sys
import time
import argparse
import json
import csv
import io
import math
import numpy as np

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'isac'
sys.path.insert(0,str(BASE))
from channels import need
from plan import layout
from experiments import JOINT,read_packet,fields
from records import tables,validate,reuse,assert_nested
from polish import refine
from budget import core_metrics,MEASURES,export as exchange

# Cover power, aperture, user dimensions, rotation and weight regimes
# early. The pilot configurations are counted once in the complete run.
PILOT=(12,17,42,46,60,84,90,114,120,137,150,174,211,264,330,384)
ORDER=PILOT+tuple(i for i in range(390) if i not in PILOT)
VALUES=('utility','rate','nmse','w_residual','phase_residual','rotation_residual',
        'inv','overlap','power_error','modulus','box')
FIELDS=('id','seed','source','power_change','weight_change','range_change',
        'independent','source_stop',
        *('before_'+k for k in VALUES),*('after_'+k for k in VALUES),
        'steps','last','stop','small','misses','restricted','calls','dropped',
        'retained','attempt_delta')
INTEGER={'id','seed','source','power_change','weight_change','range_change','source_stop',
         'steps','stop','small','misses','restricted','calls','dropped','retained'}


def read_grid(primary):
    """Re-select all compatible candidates and verify archived source identities."""
    data=tables(primary/'scores')
    validate(data)
    pool=reuse(data)
    assert_nested(data,pool)
    seen=set()
    for f in sorted((primary/'selection').glob('source-*.csv')):
        src=np.loadtxt(f,delimiter=',',dtype=int,ndmin=2,skiprows=1)
        for v in src:
            i=int(v[0])
            need(i not in seen and np.array_equal(v[1:],pool[i]['source']),'per-seed selection')
            seen.add(i)
    need(seen==set(range(450)),'selection coverage')
    return data,pool


def packets(files):
    points=layout()[0]
    results={}
    for path in files:
        for record in read_packet(path):
            i=int(record['id'])
            need(i not in results and 0<=i<len(points),'unique original setting ID')
            need(np.array_equal(points[i].vector(),np.ravel(record['config'])),'source setup')
            scores=fields(record['records'])
            need(np.array_equal(scores['seed'],np.arange(1,101)),'source seed order')
            if i<390:
                results[i]=record
    need(set(results)==set(range(390)),'primary source states')
    return results


def inherit(i,bank,chosen):
    """Construct one batch from the saved complex arrays at each winning source."""
    p=layout()[0]
    t=p[i]
    positions=np.flatnonzero(chosen[i]['source']!=i)
    source=chosen[i]['source'][positions]
    need(not t.rear and 0<=i<390,'main experiment')
    if not len(source):
        return None
    coeff=np.empty(len(source))
    labels=[]
    for k in source:
        s=p[k]
        need(k!=i and 0<=k<390 and t.contains(s),'source compatibility')
        labels.append([t.dbm!=s.dbm,t.rho!=s.rho,(t.bs,t.ris)!=(s.bs,s.ris)])
    for j,k in enumerate(source):
        coeff[j]=math.sqrt(t.power/p[k].power)
    def grab(field):
        return np.stack([bank[int(k)][field][j] for j,k in zip(positions,source,strict=True)])
    w0=grab('w')
    start=(coeff[:,None,None]*w0,grab('phase'),grab('angle'))
    return positions,source,np.asarray(labels,int).T,w0,start


def evidence_packet(i,p,state,values):
    return dict(id=i,config=np.asarray(p.vector(),float),w=state[0],phase=state[1],angle=state[2],
                records=np.column_stack([values[k] for k in MEASURES]))


def example(i,source,w0,pack0,pack1):
    def encode(x):
        return [x.real.ravel().tolist(),x.imag.ravel().tolist()]
    def show(packet):
        return dict(beam=encode(packet['w'][0]),phase=encode(packet['phase'][0]),
                    angles=packet['angle'][0].tolist(),scores=packet['records'][0].tolist())
    return dict(id=int(i),source=int(source[0]),seed=int(pack0['records'][0,0]),
                original_beam=encode(w0[0]),before=show(pack0),after=show(pack1))


def check_geometry(values):
    for key in MEASURES:
        need(np.isfinite(values[key]).all(),'finite '+key)
    need(max(values[k].max() for k in ('box','modulus','power_error'))<1.e-9,'physical feasibility')
    need(values['overlap'].min()>1.e-14 and values['inv'].min()>0.,'positive optimal scale')
    need(values['rate'].min()>=0. and 0.<=values['nmse'].min()<=values['nmse'].max()<=1.+1.e-10,
         'rate and error domain')


def apply_pass(p,seeds,start):
    """Use exactly the main joint policy, including its ordinary line budget."""
    x=p.active(seeds)
    first=core_metrics(seeds,x.diagnostics(*start))
    check_geometry(first)
    trial,trace,history=refine(x,start,JOINT)
    need(np.min(np.diff(history,axis=0))>=-1.e-8 and
         np.max(abs(first['utility']-history[0]))<1.e-8,'transfer and monotone search')
    attempted=trace['utility']-first['utility']
    need(np.min(attempted)>=-1.e-8,'material objective decrease')
    # Compare in physical coordinates. Even round-off losses are discarded.
    keep=attempted<0.
    for z,a in zip(trial,start,strict=True):
        z[keep]=a[keep]
    last=core_metrics(seeds,x.diagnostics(*trial))
    check_geometry(last)
    need(np.all(last['utility']>=first['utility']) and
         np.max(abs(last['utility']-first['utility']-np.maximum(attempted,0.)))<1.e-8,
         'retain every initial feasible score')
    return trial,first,last,trace,keep,attempted


def one(i,raw,pool,bank):
    selection=inherit(i,bank,pool)
    if selection is None:
        return None
    positions,source,labels,w0,start=selection
    n=len(positions)
    p=layout()[0][i]
    ids=positions+1
    final,first,last,h,keep,attempted=apply_pass(p,ids,start)
    for metric in ('utility','rate','nmse'):
        need(np.max(abs(first[metric]-pool[i][metric][positions]))<1.e-8,'transferred '+metric)
    independent=raw[i]['rate'][positions]-p.rho*raw[i]['nmse'][positions]
    before=evidence_packet(2000+i,p,start,first)
    after=evidence_packet(3000+i,p,final,last)
    table=dict(id=np.full(n,i,int),seed=ids,source=source,power_change=labels[0],
        weight_change=labels[1],range_change=labels[2],independent=independent,
        source_stop=np.array([raw[int(k)]['joint_stop'][j]for j,k in zip(positions,source,strict=True)]))
    for label,vals in (('before',first),('after',last)):
        for k in VALUES:
            table[label+'_'+k]=vals[k]
    table.update(steps=h['steps'],last=h['last'],stop=h['small_stop'].astype(int),small=h['small'],
        misses=h['misses'],restricted=h['restricted'],calls=h['calls'],dropped=h['dropped'],
        retained=keep.astype(int),attempt_delta=attempted)
    need(tuple(table)==FIELDS and all(v.shape==(n,)and np.isfinite(v).all()for v in table.values()),
         'complete records')
    note=dict(id=int(i),n=n,met=int(table['stop'].sum()),retained=int(keep.sum()),
              safeguards=h['scale_checks'],mean_before=float(first['utility'].mean()),
              mean_after=float(last['utility'].mean()),gain=float((last['utility']-first['utility']).mean()),
              sample=example(i,source,w0,before,after))
    return table,before,after,note


def render(cases):
    out=io.StringIO()
    w=csv.writer(out,lineterminator='\n')
    w.writerow(FIELDS)
    for table in cases:
        for row in zip(*(table[k] for k in FIELDS),strict=True):
            w.writerow([str(int(x)) if k in INTEGER else format(float(x),'.17g')
                        for k,x in zip(FIELDS,row,strict=True)])
    return out.getvalue()


def parse(text):
    rows=csv.reader(text.splitlines())
    need(tuple(next(rows))==FIELDS,'trial columns')
    records=np.array(list(rows),float)
    if not records.size:
        return {}
    need(np.isfinite(records).all() and records.shape[1]==len(FIELDS),'finite data')
    result={}
    for i in np.unique(records[:,0]):
        values=dict(zip(FIELDS,records[records[:,0]==i].T,strict=True))
        for field in INTEGER:
            a=values[field]
            need(np.array_equal(a,a.astype(int)),'integral '+field)
            values[field]=a.astype(int)
        result[int(i)]=values
    return result
