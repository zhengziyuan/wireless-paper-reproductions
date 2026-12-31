"""Apply a single additional, bounded pass to every missed primary stop.

The 39,000 original outcomes remain the reference. The augmented means
replace only the 2,149 returns that missed the joint objective stop.
A check on all seeds, including earlier successes, is in budget.py.
"""
from pathlib import Path
import argparse
import json
import io
import csv
import numpy as np

from budget import core_metrics,MEASURES,export,table
from experiments import fields,solve
from channels import need
from plan import layout
from polish import refine,Refinement
from records import tables
from comparison import paired,average

HERE=Path(__file__).resolve().parent
SECOND=Refinement(steps=720,line=36)
COLUMNS=('id',*MEASURES,'previous','prior_steps','prior_last','steps','stop','last',
         'misses','calls','restricted')


def trial(n,source=None):
    need(0<=n<390,'primary setting')
    if source is None:
        _,source=solve(n)
    point=layout()[0][n]
    need(np.array_equal(np.ravel(source['config']),point.vector()),'configuration')
    before=fields(source['records'])
    need(np.array_equal(before['seed'],np.arange(1,101)),'full prior bank')
    selected=np.flatnonzero(before['joint_stop']==0)
    if not len(selected):
        return {},None,[]
    ids=selected+1
    x=point.active(ids)
    anchor=tuple(source[key][selected]for key in ('w','phase','angle'))
    expected=before['utility'][selected]
    verified=x.diagnostics(*anchor)
    need(np.max(abs(expected-verified['utility']))<1.e-8,'continuation starts on prior state')
    state,z,h=refine(x,anchor,SECOND)
    need(np.min(np.diff(h,axis=0))>=-1.e-8 and np.min(z['utility']-expected)>=-1.e-8,
         'additional pass cannot lose objective')
    v=dict(id=np.full(len(ids),n,int),**core_metrics(ids,z),previous=expected,
        prior_steps=before['iterations'][selected],prior_last=before['last'][selected],
        steps=z['steps'],stop=z['small_stop'].astype(int),last=z['last'],
        misses=z['misses'],calls=z['calls'],restricted=z['restricted'])
    need(tuple(v)==COLUMNS and all(np.isfinite(a).all()for a in v.values()),'extension record')
    packet=dict(id=1000+n,config=np.asarray(point.vector(),float),
        w=state[0],phase=state[1],angle=state[2],records=np.column_stack([v[k]for k in MEASURES]))
    return v,packet,z['scale_checks']


def as_text(entries):
    populated=[x for x in entries if x]
    need(populated,'nonempty supplement')
    return table({k:np.concatenate([v[k]for v in populated]) for k in COLUMNS})


def from_text(text):
    f=csv.reader(text.splitlines())
    need(tuple(next(f))==COLUMNS,'extension columns')
    data=np.array(list(f),float)
    need(np.isfinite(data).all()and data.shape[1]==len(COLUMNS),'finite extension table')
    out={}
    for i in np.unique(data[:,0]):
        need(i==int(i),'integer identity')
        out[int(i)]=dict(zip(COLUMNS,data[data[:,0]==i].T,strict=True))
    return out


def load(directory=HERE/'restart'):
    entries={}
    for f in sorted(directory.glob('retry-*.csv')):
        d=from_text(f.read_text('utf8'))
        need(not set(d).intersection(entries),'exclusive passes')
        entries.update(d)
    return entries


def summary(primary,entries):
    points=layout()[0]
    changes=[]
    miss=[]
    gain=[]
    hit=[]
    stalled=[]
    for n in range(390):
        src=primary[n]
        spot=np.flatnonzero(src['joint_stop']==0)
        need((n in entries)==(len(spot)>0),'exhaustive retry list')
        if not len(spot):
            continue
        y=entries[n]
        need(np.array_equal(y['seed'],spot+1),'no seed filtering')
        point=points[n]
        original=src['rate']-point.rho*src['nmse']
        need(np.max(abs(original[spot]-y['previous']))<1.e-8 and
             np.array_equal(y['prior_steps'],src['iterations'][spot]),'identical original returns')
        need(np.max(abs(y['utility']-y['rate']+point.rho*y['nmse']))<1.e-8 and
             min(y['inv'].min(),y['overlap'].min())>0. and
             max(y[k].max()for k in ('power_error','modulus','box'))<1.e-9,'extension feasibility')
        need(np.isin(y['stop'],[0,1]).all()and (y['steps']<=SECOND.steps).all() and
             np.all((y['stop']==0)|(y['last']<SECOND.relative))and
             np.all((y['stop']==1)|(y['steps']==SECOND.steps)|(y['misses']>=3)),'extension exit')
        delta=y['utility']-y['previous']
        need(delta.min()>=-1.e-8,'nonnegative continuation gain')
        updated=original.copy()
        updated[spot]=y['utility']
        rate=src['rate'].copy()
        nmse=src['nmse'].copy()
        rate[spot]=y['rate']
        nmse[spot]=y['nmse']
        changes.append(dict(id=n,n=len(spot),new_stops=int(y['stop'].sum()),
            previous=average(original),utility=average(updated),rate=average(rate),nmse=average(nmse),
            gain=paired(updated-original)))
        miss.append(y['prior_steps']<360)
        gain.append(delta)
        hit.append(y['stop']==1)
        stalled.append((y['steps']<SECOND.steps)&(y['stop']==0))
    m,g,z,s=[np.concatenate(q) if q else np.array([],dtype=bool) for q in (miss,gain,hit,stalled)]
    expected=sum(int((primary[i]['joint_stop']==0).sum())for i in range(390))
    need(len(g)==expected and len(entries)==len(changes),'primary misses')
    def stats(select):
        inc=g[select]
        return dict(n=len(inc),stops=int(z[select].sum()),stalls=int(s[select].sum()),
              caps=int((~z[select]&~s[select]).sum()),mean_gain=average(inc) if len(inc) else None,
              quartiles=np.quantile(inc,[.25,.5,.75,.9,.99,1.]).tolist()if len(inc)else [],
              above_001=int((inc>.01).sum()),above_01=int((inc>.1).sum()))
    return dict(all=stats(np.ones(len(g),bool)),earlier_stalls=stats(m),earlier_caps=stats(~m),
        initial_stops=39000-len(g),after_stops=39000-len(g)+int(z.sum()),updated=changes)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--solve',type=int,help='repeat one complete 100-channel setting and continue its misses')
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    if args.solve is None:
        q=summary(tables(),load())
        print(json.dumps({k:v for k,v in q.items()if k!='updated'},indent=2))
    else:
        v,packet,checks=trial(args.solve)
        if packet is None:
            print('No missed objective stop')
        else:
            print(len(v['seed']),'extensions,',int(sum(v['stop'])),'additional stops')
            if args.output:
                args.output.mkdir(parents=True,exist_ok=False)
                file=args.output/f'retry-{args.solve:03d}.csv'
                with file.open('x',encoding='utf8',newline='\n')as f:
                    f.write(as_text([v]))
                export(file.with_suffix('.mat'),[packet])
