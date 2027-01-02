"""Apply the same local optimization budget to all final ISAC settings."""
import time
import json
import csv
import io
import argparse
from pathlib import Path
from checkpoint import (np,ROOT,Bank,ORDER,run,stats,search,exchange,layout,
                        core_metrics,check_geometry,evidence_packet,need,MEASURES)
from rescan import components

FIELDS=('id','origin','reason','steps','trials','shrinks','held','cauchy',
        'mask_changes','minimum_cosine','start_gradient','start_utility',
        'along','binding','horizon','reaction','slack',*MEASURES)
OPTIONS=('residual','budget','no_progress','roundoff')


def datafile(rows):
    buff=io.StringIO()
    w=csv.writer(buff,lineterminator='\n')
    w.writerow(FIELDS)
    for r in rows:w.writerow(r)
    return buff.getvalue()


def coordinates(z):
    w,t,r=z
    return dict(w=[w.real.ravel().tolist(),w.imag.ravel().tolist()],
         phase=[t.real.tolist(),t.imag.tolist()],angles=r.tolist())


def one_case(i,bank,cap):
    tic=time.monotonic()
    start,result,rows,pack,links=run(i,bank,range(1,101),cap)
    report=stats(i,start,result,rows)
    values=[]
    for k,s in enumerate(rows):
        need(s['reason']in OPTIONS and s['steps']<=cap,'stop reason')
        values.append((i,links[k],s['reason'],s['steps'],s['trials'],s['shrinks'],
         s['held'],s['cauchy'],s['mask_changes'],s['minimum_cosine'],s['initial'],
         start['utility'][k],s['along'],s['binding'],s['horizon'],s['reaction'],
         s['slack'],*[result[name][k]for name in MEASURES]))
    power=components(dict(pack,id=3000+i))
    signal=power[1].tolist()if power else []
    # Preserve one full input and output per setting. Other individual
    # outcomes are represented by per-channel scores and diagnostics.
    first=0
    _,orig,_,_=bank.recover(i)
    witness=dict(id=i,seed=first+1,previous=coordinates([q[first]for q in orig]),
                 solution=coordinates([pack[k][first]for k in ('w','phase','angle')]))
    report['seconds']=time.monotonic()-tic
    return dict(report=report,csv=datafile(values),powers=signal,example=witness),pack


def decode(z,m):
    def combine(name):
        a,b=np.asarray(z[name])
        return a+1j*b
    return combine('w').reshape(m,-1),combine('phase'),np.array(z['angles'])


def example(obj,cap):
    i=obj['id'];j=obj['seed']
    p=layout()[0][i]
    x=p.active([j])
    start=decode(obj['previous'],p.m)
    test=decode(obj['solution'],p.m)
    def audit(state):
        d=core_metrics(x.seed,x.diagnostics(*(z[None]for z in state)))
        check_geometry(d)
        return d
    a=audit(start)
    b=audit(test)
    need(b['utility'][0]>=a['utility'][0]-1.e-9,'physical checkpoint')
    if cap:
        z,report=search(x,start,cap)
        return a,b,audit(z),report
    return a,b


def generate(bank,first,stop,cap,target,mat=False):
    target.mkdir(exist_ok=False,parents=True)
    for q in range(first,stop):
        i=ORDER[q]
        z,p=one_case(i,bank,cap)
        save(target,z)
        if mat:exchange(target/f'angular-{i:03d}.mat',[p])
        print(z['report'],flush=True)


def save(folder,record):
    i=record['report']['id']
    path=folder/f'run-{i:03d}.json'
    with path.open('x',encoding='utf8')as g:json.dump(record,g,allow_nan=False)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('primary',type=Path,help='original outputs including states-*.mat')
    cli.add_argument('additional',type=Path,help='transfer/rescan outputs including exchange/after-*.mat')
    cli.add_argument('destination',type=Path)
    cli.add_argument('--start',type=int,default=0)
    cli.add_argument('--stop',type=int,default=390)
    cli.add_argument('--steps',type=int,default=140)
    cli.add_argument('--mat',action='store_true')
    opt=cli.parse_args()
    need(0<=opt.start<opt.stop<=390 and opt.steps>=1,'range')
    bank=Bank(sorted(opt.primary.glob('states-*.mat')),
              sorted((opt.additional/'exchange').glob('after-*.mat')),opt.additional)
    generate(bank,opt.start,opt.stop,opt.steps,opt.destination,opt.mat)
