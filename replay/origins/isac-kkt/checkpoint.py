"""Recover identical starting states from a locally rebuilt pair of ISAC banks."""
from pathlib import Path
import argparse
import csv
import json
import sys
import time
import numpy as np
from second_order import ROOT,PRIMARY,need
from newton_phase import search,TOL,FLOOR
POLISH=ROOT.parent/'isac-polish'
sys.path.insert(0,str(POLISH))
from improve import layout,packets,check_geometry,core_metrics,MEASURES,exchange,evidence_packet
from rescan_fields import load_bank,state_map
from rescan import REPLACED

FIRST=(42,43,44,45,46,47,12,13,90,114,60,84,137,150,174,264,318,384)
ORDER=FIRST+tuple(i for i in range(390)if i not in FIRST)


class Bank:
    def __init__(self,original,after,polish=POLISH):
        self.designs=packets(original)
        self.changes=state_map(load_bank(after))
        self.ref=np.loadtxt(polish/'rescan-sources.csv',delimiter=',',dtype=int,skiprows=1)
        need(self.ref.shape==(390,101)and np.array_equal(self.ref[:,0],np.arange(390)),'source IDs')
        with (polish/'rescan-settings.csv').open(encoding='utf8')as f:
            self.means=list(csv.DictReader(f))

    def recover(self,i):
        points=layout()[0]
        point=points[i]
        states=[]
        ids=self.ref[i,1:]
        for j,k in enumerate(ids):
            refined=k>=REPLACED
            number=int(k-REPLACED if refined else k)
            p=points[number]
            need(0<=number<390 and point.contains(p),'compatible source')
            if refined:
                w,t,r=self.changes[number,j+1]
            else:
                ref=self.designs[number]
                w,t,r=(ref[tag][j]for tag in ('w','phase','angle'))
            states.append((w*math_scale(point.power,p.power),t,r))
        state=tuple(np.stack(y)for y in zip(*states,strict=True))
        x=point.active(np.arange(1,101))
        m=core_metrics(x.seed,x.diagnostics(*state))
        check_geometry(m)
        q=self.means[i]
        need(int(q['id'])==i and all(abs(m[key].mean()-float(q[key]))<1.e-7
               for key in ('utility','rate','nmse')),'full physical start')
        return x,state,ids,m


def math_scale(to,prior):
    return np.sqrt(to/prior)


def run(i,bank,seeds,cap,tol=TOL,keep=False):
    x,data,sources,initial=bank.recover(i)
    position=np.array(seeds,dtype=int)-1
    need(min(position)>=0 and max(position)<100 and len(set(position))==len(seeds),'seed choice')
    rows=[];results=[]
    for j in position:
        state=tuple(a[j]for a in data)
        result,q=search(x.subset([int(j)]),state,cap=cap,tol=tol,keep=keep)
        results.append(result)
        rows.append(q)
    state=tuple(np.stack(z)for z in zip(*results,strict=True))
    final=x.subset(position)
    diag=core_metrics(final.seed,final.diagnostics(*state))
    check_geometry(diag)
    start={k:v[position]for k,v in initial.items()}
    for h,key in [(start,'before'),(diag,'after')]:
        need(max(abs(h['utility']-np.array([r[key]for r in rows])))<1.e-7,'physical scores')
    packet=evidence_packet(5000+i,layout()[0][i],state,diag)
    return start,diag,rows,packet,sources[position]


def stats(i,start,diag,rows):
    diff=diag['utility']-start['utility']
    v=diff>1.e-7
    def count(d,t):
        return int(sum(max(v)<=t for v in zip(*(d[k]for k in
            ('w_residual','phase_residual','rotation_residual')),strict=True)))
    out=dict(id=i,count=len(rows),gain=float(diff.mean()),maximum=float(diff.max()),
          more=int(v.sum()),initial=count(start,1.e-2),after=count(diag,1.e-2),
          tighter=count(diag,1.e-5),steps=sum(q['steps']for q in rows),
          budget=sum(q['reason']=='budget'for q in rows),
          stalled=sum(q['reason']=='no_progress'for q in rows),
          newton=sum(q['steps']-q['cauchy']for q in rows))
    return out


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('primary',type=Path)
    cli.add_argument('extended',type=Path)
    cli.add_argument('--id',default=42,type=int,choices=range(390))
    cli.add_argument('--seeds',type=int,nargs='+',default=range(1,101))
    cli.add_argument('--steps',type=int,default=140)
    cli.add_argument('--exchange',type=Path)
    args=cli.parse_args()
    bank=Bank(sorted(args.primary.glob('states-*.mat')),
              sorted((args.extended/'exchange').glob('after-*.mat')),args.extended)
    start,diag,rows,pack,ids=run(args.id,bank,args.seeds,args.steps)
    print(stats(args.id,start,diag,rows))
    if args.exchange:exchange(args.exchange,[pack])
