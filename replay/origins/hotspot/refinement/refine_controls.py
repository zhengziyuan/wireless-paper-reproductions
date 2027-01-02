"""Local second-order continuations of all missed stopping tests.

The physical tables, intervals and original stopping counts are immutable
inputs. This separate audit asks how much power/phase refinement can still
change the delivered rate on exactly the same realizations.
"""
from pathlib import Path
import sys
import csv
import io
import math
import argparse
import numpy as np

HERE=Path(__file__).resolve().parent
TOP=HERE.parent
for p in (TOP,TOP/'apertures',TOP/'minimum',TOP/'continuation'):
    sys.path.insert(0,str(p))
import follow
import deliver
import replay_sum
from channel_finish import optimize
from instant_solver import evaluate,downlink,residuals
from channel import combine,need
from transfer import grid,limits

CODES=('minimum','apertures','continuation')
CUT=1.e-5
HEAD=['source','setting','method','draw','users','before','after','old_gap','old_phase',
      'gap','phase','steps','passed','watts','margin','weakest']
HEAD+=['share'+str(i)for i in range(6)]
HEAD+=['phase'+str(i)for i in range(25)]
HEAD+=['price'+str(i)for i in range(16)]


def pending(source):
    if source==0:
        data=deliver.prepare(1000)
        for i,floor in enumerate(deliver.FLOORS):
            z=deliver.load(i)
            for d in np.flatnonzero(~z['stopped']):
                yield (source,i,0,d),data,z['theta'][d],z['weights'][d],z['rates'][d].sum(),floor
    elif source==1:
        for j in range(1,8):
            prep=replay_sum.geometry(j)
            for k,method in enumerate(replay_sum.CASES):
                name=replay_sum.filename(j,method)
                content=(TOP/'apertures'/name).read_text(encoding='utf8')
                block=replay_sum.read_table(content)
                data=replay_sum.adjusted(j,method,*prep[:3])
                for t in block[block[:,1]==0]:
                    yield (source,j,k,int(t[0])),data,t[16:],t[10:16],t[7],0.
    else:
        need(source==2,'study')
        for j in follow.WORK:
            data=None
            u=follow.source(j)[0]['description']['users']
            for k,mode in enumerate(('follow','switch')):
                paths=sorted((TOP/'continuation').glob(f'case-{j:02d}-{mode}-*.csv'))
                values=[p.read_text(encoding='utf8')for p in paths]
                block=follow.parse(values,u)
                for t in block[block[:,5]==0]:
                    if data is None:data=follow.draws(j)
                    yield (source,j,k,int(t[0])),data,t[14+u:],t[14:14+u],t[11],0.


def measure(data,a,w,floor):
    h,g,b,p=data
    u=w.shape[1]
    fn=deliver.evaluator(floor)if floor else evaluate
    z=fn(h,g,b,a,w,p)
    gap,phase=residuals(z,w,True)
    _,rates,margin,watts=downlink(combine(h,g,b,a),z,16-u)
    need(np.min(rates)>floor-1.e-8 and np.min(margin)>-1.e-8 and
         max(abs(watts-100.))<1.e-8 and np.min(w)>=0. and
         abs(w.sum()-1.)<1.e-11,'physical feasibility')
    return np.array([rates.sum(),gap[0],phase[0],watts[0],margin[0],rates.min()]),z['p'][0]


def check(task,row=None):
    key,batch,a,w,previous,floor=task
    d=int(key[-1])
    data=[z[d:d+1] for j,z in enumerate(batch) if j!=3]
    s=w[None,:];t=a[None,:]
    before,_=measure(data,t,s,floor)
    need(abs(before[0]-previous)<1.e-7,'prior rate')
    if row is None:
        opt=optimize(data,t,s,'Joint',cap=40,
                     evaluator=deliver.evaluator(floor)if floor else None)
        w=np.array(opt['shares'])[None,:]
        y=np.array(opt['angles'])[None,:]
        n=opt['steps']
    else:
        need(np.array_equal(row[:5],[*key,s.shape[1]])and not row[16+s.shape[1]:22].any(),'ID and padding')
        w=row[None,16:16+s.shape[1]]
        y=row[None,22:47]
        n=int(row[11])
    result,p=measure(data,y,w,floor)
    need(0<=n<=40 and result[0]>=before[0]-1.e-8,'work and improvement')
    passed=int(max(result[1:3])<=CUT)
    expected=np.r_[key,s.shape[1],before[0],result[0],before[1:3],result[1:3],
                 n,passed,result[3:],w[0],np.zeros(6-s.shape[1]),y[0],p]
    need(len(expected)==len(HEAD)and np.all(np.isfinite(expected)),'columns')
    if row is not None:need(max(abs(expected-row))<1.e-7,'cold reconstruction')
    return expected

def stats(z):
    n=len(z)
    if not n:return dict(attempts=0,passed=0,steps=0,largest=0.,gain=0.,total=0.)
    t=z[:,6]-z[:,5]
    return dict(attempts=n,passed=int(z[:,12].sum()),steps=int(z[:,11].sum()),
        largest=float(z[:,9:11].max()),gain=float(max(abs(t))),total=float(t.sum()))


def produce(k,folder=None):
    old=None
    if folder is not None:
        master=[]
        for f in sorted(folder.glob(CODES[k]+'-*.csv')):
            text=f.read_text(encoding='utf8')
            need(text.splitlines()[0]==','.join(HEAD),'headers')
            master.extend(np.loadtxt(io.StringIO(text),delimiter=',',skiprows=1,ndmin=2))
        old=master
    with limits(100.,10.**.3):
        samples=[]
        for i,task in enumerate(pending(k)):
            samples.append(check(task,old[i]if old is not None else None))
    if old is not None:need(len(samples)==len(old),'all missed cases')
    z=np.asarray(samples)
    records=[]
    for k0 in range(0,len(samples),450):
        buf=io.StringIO()
        fmt=['%d']*5+['%.16g']*6+['%d']*2+['%.16g']*(len(HEAD)-13)
        np.savetxt(buf,z[k0:k0+450],fmt=fmt,delimiter=',',header=','.join(HEAD),comments='')
        records.append(buf.getvalue())
    return dict(source=k,measures=stats(z),tables=records)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',type=Path,help='recompute the corrections in a new folder')
    ap.add_argument('--study',choices=CODES)
    opt=ap.parse_args()
    if opt.output:opt.output.mkdir(exist_ok=False,parents=True)
    for k,label in enumerate(CODES):
        if opt.study and opt.study!=label:continue
        result=produce(k,None if opt.output else HERE)
        print(label,result['measures'])
        if opt.output:
            for i,table in enumerate(result['tables']):
                with (opt.output/f'{label}-{i:02d}.csv').open('x',encoding='utf8',newline='')as f:f.write(table)
