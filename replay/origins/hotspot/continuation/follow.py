"""Continue the exact Figure 4/8/9 alternating trajectory past 100 updates."""
import argparse
import csv
import json
import io
import sys
from pathlib import Path
import time
import numpy as np

HERE=Path(__file__).resolve().parent
TOP=HERE.parent
sys.path.insert(0,str(TOP))
from channel import need,combine
from instant_solver import evaluate,residuals,downlink,limits
from alternating import alternate
from transfer import grid,generate,parameters
from joint import joint

TOL=1.e-5
COUNT=1000
P=100.
TARGET=10**.3
WIDTH=500
SHORT=(0,23,24,25,26,27)
WORK=tuple(j for j in range(35)if j not in SHORT)


def source(j):
    t=json.loads((TOP/'transferred'/f'case-{j:02d}.json').read_bytes())
    need(j in range(35)and t['description']['watts']==P and
         t['description']['threshold']==TARGET and t['n']==COUNT,'physical series')
    a=t['methods']['Alternating']
    ids=np.array(sorted(a['limited']+a['blocked']),int)
    need(len(ids)==len(set(ids))==COUNT-a['stops'] and
         (j in SHORT)==(len(ids)==0),'original pending draws')
    need(grid()[j]==(t['panel'],t['index']),'model')
    return t,ids


def draws(j):
    data,idx,admit=generate(parameters(*grid()[j]),COUNT)
    need(np.array_equal(idx,np.arange(COUNT)) and not admit['excluded'],'full bank')
    return data


def columns(u):
    labels=['draw','steps','calls','start_calls','blocked','pass','gap','phase_norm',
            'rate100','rate200','rate400','rate600','power','margin']
    return labels+['share'+str(j)for j in range(u)]+['angle'+str(j)for j in range(25)]


def text(z,ids,initial,keep):
    # Each continuation gets up to 500 more outer steps. Count all line
    # searches, including additional objective calls after changing method.
    select=ids if keep else np.arange(len(ids))
    r=z['rates'][select]
    theta=z['theta'][select]
    shares=z['weights'][select]
    steps=z['steps'][select]+(0 if keep else 100)
    calls=z['evaluations'][select]+(0 if keep else initial['evaluations'][ids])
    path=z['path'][select]
    ix=np.array([100,200,400,600])-(0 if keep else 100)
    samples=path[:,ix]
    need(np.max(abs(samples[:,0]-initial['score'][ids]))<1.e-7,'same starting utility')
    need(np.max(abs(samples[:,-1]-r.sum(axis=1)))<1.e-7,'actual downlink')
    rows=np.column_stack([ids,steps,calls,initial['evaluations'][ids],z['blocked'][select],
       z['stopped'][select],z['gap'][select],z['angle'][select],samples,z['power'][select],
       z['margin'][select],shares,theta])
    output=[]
    for i in range(0,len(rows),WIDTH):
        a=rows[i:i+WIDTH]
        buf=io.StringIO()
        np.savetxt(buf,a,fmt=['%d']*6+['%.15g']*(a.shape[1]-6),
                   delimiter=',',comments='',header=','.join(columns(shares.shape[1])))
        value=buf.getvalue()
        need(len(value)<800000,'compact CSV')
        output.append(value)
    return output


def compare(j):
    """Use one uninterrupted run to retain the phase inverse Hessians."""
    t,ids=source(j)
    need(len(ids)>0,'these channels have stopped already')
    before=time.perf_counter()
    with limits(P,TARGET):
        data=draws(j)
        H,G,B,theta,p=data
        start={}
        full=alternate(*data,cap=600,capture=start)
        check=np.max(abs(start['score']-np.asarray(t['raw']['Alternating'])))
        need(check<1.e-7 and np.all(start['steps'][ids]==100),'same 100th step')
        tick=time.perf_counter()
        switch=joint(H[ids],G[ids],B[ids],start['theta'][ids],p[ids],500,initial=start['weights'][ids])
        end=time.perf_counter()
        rows=dict(follow=text(full,ids,start,True),switch=text(switch,ids,start,False))
    return dict(case=int(j),difference=float(check),count=len(ids),seconds=[tick-before,end-tick],rows=rows)


def parse(values,u):
    need(all(v.splitlines()[0]==','.join(columns(u))for v in values),'columns')
    out=np.vstack([np.loadtxt(io.StringIO(v),delimiter=',',skiprows=1,ndmin=2)for v in values])
    need(np.all(np.isfinite(out))and np.all(out[:,:6]==out[:,:6].astype(int))and
         np.min(out[:,:6])>=0. and np.max(out[:,4:6])<=1. and np.max(out[:,1])<=600 and
         np.min(out[:,2]-out[:,3])>=0 and np.min(out[:,1])>=100,'work and stop data')
    need(np.array_equal(out[:,5].astype(bool),
         (out[:,4]==0)&(out[:,6]<=TOL)&(out[:,7]<=TOL)),'reported stops')
    return out


def validate(j,rows):
    t,ids=source(j)
    data=draws(j)
    H,G,B,theta,p=[z[ids]for z in data]
    u=B.shape[1]
    out={}
    peaks={}
    for kind,values in rows.items():
        a=parse(values,u)
        need(np.array_equal(a[:,0],ids),'every initially unfinished trial')
        baseline=np.asarray(t['raw']['Alternating'])[ids]
        need(max(abs(a[:,8]-baseline))<1.e-7 and np.min(np.diff(a[:,8:12],axis=1))>=-1.e-9,
             'matched and monotone')
        s=a[:,14:14+u]
        r=a[:,14+u:]
        need(np.max(abs(s.sum(axis=1)-1.))<1.e-11 and s.min()>=0.,'simplex')
        obs=evaluate(H,G,B,r,s,p)
        gap,phase=residuals(obs,s,True)
        W,R,margin,power=downlink(combine(H,G,B,r),obs,16-u)
        err=np.max(abs(np.c_[gap,phase,R.sum(axis=1),power,margin]-a[:,[6,7,11,12,13]]))
        need(err<2.e-7 and min(margin)>=-1.e-8,'same channels and physical rates')
        peaks[kind]=float(err);out[kind]=a
    need(sorted(out)==['follow','switch'] and np.array_equal(out['follow'][:,3],out['switch'][:,3]),
         'shared history')
    return peaks,out


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('case',choices=WORK,type=int)
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    q=compare(args.case)
    with limits(P,TARGET):
        errors,table=validate(args.case,q['rows'])
    print('Additional updates on',q['count'],'draws. Physical checks',errors)
    if args.output:
        args.output.mkdir(exist_ok=False,parents=True)
        for kind,seq in q['rows'].items():
            for k,v in enumerate(seq):
                with (args.output/f"case-{args.case:02d}-{kind}-{k}.csv").open('x',encoding='utf8',newline='')as f:
                    f.write(v)
    for kind,a in table.items():
        print(kind,'mean change',np.mean(a[:,11]-a[:,8]),'reached tolerance',sum(a[:,5]))
