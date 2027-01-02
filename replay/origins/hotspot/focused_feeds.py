"""Common +3 dB service on the second, independently reconstructed footprint.

The old graphic does not enter the parameter selection, the optimizer or
the raw score computation. Two independent stored-data runs remain as
controls at their own search budgets.
"""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from shared_model import HERE,P,HIGH,fields,protect,need
from shared_study import METHODS,one,pack
from grid_math import inputs,draw,paired,z,HERE as GRID,expanded_moments

CASE=GRID.parent/'hotspot-fig10-case13-20261229'
FOCUS=HERE/'focused'


def source(i,lang='python'):
    need(1<=i<=18 and lang in ('python','matlab'),'case')
    return CASE/lang if i==13 else GRID/f'case-{i:02}'


def read(f):
    return json.loads(f.read_bytes())


def data(i):
    a=read(source(i)/'inputs.json')
    x,_,T,_=inputs(a)
    u=a['U'];d=a['satellite_db'];k=16-u
    need(i==6*d//10+u,'case identity')
    C=fields(x,np.ones(25))[:k]
    t=protect(C,HIGH,P)
    need(t['feasible'],'protected-only feasibility')
    return x,T,u,d,dict(target=HIGH,**t)


def receiver(x,method):
    if method!='NoRIS':return x
    return dict(x,ground_mean=np.zeros_like(x['ground_mean']),
                ground_variance=np.zeros_like(x['ground_variance']))


def state(scheme,y,k):
    W=z(y['W'])
    return dict(start_id=y['index'],value=y['score'],state=dict(no_ris=scheme=='NoRIS',
                 W=pack(np.roll(W,-k,axis=1)),phi=y['phase']))


def check_state(q,x):
    schemes=q['designs'];u=q['U'];k=16-u
    need(set(schemes)==set(METHODS),'methods')
    err=0.
    for name,a in schemes.items():
        t=a['trials']
        need(len(t)==q['starts']and a['index']==int(np.argmax([w['score']for w in t])),'restart')
        need(a['score']==t[a['index']]['score'],'selection')
        V=z(state(name,a,k)['state']['W'])
        p=z(a['phase'])
        need(V.shape==(16,16) and p.shape==(25,) and max(abs(abs(p)-1))<1.e-9,'geometry')
        C=expanded_moments(x,p,name=='NoRIS')[0]
        g=np.einsum('ij,aij->aj',V.conj(),C@V).real
        f=np.diag(g).copy()
        np.fill_diagonal(g,0.)
        ratios=f/(1.+g.sum(axis=1))
        err=max(err,max(abs(np.roll(ratios,k)-a['sinr'])),abs(a['score']-np.log2(1+ratios[:u]).sum()))
        need(min(ratios[u:])>=HIGH-1.e-8 and abs(np.linalg.norm(V)**2-P)<1.e-7,'powers')
    need(err<1.e-7,'order and second moments')
    return err


def solve(i,count=50):
    x,T,u,d,gate=data(i)
    designs={}
    for name in METHODS:
        problem=receiver(x,name)
        trials=[];score=-np.inf
        for j in range(count):
            t,p,w,s=one(problem,T,gate,name,j)
            trials.append(t)
            if t['score']>score:
                score=t['score']
                best=dict(index=j,score=score,W=pack(w),phase=pack(p),sinr=s.tolist())
        designs[name]=dict(**best,trials=trials)
    q=dict(case=i,U=u,db=d,gate=gate,starts=count,designs=designs)
    q['moment_check']=check_state(q,x)
    picks={name:state(name,a,16-u)for name,a in designs.items()}
    stats,samples=paired(x,picks)
    for name,v in designs.items():
        v['mc']=dict(**stats[name],samples=samples[name].round(10).tolist())
    return q


def baselines(i):
    return {lang:read(source(i,lang)/('monte_carlo.json'if i==13 else lang+'-samples.json'))
            for lang in ('python','matlab')}


def statistics(base,x):
    a=np.asarray(base['samples'],float)
    need(len(a)==len(x)==1000 and abs(a.mean()-base['sample_mean'])<1.e-8,'paired baseline')
    v=x-a
    return float(v.mean()),float(v.std(ddof=1)/math.sqrt(1000))


def verify(i,folder=FOCUS):
    q=read(folder/f'case-{i:02d}.json')
    x,T,u,d,gate=data(i)
    need((q['U'],q['db'],q['case'],q['starts'])==(u,d,i,50),'case')
    need(abs(q['gate']['required']-gate['required'])<1.e-7,'admission')
    check_state(q,x)
    picks={name:state(name,a,16-u)for name,a in q['designs'].items()}
    observed={name:a['mc']for name,a in q['designs'].items()}
    _,raw=paired(x,picks,observed)
    rows=[];prior=baselines(i)
    for name in METHODS:
        rec=q['designs'][name]
        v=raw[name]
        pairs={}
        for lang,w in prior.items():
            t=w[name];change,se=statistics(t,v)
            pairs[lang+'_mean']=t['sample_mean']
            pairs[lang+'_se']=t['se']
            pairs[lang+'_moment']=t['rate']
            pairs[lang+'_diff']=change
            pairs[lang+'_paired_se']=se
        same=raw['AO']-v
        rows.append(dict(case=i,U=u,db=d,method=name,required_w=gate['required'],moment=rec['score'],
              mean=rec['mc']['sample_mean'],se=rec['mc']['se'],n=1000,
              AO_difference=float(np.mean(same)),AO_paired_se=float(same.std(ddof=1)/math.sqrt(1000)),
              all_starts=50,stops=sum(t['stopped']for t in rec['trials']),
              selected=rec['index'],selected_stop=rec['trials'][rec['index']]['stopped'],
              min_protected=min(rec['sinr'][:16-u]),**pairs))
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('case',type=int,choices=range(1,19))
    p.add_argument('--starts',type=int,default=50,choices=range(1,51))
    p.add_argument('--output',type=Path)
    opt=p.parse_args()
    a=solve(opt.case,opt.starts)
    for m,v in a['designs'].items():
        print(m,v['score'],v['mc']['sample_mean'],sum(x['stopped']for x in v['trials']))
    if opt.output is not None:
        with opt.output.open('x',encoding='utf8')as f:json.dump(a,f,allow_nan=False)
