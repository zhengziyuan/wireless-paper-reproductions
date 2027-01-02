"""Compare the two extra searches and the 39,000 previously chosen designs.

For a power change, the precoder entries scale, receiver noise
does not. A weight change affects the utility, not the physical design.
The controls are never mixed between users or across independent draws.
"""
from collections import Counter,defaultdict
import argparse
import math
from pathlib import Path
import numpy as np

from scope import (ROOT,HERE,read,source,load,cases,write,layout,diagnostics,
                   DIST,FLOOR,TOL,CHANGE,need,near,stable)
from review_reception import COLUMNS,csv_text,pivots
from gather import states,prep
from channels import NOISE
from model import TINY
from review import target_powers

MATERIAL=1.e-7
# Numerical ties use an absolute utility difference, independent of the
# material-change threshold and of either stationarity diagnostic.
TIE=2.e-12
KEYS=('utility','rate','nmse')


def pool(folder=HERE):
    after=states(ROOT/'extension','after')
    new=cases(folder/'results')
    need(len(after)==245 and len(new)==1831,'candidate bank size')
    return [('extra',r)for r in after]+[('receiving',r)for r in new]


def measures(key,kind,r):
    x,z=prep(r) if kind=='extra'else load(r)
    w,t,g=z
    f=x.field(x.channels(g[None]),t[None])[0]
    powers=abs(f.conj().T@w)**2
    u=powers[:x.k].copy()
    sig=np.diag(u).copy()
    np.fill_diagonal(u,0.)
    inter=u.sum(1)
    p=powers[x.k:].sum(1)
    square=p@p
    overlap=p@x.desired
    need(overlap>FLOOR and square>TINY,'positive sensing profile')
    nmse=1.-overlap**2/(x.energy*square)
    # Re-evaluate the guard at high precision only when the maximum
    # possible downward power scaling can put the design near the floor.
    point=layout()[0][r['id']]
    scale=min(q.power/point.power for q in layout()[0][:390]if q.contains(point))
    corrected=overlap
    if scale*overlap<=1.00001*FLOOR:
        corrected=target_powers(x,z)['decimal_overlap']
        need(abs(overlap-corrected)<2.e-6*overlap,'normalized overlap')
    record=dict(label=key,kind=kind,id=r['id'],seed=r['seed'],
                signal=sig.tolist(),interference=inter.tolist(),square=float(square),
                overlap=float(overlap),guard=float(corrected),nmse=float(nmse))
    return record,z


def evaluate(target,old,bank):
    """Check every eligible offer with the full channel and with scalars."""
    ps=layout()[0]
    p=ps[target]
    choices=defaultdict(list)
    rows=[(q,s)for q,s in bank if p.contains(ps[q['id']])]
    logs=[dict(eligible=0,admitted=0,material=0)for _ in range(100)]
    for a in range(0,len(rows),128):
        part=rows[a:a+128]
        x=p.active([q['seed']for q,s in part])
        ratio=np.array([p.power/ps[q['id']].power for q,s in part])
        w,t,g=[np.stack(z)for z in zip(*(s for q,s in part),strict=True)]
        w*=np.sqrt(ratio)[:,None,None]
        ch=x.channels(g)
        need(stable(x,ch).all(),'same visibility')
        d=x.metrics(w,x.field(ch,t))
        for j,(q,_)in enumerate(part):
            seed=q['seed']
            score=logs[seed-1]
            need(seed==int(x.seed[j])and old[seed-1]['id']==str(target),'same draw')
            score['eligible']+=1
            z=float(ratio[j])
            gain=q['signal']
            other=q['interference']
            rate=math.fsum(math.log2(1.+s/(v+NOISE/z))for s,v in zip(gain,other,strict=True))
            u=rate-p.rho*q['nmse']
            overlap=q['overlap']*z
            need(abs(overlap-d['overlap'][j])<=2.e-6*overlap,'overlap after rescaling')
            if not (min(overlap,d['overlap'][j],q['guard']*z)>FLOOR and
                    q['square']*z*z>TINY and d['inv'][j]>0.):
                continue
            score['admitted']+=1
            for name,v in zip(KEYS,(u,rate,q['nmse']),strict=True):
                near(v,d[name][j],1.e-8)
            inc=u-float(old[seed-1]['utility'])
            if inc>MATERIAL:score['material']+=1
            choices[seed].append((float(u),q,z))
    return choices,logs


def decide(i,seed,prev,choices):
    """Maximize the union, preserving a verified close receiving refinement."""
    if not choices:return None
    old=float(prev['utility'])
    top=max(old,max(v for v,q,z in choices))
    local=[row for row in choices if row[1]['id']==i and row[1]['kind']=='receiving'
           and row[0]>=top-TIE]
    if old>=top-TIE:
        # The local outcome has its own close-tie arithmetic check. A
        # numerically tied foreign candidate cannot replace the incumbent.
        return local[0] if local else None
    return min((row for row in choices if row[0]>=top-TIE),
               key=lambda row:(row[1]['id']!=i,row[1]['label']))


def rescore(i,q,ratio,bank):
    expected,state=bank[q['label']]
    need(q==expected,'source label')
    w,t,r=state
    return layout()[0][i].active([q['seed']]),(w*np.sqrt(ratio),t,r)


def solve(folder=HERE):
    bank=[measures(j,k,r)for j,(k,r)in enumerate(pool(folder))]
    changes=[]
    totals=[]
    for i in range(390):
        old=source(i)
        choices,logs=evaluate(i,old,bank)
        events=Counter()
        for seed,r in enumerate(old,1):
            q=decide(i,seed,r,choices[seed])
            if q is None:continue
            predicted,z,scale=q
            x,s=rescore(i,z,scale,bank)
            d=diagnostics(x,s)
            near(predicted,d['utility'],1.e-8)
            inc=d['utility']-float(r['utility'])
            need(inc>=-1.e-8,'utility safeguard')
            _,tests=pivots(x,s,d)
            row=dict(id=i,seed=seed,label=z['label'],kind=z['kind'],origin=z['id'],
                     old_source=int(r['source']),scale=scale,**logs[seed-1],
                     **{k:d[k]for k in COLUMNS},**tests,
                     change_utility=inc,change_rate=d['rate']-float(r['rate']),
                     change_nmse=d['nmse']-float(r['nmse']))
            changes.append(row)
            events['used']+=1
            events['improved']+=int(inc>MATERIAL)
            events['moved']+=int(z['id']!=i)
        totals.append(dict(id=i,eligible=sum(v['eligible']for v in logs),
                           admitted=sum(v['admitted']for v in logs),
                           material=sum(v['material']for v in logs),
                           used=events['used'],improved=events['improved'],moved=events['moved']))
    return [q for q,s in bank],totals,changes


def products(folder=HERE):
    bank,logs,changes=solve(folder)
    result={'counts.csv':csv_text(logs)}
    for j in range(0,len(bank),500):
        result[f'signals-{j//500:02d}.json']=bank[j:j+500]
    for j in range(0,len(changes),400):
        result[f'changed-{j//400:02d}.csv']=csv_text(changes[j:j+400])
    return result


if __name__=='__main__':
    cmd=argparse.ArgumentParser(description=__doc__)
    cmd.add_argument('output',type=Path,help='new directory for the independent exchange')
    a=cmd.parse_args()
    a.output.mkdir(parents=True)
    for name,value in products().items():
        if name.endswith('.json'):
            write(a.output/name,value)
        else:
            with (a.output/name).open('x',encoding='utf8',newline='')as f:f.write(value)
        print(name)
