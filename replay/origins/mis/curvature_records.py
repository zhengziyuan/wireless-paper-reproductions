"""Check and extend the branches still unresolved after the limited-memory run."""
from pathlib import Path
import argparse
import json
import time
import numpy as np
from aperture import HERE,read,need
from communication import Downlink,SNR
from sensing import Echo,RECOVERED,DECLARED
from curved import test,tests,solve

LABELS=('echo','comm','ensemble')


def previous(group,root=HERE):
    return [s for f in sorted((root/'continued').glob(group+'-*.json'))
              for s in read(f) if not s['certificate']['passed']]


def model_of(q):
    a=q['setting']
    if 'scene' in a:
        m=Echo(a['scene'],RECOVERED if q['law']=='archive'else DECLARED)
        need(abs(m.eta-a['coefficient'])<=m.eta*1.e-12,'unchanged echo normalization')
        return m,10./np.log(10.)
    m=Downlink(a['first'],a['second'],a['users'])
    return m,SNR/m.scale


def additional(group,first,stop,cap,root=HERE,seconds=np.inf):
    started=time.perf_counter()
    check=tests()
    entries=previous(group,root)
    need(0<=first<stop<=len(entries),'subset of outstanding states')
    rows=[]
    for i in range(first,stop):
        q=entries[i]
        m,c=model_of(q)
        x=np.asarray(q['x'])
        directions=test(m,x,np.random.default_rng(128+q['index']))
        z=solve(m,x,cap)
        need(abs(z['initial']-q['terminal'])<1.e-8,'same limited-memory return')
        rows.append(dict(index=q['index'],law=q['law'],start=q['certificate'],check=directions,**z))
        if time.perf_counter()-started>=seconds:break
    return dict(group=group,first=first,stop=i+1,cap=cap,derivatives=check,rows=rows,
                time=time.perf_counter()-started)


def records(group,root=HERE):
    return [q for f in sorted((root/'curvature').glob(group+'-*.json'))for q in read(f)]


def audit(group,root=HERE):
    data=[]
    for source,q in zip(previous(group,root),records(group,root),strict=True):
        m,c=model_of(source)
        need(all(q[k]==source[k]for k in ('setting','index','law','seed')) and
             q['start']==source['certificate']and abs(q['before']-source['after'])<1.e-8,
             'unaltered starting point')
        need(abs(q['initial']-source['terminal'])<1.e-8 and q['steps']==len(q['trace']) and
             q['steps']<=q['cap'] and len(q['check'])==3 and max(q['check'])<2.e-7,'budget and derivatives')
        value=q['initial']
        for i,step in enumerate(q['trace']):
            need(i==step[0]and abs(step[1]-value)<1.e-8 and step[2]>=step[1]and 0.<step[5]<=1.,'step')
            value=step[2]
        cert=q['certificate']
        p=np.asarray(q['x'])
        z=m.payout(m.response(*m.angles(p))).max(axis=1)
        w=np.asarray(cert['multipliers'])
        f,J=m.gradient(p,np.asarray(cert['schedule']))
        g=float(np.linalg.norm(w@J))
        d=float(w@(f-f.min()))
        need(min(w)>-1.e-12 and abs(sum(w)-1.)<1.e-9 and max(abs(f-z))<1.e-8,'selected schedule')
        need(max(abs(g-cert['gradient']),abs(d-cert['slack']),abs(min(f)-value),
                 abs(min(f)-q['terminal']),abs(c*min(f)-q['after']))<1.e-7,'physical minimum and derivatives')
        need(cert['passed']==(cert['gradient']<=1.e-5 and cert['slack']<=1.e-6),'stopping status')
        data.append(dict(group=group,index=q['index'],law=q['law'],start=q['seed'],
             before=q['before'],after=q['after'],gain=q['after']-q['before'],
             initial_gradient=q['start']['gradient'],initial_slack=q['start']['slack'],
             steps=q['steps'],cap=q['cap'],calls=q['calls'],changes=q['branch_changes'],
             simultaneous_corrections=q['restored'],status=q['reason'],passed=cert['passed'],
             gradient=cert['gradient'],slack=cert['slack'],difference_check=max(q['check'])))
    return data


def summary(root=HERE):
    from comm_report import table
    allrows=[]
    totals={}
    for tag in LABELS:
        rows=audit(tag,root)
        totals[tag]=dict(count=len(rows),passed=sum(q['passed'] for q in rows),steps=sum(q['steps'] for q in rows),
              max_gain=max((q['gain']for q in rows),default=0.),
              max_error=max((q['difference_check']for q in rows),default=0.))
        allrows.extend(rows)
    return totals,table(allrows)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--group',choices=LABELS)
    cli.add_argument('--first',type=int,default=0)
    cli.add_argument('--stop',type=int)
    cli.add_argument('--cap',type=int)
    cli.add_argument('--output',type=Path)
    a=cli.parse_args()
    if a.group:
        n=len(previous(a.group))
        if n==0:
            print(a.group,'No outstanding states.')
        else:
            high=a.stop or n
            cap=a.cap or (40 if a.group=='echo'else 80)
            z=additional(a.group,a.first,high,cap)
            print('Checks passed',sum(t['certificate']['passed']for t in z['rows']),'of',len(z['rows']))
            if a.output:
                with a.output.open('x',encoding='utf8')as out:json.dump(z,out,allow_nan=False)
    else:
        from compare import tabular
        v,t=summary()
        tabular(t,HERE/'curvature.csv')
        print(v)
