"""Replay the physical endpoints and check convergence labels and admission."""
from pathlib import Path
import csv
import io
import json
import math
import numpy as np
from reproduce import (HERE,METHODS,BUDGET,NSTUDY,NSTART,REL_STOP,ACTIVE_STOP,PHASE_STOP,
    need,unpack,score,channel_inputs,physical,outcomes,scatter,interval,service)
from optimize import start_state,objective,first_stage,translate,Active,covariances
from protection import schedule
from read_moments import los

ALL=METHODS+('Aligned','Refined')


def get(path):
    return json.loads((HERE/path).read_bytes())


def same(a,b,tol=1.e-8):
    if isinstance(a,dict):
        need(a.keys()==b.keys(),'equal fields')
        for k in a:same(a[k],b[k],tol)
    elif isinstance(a,(list,tuple)):
        for x,y in zip(a,b,strict=True):same(x,y,tol)
    elif type(a)in (bool,str,int)or a is None:
        need(a==b,'label or count')
    else:
        need(math.isclose(float(a),float(b),abs_tol=tol,rel_tol=tol),'numeric replay')


def check_row(r,m,target):
    need(abs(r['power']-BUDGET)<1.e-7 and r['margin']>=-1.e-8 and r['phase_error']<=1.e-10,
         'power, protected minimum, modulus')
    need(r['rate']>=r['first']-1.e-8 and r['outer']>=1 and r['evals']>=1,'monotone design')
    need(r['active_users']>0 and target+r['margin']>0,'service')
    stop=r['power_gap']<=ACTIVE_STOP and r['gradient']<=PHASE_STOP
    if m=='AO':stop=stop and r['relative']is not None and r['relative']<REL_STOP
    else:need(r['relative']is None and r['outer']==1,'two-stage or direct')
    need(stop==r['stopped'],'stopping tests')


def finite_differences(x,gate):
    # Avoid a maximum at an endpoint and choose a nonstationary phase.
    k=x['k'];u=x['users']
    p,a=start_state(u,0)
    eng=Active(covariances(x,p)[0],k,gate['target'],BUDGET,gate)
    z=eng.solve(a)
    g=z['gradient']
    error=0.
    step=1.e-5
    for pos in range(1,u):
        pair=np.eye(u)[pos]-np.eye(u)[0]
        v=(eng.solve(a+step*pair,False)['rate']-eng.solve(a-step*pair,False)['rate'])/(2*step)
        error=max(error,abs(v-pair@g)/max(1.,abs(v)))
    errors=[error]
    for fun in [objective(x,z['W']),first_stage(x)]:
        value,d=fun(p)
        errs=[]
        for j in range(25):
            s=np.eye(25)[j]
            v=(fun(p*np.exp(1j*s*step))[0]-fun(p*np.exp(-1j*s*step))[0])/(2*step)
            errs.append(abs(d[j]-v)/max(1.,abs(v),abs(value)))
        errors.append(max(errs))
    need(max(errors)<1.e-5,'central differences')
    return errors


def groups():
    for kind in ('historical','common','high'):
        for db in ((20,) if kind=='high' else (0,10,20)):
            q=get('physical-%s-%d.json'%(kind,db))
            for y,b in zip(q['rows'],q['states'],strict=True):
                need(y['U']==b['U']and y['profile']==kind==b['profile']and y['db']==db==b['db'],'axes')
                yield y,b['beams']


def compare(scene,g,y,beams):
    u=y['U'];db=y['db'];tag=y['profile']
    need(g['feasible']and y['target']==g['target']and y['draws']==NSTUDY,'input')
    name='-%s-%d-%d.json'%(tag,db,u)
    rows=get('runs/entries'+name);traces=get('runs/steps'+name)
    need(set(rows)==set(METHODS)==set(traces),'methods')
    for m in METHODS:
        q=rows[m];o=traces[m];stat=y['starts'][m]
        need([r['index']for r in q]==list(range(NSTART)),'all starts')
        for r in q:check_row(r,m,g['target'])
        best=max((r for r in q if r['stopped']),key=lambda t:t['rate'])
        need(best['index']==stat['selected']==o['index'] and sum(r['stopped']for r in q)==stat['used'],'selection')
        need(len(o['details'])==best['outer'],'winner trace')
        power,phase=o['details'][-1]
        same(best['rate'],phase['after']if m=='AO' else power['after'])
        same(best['rate'],y['points'][m]['moment'])
        a=np.array([r['rate']for r in q if r['stopped']])
        same([a.min(),np.median(a)],[stat['min'],stat['median']])
        need(int(np.sum(a>=best['rate']*.99))==stat['within_one_percent'],'start spread')
    draws=scatter(u)
    vals={}
    for m in ALL:
        x=channel_inputs(scene,g,m)
        p=unpack(beams[m]['p']);w=unpack(beams[m]['W'])
        v=y['points'][m]
        metrics=physical(x,g,p,w,v['moment'])
        vals[m],mc=outcomes(x,draws,g,p,w)
        same(dict(**metrics,mc=mc),v)
        if m in ('NoRIS','Refined'):same(service(x,g,p),y['scheduled'][m])
    for pair,d in y['paired'].items():
        a,b=pair.split('-')
        same(interval(vals[a]-vals[b]),d)
    x=channel_inputs(scene,g,'Refined')
    seq=y['polish']
    for t,r in zip(seq,seq[1:]):need(r['moment']>=t['moment']-1.e-8,'polish monotonicity')
    same(seq[-1]['moment'],y['points']['Refined']['moment'])
    if y['polish_pass']:
        C,_=covariances(x,p)
        engine=Active(C,x['k'],g['target'],BUDGET,g)
        z=engine.solve(translate(C,w,x['k']))
        need(np.linalg.norm(objective(x,w)(p)[1])<=PHASE_STOP+1.e-9 and
             z['stationarity']<=ACTIVE_STOP+1.e-9 and abs(z['rate']-seq[-1]['moment'])<=1.e-8,
             'post-phase active check')
    return finite_differences(x,g)


def table(records):
    buf=io.StringIO()
    w=csv.writer(buf,lineterminator='\n')
    w.writerow('profile db U protected_target method moment mc_mean mc_se mc_p10 mc_p90 active protected_margin '
               'worst_individual_outage avg_individual_outage any_outage start_count stopped median selected'.split())
    for y in records:
        for m in ALL:
            p=y['points'][m];a=p['mc'];z=y['starts'].get(m,{})
            w.writerow([y['profile'],y['db'],y['U'],y['target'],m,p['moment'],a['mean'],a['se'],a['p10'],a['p90'],
                p['active'],p['margin'],max(a['individual_outage']),sum(a['individual_outage'])/len(a['individual_outage']),
                a['any_outage'],*[z.get(k)for k in ('attempts','used','median','selected')]])
    return buf.getvalue()


def test():
    scenes=get('scenes.json')
    gate=get('admission.json')
    oracle=schedule(scenes)
    same(gate,oracle,1.e-7)
    for s,c in zip(scenes,get('steering.json'),strict=True):
        for t,k in zip(los(s),['H','G','R'],strict=True):
            need(np.max(abs(t-unpack(c[k])))<1.e-7,'line of sight')
    key=lambda t:(t['profile'],t['U'],t['db'])
    todo={key(v):v for v in gate['admission']if v['feasible']}
    data=[];errors=[]
    for y,states in groups():
        g=todo.pop(key(y))
        errors.append(compare(scenes[g['U']-1],g,y,states))
        data.append(y)
    need(len(data)==33 and not todo,'admission schedule')
    points=[v for t in data for v in t['points'].values()]
    a=[s for y in data for s in y['starts'].values()]
    return dict(checked=len(points),sampled=len(points)*NSTUDY,passes=sum(s['used']for s in a),
        attempts=sum(s['attempts']for s in a),refinements=sum(q['polish_pass']for q in data),
        maximum_differences=np.max(np.array(errors),axis=0).tolist(),served=[v['active']for v in points],
        moment_error=max(v['covariance_error']for v in points),modulus=max(v['modulus']for v in points),
        lowest_margin=min(v['margin']for v in points),power_error=max(abs(v['power']-BUDGET)for v in points),
        fallback_attempts=sum(len(q['alignment'])for q in data),
        fallback_pass=sum(t['passed']for q in data for t in q['alignment'])),table(data)


if __name__=='__main__':
    summary,csvtext=test()
    need((HERE/'physical.csv').read_text('utf8')==csvtext,'summary rows')
    print({k:v for k,v in summary.items()if k!='served'})
