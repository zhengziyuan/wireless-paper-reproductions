"""Offer the requested protected SINR during assigned subframes at 100 W."""
import json
import math
import argparse
import numpy as np
from shared_model import (HERE,config,model,fields,projector,need,adj,link,P,HIGH,
                  protect,interval,squared)
from shared_study import METHODS,one,physical,score_sample,pack
from group_service import partitions
from uplink import Active

STARTS=50
FOLDER=HERE/'frames'


def scene(d,u):
    cfg=config(d,u)
    z=model(cfg)
    k=16-u
    C=fields(z,np.ones(25,complex))[:k]
    gate=interval(d)[u-1]['profiles']['requested']
    need(abs(gate['target']-HIGH)<1.e-12,'same target')
    if gate['feasible']:
        return dict(db=d,U=u,simultaneous=True,parts=[dict(users=list(range(k)),gate=gate)])
    h=z['nhu_mean']
    h=h/np.linalg.norm(h,axis=1)[:,None]
    gram=squared(h@adj(h));np.fill_diagonal(gram,0.)
    rng=np.random.default_rng([14546,k])
    for n in range(2,k+1):
        tests=[]
        for order,(_,_,subsets)in enumerate(partitions(gram,n,rng)):
            groups=[]
            for ids in subsets:
                t=protect(C[ids],HIGH,P)
                if not t['feasible']:break
                groups.append(dict(users=ids,gate=dict(target=HIGH,**t)))
            if len(groups)==n:
                cost=max(q['gate']['required']for q in groups)
                tests.append((cost,order,groups))
        if tests:
            cost,i,groups=min(tests)
            need(sorted(j for g in groups for j in g['users'])==list(range(k)),'balanced partition')
            return dict(db=d,U=u,simultaneous=False,parts=groups,valid=len(tests),rank=i,required=cost)
    raise ValueError('no feasible service grouping')


def law(cfg,group,surface):
    z=model(cfg,surface)
    for tag in ('nhu_mean','nhu_variance'):
        z[tag]=z[tag][group['users']]
    return z


def full(W,k,group):
    out=np.zeros((16,16),complex)
    out[:,group['users']+list(range(k,16))]=W
    return out


def verify(d,u,group):
    cfg=config(d,u);k=16-u
    z=law(cfg,group,True)
    gate=group['gate'];kk=len(group['users'])
    rng=np.random.default_rng([9905,d,u,kk])
    p=np.exp(1j*rng.normal(size=25))
    C=fields(z,p)
    a=Active(C,kk,HIGH,P,gate)
    s=np.full(u,1./u)
    y=a.solve(s)
    W=full(y['W'],k,group)
    val,S=physical(model(cfg),p,W)
    need(abs(val-y['rate'])<1.e-8 and min(S[group['users']])>=HIGH-1.e-8,'reduced to full')
    residual=0.
    for v in np.eye(u)-s:
        h=2.e-6
        left,right=[a.solve(s+r*v)['rate']for r in [-h,h]]
        err=abs((right-left)/(2*h)-y['gradient']@v)
        residual=max(err,residual)
    need(residual<5.e-6,'share derivative')
    return dict(rate_gap=abs(val-y['rate']),derivative=residual)


def plan():
    scenes=[]
    for d in (0,10,20):
        for u in range(1,7):
            v=scene(d,u)
            v['checks']=[verify(d,u,g)for g in v['parts']]
            scenes.append(v)
    return scenes


def load(path):
    return json.loads(path.read_bytes())


def tasks(root=HERE):
    return [(j,i,v,g)for j,v in enumerate(load(root/'frame-plan.json'))if not v['simultaneous']
            for i,g in enumerate(v['parts'])]


def experiment(t,starts=STARTS):
    j,i,v,g=t
    u=v['U'];db=v['db'];k=16-u
    cfg=config(db,u);ids=g['users']
    T=projector(law(cfg,g,True))
    draws=link(cfg,0,1000)
    designs={}
    for key in METHODS:
        surface=key!='NoRIS'
        z=law(cfg,g,surface)
        traces=[];best=-np.inf
        for r in range(starts):
            a,p,W,_=one(z,T,g['gate'],key,r)
            traces.append(a)
            if a['score']>best:
                best=a['score'];x=p;beam=full(W,k,g);winner=r
        yy,ss=physical(model(cfg,surface),x,beam)
        need(abs(yy-best)<1.e-8 and min(ss[ids])>=HIGH-1.e-8,'embedded beam')
        mc=score_sample(draws,key,x,beam,k,HIGH)
        # Inactive receivers have no SINR contract in this subframe.
        mc['outage']=[o if a in ids else None for a,o in enumerate(mc['outage'])]
        designs[key]=dict(index=winner,trials=traces,score=best,sinr=ss.tolist(),
              W=pack(beam),phase=pack(x),mc=mc)
    return dict(scene=j,slot=i,db=db,U=u,active=ids,target=HIGH,starts=starts,designs=designs)


def schedules(root=HERE):
    saved=load(root/'frame-plan.json')
    by_setting={}
    def put(k,i,q,ids):
        slots=by_setting.setdefault(k,{})
        need(i not in slots,'duplicate slot')
        slots[i]=q,ids
    for f in sorted((root/'common-fields').glob('field-*.json')):
        q=load(f)
        if q['profile']!='requested':continue
        j=q['db']//10*6+q['U']-1
        need(saved[j]['simultaneous'],'original full service')
        put(j,0,q,list(range(16-q['U'])))
    for f in sorted((root/'frames').glob('slot-*.json')):
        q=load(f);put(q['scene'],q['slot'],q,q['active'])
    output=[];individual=[];difference=[]
    for j,v in enumerate(saved):
        slots=by_setting[j];u=v['U'];k=16-u;d=v['db']
        n=len(v['parts'])
        need(len(slots)==n,'all slots')
        panel={}
        for key in METHODS:
            samples=[];outages=np.full(k,np.nan);means=np.zeros(16)
            good=choices=0;moment=[];least=1.e9
            for i,g in enumerate(v['parts']):
                q,ids=slots[i]
                need(ids==g['users'] and q['U']==u and q['db']==d and q['starts']==STARTS,'slot lookup')
                a=q['designs'][key]
                mc=a['mc'];yy=np.array(mc['samples'])
                need(len(yy)==1000 and abs(np.mean(yy)-mc['mean'])<1.e-8,'channel bank')
                need(len(a['trials'])==STARTS and max(t['score']for t in a['trials'])==a['score'] and
                    a['trials'][a['index']]['score']==a['score'],'winner')
                least=min(least,min(a['sinr'][r]for r in ids))
                good+=sum(t['stopped']for t in a['trials'])
                choices+=int(a['trials'][a['index']]['stopped'])
                samples.append(yy);moment.append(a['score'])
                means+=np.asarray(mc['users'])/n
                for r in range(k):
                    if r in ids:
                        need(math.isnan(outages[r]),'user served only once')
                        outages[r]=mc['outage'][r]
                    else:
                        need(mc['outage'][r]is None and abs(mc['users'][r])<1.e-10,'zero power')
            # Use the same physical channel across the slots of one frame.
            net=np.mean(samples,axis=0)
            need(least>=HIGH-1.e-8 and np.isfinite(outages).all() and min(outages)>=0. and max(outages)<=1.,
                    'protected service')
            need(abs(sum(means[k:])-net.mean())<1.e-8,'sum across slots and users')
            panel[key]=net
            output.append(dict(U=u,db=d,method=key,slots=n,duty=1./n,score=np.mean(moment),
                   mean=net.mean(),se=net.std(ddof=1)/np.sqrt(1000),minimum_sinr=least,
                   worst_outage=max(outages),worst_average_rate=min(means[:k]),starts=STARTS*n,
                   stopped=good,selected_stops=choices))
            for r in range(16):
                individual.append(dict(U=u,db=d,method=key,user=r+1,protected=r<k,
                    duty=1./n if r<k else 1.,average_rate=means[r],
                    outage_active=outages[r]if r<k else None))
        for a,b in [('TwoStage','NoRIS'),('AO','NoRIS'),('AO','TwoStage')]:
            z=panel[a]-panel[b]
            difference.append(dict(U=u,db=d,method=a,control=b,mean=z.mean(),paired_se=z.std(ddof=1)/np.sqrt(1000)))
    need(len(output)==54 and len(individual)==864,'service coverage')
    return output,individual,difference


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--slot',type=int)
    p.add_argument('--starts',type=int,default=50,choices=range(1,51))
    a=p.parse_args()
    if a.slot is not None:
        q=experiment(tasks()[a.slot],a.starts)
        for k,t in q['designs'].items():print(k,t['score'],t['mc']['mean'])
    else:
        for row in schedules()[0]:print(row)

