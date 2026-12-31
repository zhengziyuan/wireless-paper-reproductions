"""Design on the recovered statistical layouts. Run with --help for the controls."""
from pathlib import Path
import json
import argparse
import math
import numpy as np
from optimize import (NSTART,BUDGET,ACTIVE_STOP,PHASE_STOP,REL_STOP,Active,adj,model,optimize,
    need,squared,covariances,translate,active_step,objective,phase_step,expanded_moments,data)
from protection import schedule
from extend import candidates,service

HERE=Path(__file__).resolve().parent
METHODS=('NoRIS','TwoStage','AO')
NSTUDY=1000


def pack(t):
    return dict(real=t.real.tolist(),imag=t.imag.tolist())


def unpack(t):
    return np.asarray(t['real'])+1j*np.asarray(t['imag'])


def channel_inputs(scene,gate,method):
    return model(scene,gate['db'],ground=(1. if gate['profile']=='high'else 100.),
                 cascade=(0. if method=='NoRIS' else .04))


def solve(scene,gate,method,starts=NSTART):
    x=channel_inputs(scene,gate,method)
    rows=[];best=-math.inf;leader=None
    for i in range(starts):
        r,q=optimize(x,gate,method,i)
        rows.append(r)
        if r['stopped']and r['rate']>best:
            best=r['rate']
            leader=dict(index=i,phase=pack(q['phase']),W=pack(q['W']),ratios=q['ratios'].tolist(),
                        share=q['share'].tolist(),details=q['details'])
    return dict(rows=rows,winner=leader)


def scatter(u):
    # MATLAB rand with a positive twister seed, then polar conversion.
    # Keep direct and satellite random matrices fixed when the user count changes.
    rng=np.random.RandomState(3309957)
    def block(rows,cols):
        shape=(NSTUDY,cols,rows)
        r=np.sqrt(-np.log(rng.random_sample(shape)))
        z=r*np.exp(2j*np.pi*rng.random_sample(shape))
        return z.transpose(0,2,1)
    return block(16,16),block(25,16),block(u,25)


def sampled(x,draws):
    direct,G,R=draws
    d=adj(x['direct'])+direct*np.sqrt(x['m']/(1+x['sat']))[None,:,None]
    g=adj(x['A'])+G*math.sqrt(x['m0']/(1+x['sat']))
    r=adj(x['B'])+R*math.sqrt(x['mg']/(1+x['ground']))
    return d,g,r


def outcomes(x,draws,gate,p,W):
    k=x['k']
    d,g,r=sampled(x,draws)
    d[:,k:,:]+=(r*p)@g
    powers=squared(d@W)
    ss=powers.diagonal(axis1=1,axis2=2).copy()
    idx=np.arange(16)
    powers[:,idx,idx]=0.
    rx=ss/(1.+powers.sum(axis=2))
    rates=np.log1p(rx[:,k:])/math.log(2.)
    sums=rates.sum(axis=1)
    drops=rx[:,:k]<gate['target']
    return sums,dict(mean=float(sums.mean()),se=float(sums.std(ddof=1)/math.sqrt(len(sums))),
        per_user=rates.mean(axis=0).tolist(),individual_outage=drops.mean(axis=0).tolist(),
        any_outage=float(drops.any(axis=1).mean()),p10=float(np.quantile(sums,.1)),
        p90=float(np.quantile(sums,.9)),first=float(sums[0]),last=float(sums[-1]))


def physical(x,gate,p,W,value):
    # Independent conditional-variance expansion in hotspot-first convention.
    k=x['k'];u=x['users']
    C,_=expanded_moments(data(x),p)
    C=np.roll(C,k,axis=0)
    reference=covariances(x,p)[0]
    error=float(np.max(abs(C-reference)))
    need(error<1.e-8,'channel moment identity')
    powers=np.einsum('ij,aij->aj',W.conj(),C@W).real
    sig=np.diag(powers).copy()
    np.fill_diagonal(powers,0.)
    ratios=sig/(1.+powers.sum(axis=1))
    power=float(squared(W).sum())
    gap=float(np.min(ratios[:k])-gate['target'])
    modulus=float(np.max(np.abs(abs(p)-1)))
    served=np.log2(1.+ratios[k:])
    total=float(served.sum())
    need(abs(power-BUDGET)<=1.e-7 and gap>=-1.e-8 and modulus<1.e-10,'physical constraints')
    need(abs(total-value)<1.e-8,'returned moment score')
    return dict(moment=total,users=served.tolist(),protected=ratios[:k].tolist(),power=power,
                active=int(np.sum(ratios[k:]>1.e-8)),margin=gap,modulus=modulus,
                covariance_error=error)


def polish(x,gate,initial):
    # Test the active block again after every phase update. The usual relative
    # outer increment is not a certificate for both blocks at one state.
    p=initial[0].copy();W=initial[1].copy()
    trace=[]
    value=objective(x,W)(p)[0]
    for i in range(1,81):
        C,_=covariances(x,p)
        share=translate(C,W,x['k'])
        engine=Active(C,x['k'],gate['target'],BUDGET,gate)
        z=engine.solve(share)
        gain=z['rate']-value
        need(gain>=-1.e-8,'monotone remap')
        d=float(np.linalg.norm(objective(x,W)(p)[1]))
        last=dict(moment=value,direction_gain=gain,power_gap=z['stationarity'],phase_gap=d)
        trace.append(last)
        if gain<=1.e-9 and z['stationarity']<=ACTIVE_STOP and d<=PHASE_STOP:
            return p,W,value,trace,True
        if i==80:break
        z,active=active_step(engine,share)
        W=z['W']
        p,step=phase_step(objective(x,W),p)
        last.update(power_steps=active['steps'],gradient=step['residual'],phase_steps=step['steps'])
        need(step['after']>=value-1.e-8,'polish ascent')
        value=step['after']
        if active['residual']>ACTIVE_STOP or step['residual']>PHASE_STOP:
            trace.append(dict(moment=value,failed_substep=True))
            break
    return p,W,value,trace,False


def interval(a):
    return dict(mean=float(a.mean()),se=float(a.std(ddof=1)/math.sqrt(len(a))),
                positive=int(np.count_nonzero(a>1.e-9)),negative=int(np.count_nonzero(a<-1.e-9)))


def score(scene,gate,experiments):
    x=channel_inputs(scene,gate,'AO')
    draws=scatter(x['users'])
    beams={};summaries={};samples={}
    for m in METHODS:
        trial=experiments[m];rows=trial['rows']
        winner=trial['winner']
        options=[r for r in rows if r['stopped']]
        best=max(options,key=lambda r:r['rate'])
        need([r['index']for r in rows]==list(range(len(rows)))and best['index']==winner['index'],'winner')
        a=np.array([r['rate']for r in options])
        summaries[m]=dict(used=len(a),attempts=len(rows),min=float(a.min()),median=float(np.median(a)),
            selected=best['index'],within_one_percent=int(np.sum(a>=best['rate']*.99)),
            max_outer=max(r['outer']for r in rows),max_gradient=max(r['gradient']for r in rows),
            max_power_gap=max(r['power_gap']for r in rows))
        beams[m]=(unpack(winner['phase']),unpack(winner['W']),best['rate'])
    trials=candidates(x,gate)
    top=beams['TwoStage'];tag='TwoStage'
    for r,p,y in trials:
        if r['passed']and r['rate']>top[2]:
            top=p,y['W'],r['rate']
            tag='%s-%d'%(r['start'],r['user'])
    beams['Aligned']=top
    warm=max(['AO','Aligned'],key=lambda m:beams[m][2])
    pn,wn,vn,log,ok=polish(x,gate,beams[warm])
    beams['Refined']=pn,wn,vn
    points={}
    for m,(p,W,value) in beams.items():
        law=channel_inputs(scene,gate,m)
        stats=physical(law,gate,p,W,value)
        samples[m],mc=outcomes(law,draws,gate,p,W)
        points[m]=dict(**stats,mc=mc)
    differences={a+'-'+b:interval(samples[a]-samples[b])for a,b in
          [('AO','NoRIS'),('TwoStage','NoRIS'),('Aligned','TwoStage'),('Refined','AO'),('Refined','NoRIS')]}
    fair=service(x,gate,pn)
    direct=service(channel_inputs(scene,gate,'NoRIS'),gate,beams['NoRIS'][0])
    result=dict(profile=gate['profile'],U=gate['U'],db=gate['db'],target=gate['target'],
        starts=summaries,points=points,paired=differences,alignment=[r[0]for r in trials],selected=tag,
        warm=warm,polish=log,polish_pass=ok,scheduled=dict(Refined=fair,NoRIS=direct),draws=NSTUDY)
    state={m:dict(p=pack(p),W=pack(W))for m,(p,W,_)in beams.items()}
    return result,state


def main(argv=None):
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--profile',choices=['historical','common','high'],default='historical')
    arg.add_argument('--users',type=int,default=1,choices=range(1,7))
    arg.add_argument('--db',type=int,default=20,choices=[0,10,20])
    arg.add_argument('--starts',type=int,default=NSTART)
    arg.add_argument('--method',choices=METHODS+('all',),default='all')
    arg.add_argument('--output',type=Path,help='New file containing full designs and stopping evidence')
    opts=arg.parse_args(argv)
    need(0<opts.starts<=NSTART,'start count')
    scenes=json.loads((HERE/'scenes.json').read_bytes())
    [gate]=[z for z in schedule(scenes)['admission']if
        (z['profile'],z['U'],z['db'])==(opts.profile,opts.users,opts.db)]
    dataset=dict(admission=gate)
    if gate['feasible']:
        s=scenes[gate['U']-1]
        methods=METHODS if opts.method=='all' else (opts.method,)
        jobs={m:solve(s,gate,m,opts.starts)for m in methods}
        dataset.update(experiments=jobs)
        for m,z in jobs.items():
            passed=[t['rate']for t in z['rows']if t['stopped']]
            print(m,'stopped',len(passed),'of',len(z['rows']),'peak',max(passed,default=None))
        if opts.method=='all'and all(z['winner'] is not None for z in jobs.values()):
            result,states=score(s,gate,jobs)
            dataset.update(result=result,states=states)
            print('Refinement stop',result['polish_pass'])
            for m,t in result['points'].items():
                print(m,'moment',t['moment'],'paired MC mean',t['mc']['mean'],'SE',t['mc']['se'])
    else:
        print('Protected users alone require at least',gate['lower'],'W. Available',BUDGET)
    if opts.output:
        with opts.output.open('x',encoding='utf8')as f:json.dump(dataset,f,allow_nan=False)
    return dataset


if __name__=='__main__':main()
