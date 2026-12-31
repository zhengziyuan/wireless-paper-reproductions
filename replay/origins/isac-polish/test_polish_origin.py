"""Physical examples, native evidence, state selection, gains and plots."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from improve import (BASE,HERE,need,layout,read_grid,parse,render,MEASURES,JOINT,ORDER,
                     apply_pass,core_metrics)
from run_refinement import state,decode
from transfer_audit import (same,phase,read_trials,source_sample,verify_tables,
                            verify_native,assemble,check_one)
from audit import fixed
from channels import inputs
import numpy as np
import json
import argparse
from dataclasses import asdict


def samples(trials):
    from rescan import load_signals
    powers=load_signals()
    cases=source_sample()
    need(sorted(cases)==sorted(trials),'example coverage')
    points=layout()[0]
    raw,pool=read_grid(BASE)
    banks={}
    tested=0
    previous_error=0.
    safeguard_count=0
    for i in sorted(cases):
        sample=cases[i]
        row=trials[i]
        j=int(row['seed'][0])-1
        k=int(row['source'][0])
        need(sample['seed']==j+1 and sample['source']==k,'first selected channel')
        a,b=points[i],points[k]
        need(a.contains(b) and a!=b,'source bounds and channel identity')
        beam=decode(sample['original_beam']).reshape(1,a.m,a.m+a.k)
        start=state(a,sample,'before')
        same(beam*np.sqrt(a.power/b.power),start[0])
        key=a.m,a.k
        if key not in banks:
            banks[key]=inputs(a.m,a.k,np.arange(1,101))
        for tag in ('source','before','after'):
            if tag=='source':
                z=b
                w,t,r=(beam,*start[1:])
            else:
                z=a
                w,t,r=state(z,sample,tag)
            same(np.linalg.norm(w)**2,z.power)
            same(abs(t),np.ones_like(t.real))
            bound=np.radians(np.repeat([z.bs,z.ris or 0.],3))
            need(np.all(abs(r)<=bound+1.e-11),'sample orientation')
            value=fixed(banks[key],j,z.shape,z.b,w[0],t[0],r[0],z.rho,z.ris is not None,z.rear)
            if tag=='source':
                for name in ('rate','nmse'):
                    same(value[name],raw[k][name][j])
                same(value['utility'],raw[k]['rate'][j]-z.rho*raw[k]['nmse'][j])
            else:
                q=phase(row,tag)
                for name in ('rate','nmse','utility','inv'):
                    same(value[name],q[name][0])
                    previous_error=max(previous_error,abs(value[name]-q[name][0])/max(1.,abs(q[name][0])))
                expected=[q[name][0]for name in MEASURES]
                same(sample[tag]['scores'],expected)
                x=z.active([j+1])
                physical=core_metrics([j+1],x.diagnostics(w,t,r))
                same([physical[name][0]for name in MEASURES],expected,1.e-6)
                if tag=='after' and i in powers:
                    all_streams=abs(value['field'][:,:z.k].conj().T@w[0])**2
                    signal=all_streams.diagonal().copy()
                    np.fill_diagonal(all_streams,0.)
                    same(np.r_[signal,all_streams.sum(1)],powers[i][0,1:],1.e-10)
                tested+=1
        for y in sample.get('safeguards',[]):
            loc,=np.flatnonzero(row['seed']==y['seed'])
            need(y['accepted']==0 and row['misses'][loc]>=3 and row['stop'][loc]==0 and
                 row['after_overlap'][loc]>1.e-14,'retained overlap')
            safeguard_count+=1
    return dict(example_states=tested,maximum_error=previous_error,guards=safeguard_count)


def negative_tests(trials):
    raw,pool=read_grid(BASE)
    i=42
    original=trials[i]
    old=dict(rate=raw[i]['rate'],nmse=raw[i]['nmse'])
    old['utility']=old['rate']-layout()[0][i].rho*old['nmse']
    for field,value in [('source',i),('seed',101),('after_power_error',.1),
                        ('after_utility',-500.),('before_rate',1.e4),('steps',10000),
                        ('small',10001),('after_w_residual',-2.),('restricted',-1)]:
        x={k:a.copy()for k,a in original.items()}
        x[field][0]=value
        try:
            check_one(i,x,old,pool,raw)
        except (ValueError,ArithmeticError):
            continue
        raise ValueError('invalid transfer accepted at '+field)
    text=render([original])
    restored=parse(text)[i]
    for k,v in original.items():
        same(v,restored[k],0.)


def main(deep):
    policy=json.loads((HERE/'policy.json').read_bytes())
    need(policy['joint']==asdict(JOINT) and policy['settings']==list(ORDER),
         'same destination policy and ordered coverage')
    results=verify_tables()
    trials=read_trials()
    total=verify_native(trials)
    tests=samples(trials)
    need(results['population']==39000 and results['changed_settings']==366 and
         total==32420 and results['all']['n']==16210,'archived transfer population')
    if deep:
        negative_tests(trials)
        sample=source_sample()
        for i in (12,42,60,114,150,384):
            z=layout()[0][i]
            x=sample[i]
            state0=state(z,x,'before')
            _,first,final,h,_,_=apply_pass(z,np.array([x['seed']]),state0)
            need((final['utility']>=first['utility']).all(),'live monotone refinement')
    from rescan import verify as check_pool
    sensitivity=check_pool()
    need(sensitivity['all']['count']==39000,'extra comparisons')
    from rescan_fields import verify as check_rescan
    additional=check_rescan()
    from transfer_charts import verify
    count=verify()
    print(total,'native state checks and',count,'supplementary figures.',tests)
    return dict(native=total,figures=count,comparisons=sensitivity['comparisons'],extra_states=additional,**tests)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--deep',action='store_true')
    main(parser.parse_args().deep)
