"""Fixed-scale and tighter-tolerance controls on predeclared settings."""
from dataclasses import asdict
from pathlib import Path
import argparse
import csv
import io
import json
import numpy as np

from channels import need
from plan import layout
import frozen
from experiments import ALL_SEEDS,solve,fields
from polish import refine,Refinement

# Each list contains configuration IDs from plan.py. The release retains
# the original scores even when a continuation obtains a better design.
CASES = {'frozen':frozen.PANEL,
         'longer':(12,16,17,42,43,44,45,46,47,60,84,90,114,137,174,228,330,384)}
START = dict(frozen=700,longer=750)
MORE = Refinement(steps=720,min_steps=12,window=6,relative=1.e-8,line=28)
MEASURES = ('seed','rate','nmse','utility','inv','overlap','power_error','modulus',
            'box','w_residual','phase_residual','rotation_residual')


def core_metrics(ids,diag):
    out = dict(seed=np.asarray(ids))
    for key in MEASURES[1:]:
        other = {'w_residual':'precoder','phase_residual':'phases','rotation_residual':'rotation'}
        out[key]=diag[other.get(key,key)]
    return out


def table(values):
    f=io.StringIO()
    w=csv.writer(f,lineterminator='\n')
    w.writerow(list(values))
    for row in zip(*values.values(),strict=True):
        w.writerow([format(float(x),'.17g')for x in row])
    return f.getvalue()


def load_table(text):
    f=csv.reader(text.splitlines())
    names=next(f)
    data=np.array(list(f),float)
    need(data.ndim==2 and data.shape[1]==len(names)==len(set(names)),'header')
    need(np.isfinite(data).all(),'finite controls')
    return dict(zip(names,data.T,strict=True))


def assess(tag,index,ids=ALL_SEEDS,start=None):
    """Calculate one budget control and retain fields for independent replay."""
    number=CASES[tag][index]
    point=layout()[0][number]
    n=len(ids)
    setting=point.vector()
    if tag=='frozen':
        q=frozen.solve(number,ids)
        state=q['state']
        a,b=q['before'],q['after']
        v=core_metrics(ids,b)
        h=q['history']
        v.update(initial=h[0,0],before_rescaling=a['utility'],raw_power=a['power'],
                 raw_rate=a['rate'],raw_nmse=a['nmse'],phase_calls=q['tests'][:,0],
                 step_calls=q['tests'][:,1],phase_misses=q['failure'][:,0],
                 angle_misses=q['failure'][:,1])
        history=dict(policy=asdict(frozen.Budget()),mean=h.mean(2).tolist(),
                     largest_loss=float(np.maximum(0.,-np.diff(h,axis=1)).max()))
    else:
        need(tag=='longer','budget family')
        if start is None:
            _,start=solve(number,ids)
        old=fields(start['records'])
        need(np.array_equal(ids,old['seed'])and np.array_equal(setting,np.ravel(start['config'])),
             'same continuation inputs')
        q=point.active(ids)
        source=tuple(start[k]for k in ('w','phase','angle'))
        state,b,h=refine(q,source,MORE)
        need(np.max(abs(old['utility']-h[0]))<1.e-8 and np.min(np.diff(h,axis=0))>=-1.e-8,
             'same-state monotone continuation')
        v=core_metrics(ids,b)
        v.update(previous=old['utility'],first_stop=old['joint_stop'],steps=b['steps'],
                 stop=b['small_stop'].astype(int),last=b['last'],misses=b['misses'],
                 restricted=b['restricted'],calls=b['calls'])
        history=dict(policy=asdict(MORE),scale_checks=b['scale_checks'],mean=h[::20].mean(1).tolist(),end=float(h[-1].mean()),
                     largest_loss=float(np.maximum(0.,-np.diff(h,axis=0)).max()))
    need(np.max(np.abs(v['utility']-(v['rate']-point.rho*v['nmse'])))<1.e-8,'utility identity')
    data=table(v)
    saved=load_table(data)
    for key,val in v.items():
        need(np.array_equal(saved[key],val),'control round trip')
    history.update(number=number,id=START[tag]+index,n=n)
    exchange=dict(id=START[tag]+index,config=np.asarray(setting,float),
        w=state[0],phase=state[1],angle=state[2],records=np.column_stack([v[k]for k in MEASURES]))
    return data,history,exchange


def export(path,packets):
    from scipy.io import savemat
    with path.open('xb')as f:
        savemat(f,dict(jobs=np.array(packets,dtype=object),keys=np.array(MEASURES,dtype=object)),
                do_compression=True,oned_as='row')


def summarize(tag,number,source,v):
    point=layout()[0][number]
    need(np.array_equal(v['seed'],ALL_SEEDS),'ordered budget seeds')
    need(np.min(v['overlap'])>0. and np.max(v['nmse'])<1.+1.e-10 and np.min(v['inv'])>0.
         and all(v[k].min()>=0. and v[k].max()<1.e-9 for k in ('power_error','modulus','box')),
         'control feasibility')
    early=source['block_rate']-point.rho*source['block_nmse']
    raw=source['rate']-point.rho*source['nmse']
    u=v['rate']-point.rho*v['nmse']
    need(np.max(abs(u-v['utility']))<1.e-8,'control utility')
    def average(x): return float(np.mean(x))
    def paired(a):
        return [average(a),float(np.std(a,ddof=1)/10),int((a>1.e-8).sum()),int((a< -1.e-8).sum())]
    result=dict(id=number,block=average(early),joint=average(raw),probe=average(u))
    if tag=='frozen':
        need(np.max(abs(source['initial']-v['initial']))<1.e-5,'common ordinary initial')
        before=v['raw_rate']-point.rho*v['raw_nmse']
        need(np.max(abs(before-v['before_rescaling']))<1.e-8 and
             np.all(v['initial']<=before+1.e-8)and np.all(before<=u+1.e-8)and
             v['raw_power'].max()<=point.power+1.e-9,'fixed-pass metrics')
        result.update(ordinary=average(v['initial']),power=average(v['raw_power']),
            raw=average(before),block_minus_probe=paired(early-u),joint_minus_probe=paired(raw-u))
    else:
        need(np.max(abs(v['previous']-raw))<1.e-8 and
             np.array_equal(v['first_stop'],source['joint_stop']) and np.all(u>=raw-1.e-8),
             'continuation association')
        delta=u-raw
        gains={}
        for key in (0,1):
            test=delta[v['first_stop']==key]
            gains['previous_stop' if key else 'previous_miss']=dict(n=len(test),
                gain=average(test) if len(test)else None)
        result.update(gain=paired(delta),first=int(v['first_stop'].sum()),next=int(v['stop'].sum()),
                      high=float(delta.max()),above_001=int((delta>.01).sum()),**gains)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('kind',choices=(*CASES,'all'))
    parser.add_argument('--id',type=int,help='main setting number within the selected family')
    parser.add_argument('--seeds',type=int,nargs='+')
    parser.add_argument('--output',type=Path,help='fresh directory for CSV scores, histories and MAT states')
    args=parser.parse_args()
    ids=args.seeds or ALL_SEEDS
    need(len(ids)==len(set(ids)) and 1<=min(ids)<=max(ids)<=100,'unique channel IDs')
    tags=CASES if args.kind=='all' else [args.kind]
    entries=[(tag,i,k) for tag in tags for i,k in enumerate(CASES[tag])
             if args.id is None or k==args.id]
    need(entries,'choose one of '+str(CASES))
    if args.output:
        args.output.mkdir(parents=True,exist_ok=False)
    for tag,index,number in entries:
        data,h,q=assess(tag,index,ids)
        if args.output:
            stem=f'{tag}-{number:03d}'
            for ext,value in [('csv',data),('json',json.dumps(h,allow_nan=False)+'\n')]:
                with (args.output/(stem+'.'+ext)).open('x',encoding='utf8',newline='\n')as f:
                    f.write(value)
            export(args.output/(stem+'.mat'),[q])
        print(tag,number,h['n'],float(np.mean(load_table(data)['utility'])),flush=True)


if __name__=='__main__':
    main()
