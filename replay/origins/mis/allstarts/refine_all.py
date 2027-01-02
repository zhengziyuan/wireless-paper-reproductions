"""Continue every physical design in the nine-target echo experiment.

The original 30 × 8 history is a finite-budget control. Its table retains
all the scores but only block winners have full phase states. Re-create
the other inputs from the same paired streams and verify their scores
before continuing. The initial order and ranking have no effect on the
new work budget. The 376 already solved block winners are reused.
"""
from pathlib import Path
import json
import sys
import time
import argparse
import numpy as np
from scipy.io import savemat

FOLDER=Path(__file__).resolve().parent
sys.path.insert(0,str(FOLDER.parent))
from aperture import HERE,SENSE,read,need
from ensemble import optimize,LAWS,Echo,DB,BATCH,STEPS
from second_pass import accelerate
from maximin import stationarity
from curved import solve as curved

KEYS=['trial','before','after','early_winner','bfgs_steps','bfgs_calls','changes',
      'bfgs_pass','second_steps','second_calls','gradient','slack','passed']
PROTOCOL=dict(inner=8,outer=30,extension=900,second=80)


def packets(root=HERE):
    raw={}
    for fp in sorted((root/'ensemble').glob('batch-*.json')):
        for z in read(fp):
            key=(z['first']//BATCH,z['law'])
            need(key not in raw and z['first']%BATCH==0,'paired groups')
            need(z['outer']==STEPS==30 and z['inner']==8,'original work')
            need(z['stop']==min(6000,z['first']+BATCH),'group length')
            raw[key]=z
    saved={}
    for fp in sorted((root/'continued').glob('ensemble-*.json')):
        for z in read(fp):
            key=z['index'],z['law']
            need(key not in saved and raw[key]['winner']==z['seed'],'winner identity')
            saved[key]=z
    for fp in sorted((root/'curvature').glob('ensemble-*.json')):
        for z in read(fp):
            key=z['index'],z['law']
            need(not saved[key]['certificate']['passed'],'second pass')
            saved[key]['refined']=z
    need(len(raw)==376,'complete fixed budget')
    return raw,saved


def repeat(model,record):
    a,b=record['first'],record['stop']
    res=optimize(model,a,b)
    old=np.asarray(record['raw'])
    need(np.array_equal(np.arange(a,b),old[:,0]),'draws')
    err=max(np.max(abs(old[:,j]-res[k]))for j,k in [(1,'seed'),(2,'last'),(3,'score')])
    need(err<1.e-8 and np.array_equal(old[:,4],res['stamps']),'identical return')
    win=record['winner']-a
    need(max(abs(res['phases'][win]-record['phases']))<1.e-8,'winner phases')
    return res,float(err)


def run_part(scene,record,cache,*,histories=None):
    model=Echo(scene,LAWS[record['law']])
    a,b=record['first'],record['stop']
    res,err=repeat(model,record)
    if histories is not None:histories.append(res["history"])
    phases=[];weights=[];slots=[];rows=[]
    for j in range(a,b):
        idx=j-a
        initial=float(res['score'][idx])
        if j==record['winner']:
            v=cache
        else:
            v=accelerate(model,res['phases'][idx],cap=PROTOCOL['extension'])
        need(abs(initial-v['first'])<1.e-8,'paired start')
        x=np.asarray(v['x'])
        early=v['certificate']['passed']
        steps=calls=0
        if not early:
            z=v.get('refined')
            if z is None:z=curved(model,x,cap=PROTOCOL['second'])
            x=np.asarray(z['x'])
            steps=z['steps']
            calls=z['calls']
        cert=stationarity(model,x)
        f,tags=model.choose(x)
        score=float(min(f))
        need(score>=initial-1.e-9 and np.isfinite(score),'monotone objective')
        need(np.array_equal(cert['schedule'],tags),'optimal slots')
        phases.append(x)
        weights.append(cert['multipliers'])
        slots.append(cert['schedule'])
        rows.append([j,initial,score,int(j==record['winner']),v['steps'],v['calls'],v['changes'],
             int(early),steps,calls,cert['gradient'],cert['slack'],int(cert['passed'])])
    peak=int(np.argmax([r[2]for r in rows]))
    keep={peak,*[j for j,t in enumerate(rows)if not t[-1]]}
    winners=[dict(trial=j+a,x=phases[j].tolist())for j in sorted(keep)]
    public=dict(law=record['law'],first=a,stop=b,rows=rows,weights=weights,slots=slots,
                winner=a+peak,example=winners,replay_error=err)
    return public,np.column_stack((rows,slots,weights,phases))


def run(first,last,root=HERE,inputs=SENSE,limit=np.inf):
    tic=time.monotonic()
    scene=read(inputs/'settings.json')['points'][0]
    raw,saved=packets(root)
    need(0<=first<last<=188,'block range')
    results=[];arrays=[]
    for j in range(first,last):
        for k,law in enumerate(LAWS):
            state,data=run_part(scene,raw[j,law],saved[j,law])
            results.append(state)
            arrays.append(np.column_stack((np.full(len(data),k),data)))
        if time.monotonic()-tic>=limit:break
    return dict(first=first,stop=j+1,labels=list(LAWS),protocol=PROTOCOL,keys=KEYS,
             groups=results,seconds=time.monotonic()-tic),np.vstack(arrays)


def export(path,arrays):
    with Path(path).open('xb')as f:
        savemat(f,dict(steps=arrays,keys=np.array(['law',*KEYS],dtype=object)))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('destination',type=Path)
    cli.add_argument('--first',type=int,default=0)
    cli.add_argument('--last',type=int,default=1)
    cli.add_argument('--mat',action='store_true')
    opt=cli.parse_args()
    opt.destination.mkdir(exist_ok=True,parents=True)
    for j in range(opt.first,opt.last):
        meta,arrays=run(j,j+1)
        with (opt.destination/f'block-{j:03d}.json').open('x',encoding='utf8')as f:
            json.dump(meta['groups'],f,allow_nan=False,separators=(',',':'))
        if opt.mat:export(opt.destination/f'block-{j:03d}.mat',arrays)
        for g in meta['groups']:
            print(j,g['law'],g['winner'],DB*max(r[2]for r in g['rows']),flush=True)
