"""An extra solve for every miss of the uniform 900 + 80 continuation.

Always retain the first finite-budget scores. This second experiment
supplies the sensing designs for the nine-target comparison and records
how much a uniform stopping target changes the screening conclusions.
"""
import argparse
import json
import numpy as np
from selection import (FOLDER,HERE,SENSE,LAWS,DB,Echo,read,need,combine)
from refine_all import curved,stationarity,accelerate

def failed(first=0,stop=188,folder=FOLDER):
    for i in range(first,stop):
        for group in read(folder/'results'/f'block-{i:03d}.json'):
            for row in group['rows']:
                if row[-1]:continue
                t=row[0]
                [item]=[z for z in group['example']if z['trial']==t]
                need(row[10]>1.e-5 or row[11]>1.e-6,'only incomplete cases')
                yield group['law'],row,np.asarray(item['x'])


def extra(model,tag,row,x):
    old=row[2]
    record=[]
    z=stationarity(model,x)
    need(not z['passed']and abs(float(min(model.choose(x)[0]))-old)<1.e-7,'initial candidate')
    for method,cap in ((curved,400),(accelerate,900),(curved,400)):
        v=method(model,x,cap=cap)
        u=v['certificate']
        y=np.asarray(v['x'])
        f=float(model.choose(y)[0].min())
        need(f>=old-1.e-9,'feasible return')
        record.append(dict(method=method.__name__,cap=cap,steps=v['steps'],calls=v['calls'],
                   value=f,gradient=u['gradient'],slack=u['slack']))
        x,z=y,u
        if u['passed']:break
    return dict(law=tag,trial=row[0],initial=old,steps=record,score=f,
         gradient=z['gradient'],slack=z['slack'],passed=bool(z['passed']),
         x=x.tolist(),slots=z['schedule'],weights=z['multipliers'])


def run(first,stop,inputs=SENSE,folder=FOLDER):
    sample=read(inputs/'settings.json')['points'][0]
    models={k:Echo(sample,c)for k,c in LAWS.items()}
    return [extra(models[k],k,r,x)for k,r,x in failed(first,stop,folder)]


def check(model,row,z):
    need(z['trial']==row[0] and abs(z['initial']-row[2])<1.e-10,'start id')
    x=np.asarray(z['x'])
    slots=np.asarray(z['slots']);w=np.asarray(z['weights'])
    need(x.shape==(656,)and w.shape==slots.shape==(9,),'shape')
    f,J=model.gradient(x,slots)
    raw=model.payout(model.response(*model.angles(x)))
    need(min(w)>=-1.e-11 and abs(w.sum()-1.)<1.e-9,'dual weights')
    diff=max(abs(f-raw.max(1)))
    g=float(np.linalg.norm(w@J));slack=float(w@(f-f.min()))
    need(max(diff,abs(min(f)-z['score']),abs(g-z['gradient']),
             abs(slack-z['slack']))<1.e-7,'physical continuation')
    need(z['passed']==(z['gradient']<=1.e-5 and z['slack']<=1.e-6),'stop')
    val=z['initial']
    for r in z['steps']:
        need(r['value']>=val-1.e-9 and 0<=r['steps']<=r['cap'],'accepted steps')
        val=r['value']
    need(abs(val-z['score'])<1.e-8,'selected continuation')


def finish(root=HERE,inputs=SENSE,folder=FOLDER):
    base,winners,_,_=combine(root,inputs,folder)
    sample=read(inputs/'settings.json')['points'][0]
    expected={(k,z[0]):z for k,z,_ in failed(0,188,folder)}
    current={k:r[:,2].copy() for k,r in base.items()}
    entries=read(folder/'extra.json')
    for r in entries:
        tag=r['law'];trial=r['trial']
        row=expected.pop((tag,trial))
        check(Echo(sample,LAWS[tag]),row,r)
        current[tag][trial]=r['score']
        if r['score']>winners[tag]['score']:
            winners[tag]={h:r[h]for h in ('trial','score','x','slots','weights')}
    need(not expected,'all misses')
    out={}
    for tag,allvals in current.items():
        win=winners[tag]
        need(abs(max(allvals)-win['score'])<1.e-10,'global batch selection')
        ix=win['trial']
        updated=[r for r in entries if r['law']==tag]
        delta=DB*(allvals-base[tag][:,2])
        out[tag]=dict(tested=len(allvals),trial=ix,best_db=float(DB*max(allvals)),
           previously=float(DB*base[tag][ix,1]),extension=float(DB*base[tag][ix,2]),
           extra=len(updated),unresolved=sum(not r['passed']for r in updated),
           mean_gain=float(np.mean(delta)),max_gain=float(max(delta)),
           steps=sum(s['steps']for r in updated for s in r['steps']))
    return dict(champions=winners,outcome=out)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--block',nargs=2,type=int,metavar=('FIRST','STOP'))
    opt=cli.parse_args()
    if opt.block:
        need(0<=opt.block[0]<opt.block[1]<=188,'part')
        for v in run(*opt.block):print(v['law'],v['trial'],v['passed'],v['score']*DB)
    else:
        from compare import same
        for k,r in finish().items():same(r,read(FOLDER/(k+'.json')),k)
        print('Checked all continuations and both final winners.')
