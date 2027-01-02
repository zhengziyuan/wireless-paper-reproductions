"""Reproduce the winning fixed-budget paths, including their actual sweep endpoints."""
from pathlib import Path
import argparse
import json
import numpy as np
from ensemble import LAWS,STEPS,DB,Echo,seed_batch,optimize
from ensemble_report import group_summary,VARIABLES
from aperture import HERE,SENSE,need,read


def stage(pool=HERE):
    groups=[r for f in sorted((pool/'ensemble').glob('batch-*.json'))for r in read(f)]
    need(len(groups)==376,'complete paired run')
    return {tag:[q for q in groups if q['law']==tag]for tag in LAWS}


def replay(root=SENSE,pool=HERE):
    scene=read(root/'settings.json')['points'][0]
    out=[]
    for tag,groups in stage(pool).items():
        g=max(groups,key=lambda v:v['peak'])
        m=Echo(scene,LAWS[tag])
        i=g['winner']-g['first']
        q=optimize(m,g['first'],g['stop'],inner=g['inner'],outer=g['outer'])
        # Redo the exact vectorization group. Check every stored endpoint
        # and all eight mean traces before using the winning trajectory.
        vals=np.array(g['raw'])
        y=q['history']
        err=max(float(np.max(abs(y.mean(axis=0)-g['average']))),
                float(np.max(abs(q['phases'][i]-g['phases']))),
                float(np.max(abs(q['final'][i]-g['last']))),
                float(np.max(abs(np.c_[q['seed'],q['last'],q['score']]-vals[:,1:4]))))
        need(err<1.e-8 and q['score'].argmax()==i and
             np.array_equal(q['stamps'],vals[:,4]),'replay using the original numerical backend')
        out.append(dict(law=tag,trial=g['winner'],block=g['first'],steps=int(q['stamps'][i]),
              seed=float(q['seed'][i]),history=y[i].tolist(),max_error=err))
    verify(out,root,pool)
    return out


def verify(results,root=SENSE,pool=HERE):
    scene=read(root/'settings.json')['points'][0]
    need([q['law']for q in results]==list(LAWS),'pair order')
    series={}
    for hand,(tag,groups)in zip(results,stage(pool).items(),strict=True):
        model=Echo(scene,LAWS[tag])
        info,means,raw,error=group_summary(scene,tag,groups)
        r=max(groups,key=lambda v:v['peak'])
        h=np.array(hand['history'])
        k=info['winner'];i=k-r['first']
        a=raw[k]
        need((k,r['first'],a[4])==(hand['trial'],hand['block'],hand['steps'])and
             0.<=hand['max_error']<1.e-8 and abs(hand['seed']-a[1])<1.e-8,'winning start')
        first=seed_batch(model,k,k+1)[0]
        need(abs(model.metrics(first)['worst']-DB*a[1])<1.e-7,'seed score')
        for field,idx in [('phases',3),('last',2)]:
            need(abs(model.metrics(np.asarray(r[field]))['worst']-DB*a[idx])<1.e-7,'same phases')
        need(h.shape==(STEPS,len(VARIABLES)) and np.isfinite(h).all(),'history')
        need(max(abs(h[-1,[0,2,3,4,5,6,7]]-a[[2,13,3,9,10,11,12]]))<1.e-8,'history endpoint')
        need(min(np.diff(h[:,3]))>=-1.e-10 and min(h[:,3]-h[:,0])>=-1.e-9 and
             max(abs(np.maximum(0.,h[:,1]-h[:,0])-h[:,2]))<1.e-9,'current and best')
        first_outer=max(1,(hand['steps']+7)//8)
        need(max(abs(h[first_outer-1:,3]-r['peak']))<1.e-8,'best sweep')
        series[tag]=dict(trial=k,step=hand['steps'],outer=first_outer,score=info['peak'],
                         summary=info,record=r,mean=means,history=h)
    return series


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--replay',type=Path,help='recompute with the original one-thread numerical backend')
    a=p.parse_args()
    if a.replay:
        result=replay()
        with a.replay.open('x',encoding='utf8') as fp:json.dump(result,fp,allow_nan=False)
    else:
        for t,g in verify(read(HERE/'paired-paths.json')).items():
            print(t,'zero-based trial',g['trial'],'peak step',g['step'],'dB',g['score'])
