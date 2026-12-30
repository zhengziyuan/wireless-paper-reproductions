"""Figure 4 input and placement diagnostics, with full angular guard masks."""
from pathlib import Path
import json
import numpy as np
from sidelobes import Lattice,cross_objective,MUS,MOD,SEED,STRIDE,need

HERE=Path(__file__).resolve().parent
LABELS=('simplex','row_argmax','optimal')


def collect(blocks,states,tests):
    A,B=[np.asarray(blocks[l],dtype=float)for l in ('py','mt')]
    need(A.shape==B.shape==(6000,47) and np.isfinite(A).all() and np.isfinite(B).all(),'two banks')
    need((A[:,:2]==B[:,:2]).all() and (A[:,0]==np.arange(6000)).all(),'position or seed')
    need(all(u==SEED*pow(16807,STRIDE*j,MOD)%MOD for j,u in enumerate(A[:,1],1)),'Park-Miller state')
    delta=abs(A[:,2:]-B[:,2:])
    need(delta.max()<1e-8,'independent implementations')
    L=Lattice()
    selected={k:cross_objective(L,q['state'])for k,q in states['states'].items()}
    metrics=[]
    for v in tests['rows']:
        i=v['index']
        need(v['key']==A[i,1] and np.max(abs(v['measures']-A[i,2:]))<1e-8,'gradient identity')
        need([x[0]for x in v['rows']]==list(MUS),'smoothing schedule')
        for _,err,a,b in v['rows']:
            need(err<1e-4 and max(a[3:]+b[3:])<1e-8,'gradient comparison')
            metrics.append([err,*np.maximum(a[3:],b[3:])])
    need(len(metrics)==70,'original derivative controls')
    result={}
    for key,v in [('py',A),('mt',B)]:
        parts=np.concatenate((v[:,2:44].reshape(6000,3,14),v[:,44:,None]),axis=2)
        need(np.min(np.diff(parts,axis=2))>=-1e-10 and parts[:,:,-1].min()>0,'soft-minimum order')
        need(np.min(parts[:,2:, :]-parts[:,:2,:])>=-1e-10,'placement bound')
        # The soft minimum at the final stage is not an extra 0.001 pass.
        for j,mu in enumerate(MUS):
            err=parts[:,:,-1]-parts[:,:,j]
            need(np.max(err)<=mu*np.log(max(map(len,L.masks)))+1e-9,'worst smoothing bias')
        result[key]={}
        for i,label in enumerate(LABELS):
            vals=parts[:,i,:]
            result[key][label]=dict(median=np.median(vals,axis=0).tolist(),best=vals.max(axis=0).tolist(),
                    index=vals.argmax(axis=0).tolist(),minimum=vals.min(axis=0).tolist(),
                    nonnegative=(vals>=0).sum(axis=0).tolist(),within_initial_slack=(vals>=-1.e-6).sum(axis=0).tolist())
    counts=list(map(len,L.masks))
    return dict(starts=6000,opponents=counts,mu=list(MUS),placement_scores_per_language=len(MUS)*6000*9*25,
                pair_terms_per_stage_per_language=6000*25*sum(counts),profiles=result,
                largest_difference=float(delta.max()),probes=len(metrics),maxima=np.max(metrics,axis=0).tolist(),
                fixed_sinr_phases=selected,optimized_starts_claimed=0,full_figure_pass=False)


def load(lang):
    return [u for j in range(0,6000,200) for u in read(HERE/f'{lang}-{j:04d}.json')]


def read(p):
    return json.loads(p.read_text(encoding='utf8'))


def match(a,b):
    if type(a) is dict:
        need(isinstance(b,dict) and a.keys()==b.keys(),'summary fields')
        for k in a:match(a[k],b[k])
    elif type(a) is list:
        need(isinstance(b,list) and len(a)==len(b),'summary length')
        for x,y in zip(a,b,strict=True):match(x,y)
    elif type(a) is float:
        need(np.isclose(a,b,rtol=1e-10,atol=1e-10),'numerical result')
    else:need(a==b and type(a)==type(b),'summary value')



def verify():
    inputs=read(HERE.parents[1]/'mis-sensing-fig3-20261229'/'selections.json')
    stats=collect({l:load(l) for l in ('py','mt')},inputs,read(HERE/'derivatives.json'))
    match(stats,read(HERE/'summary.json'))
    return stats


if __name__=='__main__':
    result=verify()
    print('Full grid, 6000 fixed phase pairs. Best worst-target score at the last scheduled smoothing')
    for key in LABELS:
        print(key,*[result['profiles'][l][key]['best'][-2]for l in ('py','mt')])

