"""Keep every protected user, including those that need shorter duty cycles."""
import argparse
import json
from itertools import combinations
from statistics import mean
import numpy as np
from tail_design import (HERE,P,HIGH,TARGET,TOL,Sharing,need,model,config,adj,squared,
                       unpack,validate_jacobian,link,combine,search)
from corrected_rows import STAT

FOLDER=HERE/'reliability'


def input_set(scene,folder=HERE):
    plan=json.loads((folder/'frame-plan.json').read_bytes())
    need(scene in range(18),'configuration')
    info=plan[scene]
    if info['simultaneous']:
        name='common-fields/field-18.json'
        q=json.loads((folder/name).read_bytes())
        need(q['profile']=='requested' and q['db']==info['db'] and q['U']==info['U'],'simultaneous')
        return [(name,q,list(range(16-q['U'])))]
    first=sum(len(x['parts'])for x in plan[:scene]if not x['simultaneous'])
    result=[]
    for i,g in enumerate(info['parts']):
        name=f'frames/slot-{first+i:02}.json'
        q=json.loads((folder/name).read_bytes())
        need(q['scene']==scene and q['slot']==i and q['active']==g['users'],'subframe')
        result.append((name,q,q['active']))
    return result


def divide(mean,ids):
    # Split as evenly as possible. Prefer a balanced cut with high
    # squared inner products across groups. Break ties by user indices.
    B=mean/np.linalg.norm(mean,axis=1,keepdims=True)
    w=squared(B@adj(B))
    best=None
    for trial in combinations(sorted(ids),len(ids)//2):
        a=list(trial);b=sorted(set(ids)-set(a))
        s=-w[np.ix_(a,b)].sum()
        v=(s,a,b)
        if best is None or v<best:best=v
    return best[1:]


def schedule(scene,examples,grad=False,joint=False):
    d=scene//6*10;u=scene%6+1;k=16-u
    z=model(config(d,u))
    limit=TARGET/k if joint else TARGET
    history=[];result=[];checks=[]
    def visit(i,active):
        _,q,_=examples[i]
        solutions={}
        for method in STAT:
            w=unpack(q['designs'][method]['W'])
            item=Sharing(z,active,k,w)
            if grad and len(history)==0:
                checks.append(validate_jacobian(item,[345,scene,i,len(checks)]))
            solutions[method]=search(item,limit)
        rec=dict(source=i,active=active,attempts=solutions)
        history.append(rec)
        if all(s['solved']for s in solutions.values()):
            result.append(len(history)-1)
        else:
            need(len(active)>1,'could not serve a singleton')
            for v in divide(z['nhu_mean'],active):visit(i,v)
    for i,(name,q,ids)in enumerate(examples):
        need(q['db']==d and q['U']==u and abs(q['target']-HIGH)<1.e-12,'service settings')
        visit(i,ids)
    need(sorted(j for a in result for j in history[a]['active'])==list(range(k)),'one slot per user')
    return dict(scene=scene,U=u,db=d,target=HIGH,chance=limit,source=[n for n,t,m in examples],
                slots=result,trials=history,derivatives=checks)


def rates(matrix,X):
    gain=squared(matrix@X)
    row=np.arange(16)
    s=gain[:,row,row].copy()
    gain[:,row,row]=0.
    return np.log2(1.+s/(1.+gain.sum(axis=2)))


def review(q,examples):
    """No draws are supplied to schedule or any of its search calls."""
    h=config(q['db'],q['U'])
    z=model(h);k=16-q['U']
    H,G,B,_=link(h,0,1000)
    n=len(q['slots'])
    need(q['source']==[v[0]for v in examples] and n>=len(examples),'stable reference')
    ids=[q['trials'][i]['active']for i in q['slots']]
    need(sorted(j for g in ids for j in g)==list(range(k)),'individual service')
    result={}
    for name in STAT:
        fixed=[];base=[]
        for f,c,full in examples:
            r=c['designs'][name]
            phase=np.angle(unpack(r['phase'])).reshape(-1)
            X=H if name=='NoRIS' else combine(H,G,B,np.broadcast_to(phase,(1000,25)))
            rates0=rates(X,unpack(r['W']))[:,k:].sum(axis=1)
            need(max(abs(rates0-r['mc']['samples']))<1.e-7,'original paired sample')
            fixed.append(X);base.append(rates0)
        first=np.mean(base,axis=0)
        samples=[];moments=[];miss=np.zeros(k);measured=np.zeros(k);received=np.zeros(k)
        for a in q['slots']:
            r=q['trials'][a]
            group=r['active'];i=r['source']
            s=r['attempts'][name]
            need(s['solved'] and set(group)<=set(examples[i][2]),'valid directions')
            t=Sharing(z,group,k,unpack(examples[i][1]['designs'][name]['W']))
            powers=np.asarray(s['p'])
            W=t.expand(powers)
            need(min(powers)>0 and abs(np.linalg.norm(W)**2-P)<1.e-7,'transmit')
            misses=t.cdf(powers)
            need(max(abs(misses-s['miss']))<2.e-8 and max(abs(misses-q['chance']))<2.e-8,'conditional outage')
            y=t.check(powers)
            need(max(abs(y-s['moments']))<1.e-7 and min(y)>HIGH,'moment protection')
            moments.extend(y.tolist())
            miss[group]=misses
            v=rates(fixed[i],W)
            samples.append(v[:,k:].sum(axis=1))
            measured[group]=(v[:,group]<np.log2(1.+HIGH)).mean(axis=0)
            received[group]=v[:,group].mean(axis=0)/n
        revised=np.mean(samples,axis=0)
        def pair(x):
            return dict(mean=float(x.mean()),se=float(x.std(ddof=1)/np.sqrt(len(x))))
        result[name]=dict(original=pair(first),net=pair(revised),delta=pair(revised-first),
                min_moment=min(moments),conditional=miss.tolist(),sample=measured.tolist(),
                frame_rates=received.tolist(),min_rate=float(min(received)),samples=revised.round(10).tolist())
    return result


def experiment(scene,root=HERE,grad=False,joint=False):
    data=input_set(scene,root)
    r=schedule(scene,data,grad=grad,joint=joint)
    r['rates']=review(r,data)
    return r


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',type=int,choices=range(18))
    p.add_argument('--check-gradients',action='store_true')
    p.add_argument('--joint',action='store_true',help='allocate the frame outage budget across protected receivers')
    a=p.parse_args()
    r=experiment(a.scene,grad=a.check_gradients,joint=a.joint)
    print('Slots:',len(r['slots']))
    for tag,t in r['rates'].items():
        print(tag,t['net'],max(t['conditional']),t['min_rate'])
