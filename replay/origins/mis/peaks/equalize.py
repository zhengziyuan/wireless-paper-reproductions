"""Remove smoothing bias by solving the active log-ratio KKT equations.

Candidates are verified on the original scan and by an independent
continuous-sector enclosure. Tiny multipliers may leave the working set.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import null_space,eigvalsh
from peak_model import (N,SIZE,Grid,SCALE,extract,physical,witnesses,read,need,pack)
from robust_angles import EdgeSearch as Moving
from floor_steps import signals,certificate

NEIGHBORHOOD=3.e-5


def match(y,support):
    """Track distinct interior and boundary rivals by target and direction."""
    ids=[]
    for entry in support:
        own=y['owner']==entry['target']
        if entry['index']>=0:
            j=np.flatnonzero(own&(y['index']==entry['index']))
            need(len(j)==1,'working grid direction left neighborhood')
            i=int(j[0])
        else:
            d=np.where(own,np.linalg.norm(y['angle']-entry['angles'],axis=1),np.inf)
            i=int(np.argmin(d))
            need(d[i]<.8,'moving peak left neighborhood')
        ids.append(i)
    need(len(set(ids))==len(ids),'distinct active rivals')
    return np.array(ids,int)


def support_state(y,index,weights):
    return [dict(target=int(y['owner'][j]),index=int(y['index'][j]),
          angles=y['angle'][j].tolist(),weight=float(w))for j,w in zip(index,weights,strict=True)]


def multipliers(y,support):
    selected=match(y,support)
    w=np.zeros(len(y['level']))
    w[selected]=[r['weight']for r in support]
    need(w.min()>=0. and w.sum()>0.,'multiplier positivity')
    return w/w.sum()


def system(J,f,B,g,level_count):
    n=J.shape[1]
    m=len(f)
    H=np.zeros((n+m+1,n+m+1))
    H[:n,:n]=B
    # Remove the first-layer common phase gauge.
    H[:N,:N]+=1./N
    H[:n,n:-1]=-J.T
    H[n:-1,:n]=-J
    H[n:n+level_count,-1]=1.
    H[-1,n:n+level_count]=1.
    rhs=np.r_[g,f[:level_count]-f[:level_count].mean(),f[level_count:],0.]
    ans=np.linalg.solve(H,rhs)
    need(max(abs(H@ans-rhs))<1.e-8,'linearized KKT solve')
    return ans[:n],ans[n:-1]


def curvature(B,J):
    # Critical directions annihilate gradients with positive multipliers.
    # Use a numerical rank tolerance to remove almost-dependent rows.
    common=np.r_[np.ones(N)/np.sqrt(N),np.zeros(SIZE-N)]
    Z=null_space(np.vstack((J,common)),rcond=1.e-8)
    reduced=Z.T@B@Z
    eig=eigvalsh(.5*(reduced+reduced.T))
    return dict(dimension=len(eig),smallest=float(eig[0]),largest=float(eig[-1]),
                negative=int((eig< -1.e-9).sum()))


def refine(warm,cap=36,threshold=1.e-8):
    x,slots=extract(warm)
    cls=Grid if warm['mode']=='grid'else Moving
    if warm.get('tracked'):
        from tracking import Tracked
        model=Tracked(slots,warm['anchors'],warm['promoted'])
        model.current=warm['test']['active']
    elif warm.get('oversampled'):
        from fine_peaks import FineSearch
        model=FineSearch(slots,warm['anchors'])
    else:model=cls(slots)
    support=[dict(v)for v in warm['test']['active']if v['weight']>threshold]
    need(len(support)>0,'initial support')
    baseline=None
    beta=np.zeros(9)
    if 'floor'in warm['test']:
        saved=warm['test']['floor']
        baseline=np.array(saved['minimum'])
        beta=np.array(saved['multipliers'])
        beta[beta<=threshold]=0.
    trace=[];stop='iteration_cap'
    for it in range(cap+1):
        y=model.loss(x,NEIGHBORHOOD,2,lambda z:multipliers(z,support))
        ids=match(y,support)
        a=y['weight'][ids]
        J=y['J'][ids]
        f=y['level'][ids]
        B=y['H']
        g=y['grad']
        p=np.flatnonzero(beta>0.)
        if baseline is not None:
            h,T,P=signals(model,x,baseline,beta)
            g=g+beta@T;B=B+P
            J=np.vstack((J,T[p]))
        norm=float(np.linalg.norm(g))
        violation=float(max(f)-y['low'])
        if baseline is not None:
            violation=max(violation,-float(min(h)),float(np.max(abs(h[p]),initial=0.)))
        info=dict(iteration=it,n=len(ids),powers=len(p),score=float(SCALE*y['low']),
                  gradient=norm,spread=violation,least=float(a.min()))
        trace.append(info)
        if norm<=2.e-11 and violation<=2.e-11:
            stop='first_order'
            break
        if it==cap:break
        lowest=int(y['level'].argmin())
        if lowest not in ids and min(f)-y['low']>1.e-11:
            support=support_state(y,ids,a*(1.-1.e-6))
            support+=support_state(y,[lowest],[1.e-6])
            info['action']='add'
            continue
        if baseline is not None:
            lowest=int(h.argmin())
            if lowest not in p and h[lowest]<-1.e-11:
                beta[lowest]=1.e-6
                info['action']='add_power'
                continue
            f=np.r_[f,h[p]]
        d,b=system(J,f,B,g,len(ids))
        size=float(np.linalg.norm(d))
        info['step']=size
        multip=np.r_[a,beta[p]]
        trial=multip+b
        if trial.min()<=1.e-12:
            j=int(trial.argmin())
            if j<len(a):
                mask=np.arange(len(a))!=j
                support=support_state(y,ids[mask],a[mask]/sum(a[mask]))
                info['action']='drop'
            else:
                beta[p[j-len(a)]]=0.
                info['action']='drop_power'
            continue
        scale=min(1.,.08/max(size,1.e-16))
        w=multip+scale*b
        beta[p]=w[len(ids):]
        support=support_state(y,ids,w[:len(ids)]/w[:len(ids)].sum())
        x=x+scale*d
        info['action']='newton'
    phi,theta=model.model.angles(x)
    a,b=physical(x,model.slots)
    test=witnesses(y)if baseline is None else certificate(y,y['weight'],h,T,beta,baseline)
    tangent=curvature(B,J)
    out=dict(mode=model.mode,source=warm['source'],threshold=threshold,cap=cap,
        active_iterations=trace,reason=stop,test=test,critical=tangent,
        phi=pack(phi),theta=pack(theta),point=a,dense=b)
    need(y['low']>=warm['final']['hard_db']/SCALE-1.e-8,'keep feasible warm objective')
    if baseline is not None:need(min(h)>=-1.e-8,'retained echo floor')
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('--threshold',type=float,default=1.e-8)
    p.add_argument('--cap',type=int,default=36)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    q=refine(read(a.source),a.cap,a.threshold)
    print(q['reason'],q['critical'],q['test']['gradient'],q['test']['slack'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)
