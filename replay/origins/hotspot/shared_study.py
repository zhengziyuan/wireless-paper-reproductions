"""Matched channel experiment for statistical and instantaneous information."""
import argparse
import json
import numpy as np
from pathlib import Path
from shared_model import (P,HERE,config,model,fields,projector,interval,need,adj,
                            squared,link,combine)
from optimize import (criterion,expanded_moments,translate,Active,phase_step,
                      active_step,start_state)
from instant_replay import pack

METHODS=('NoRIS','TwoStage','AO')


def stage(z,T):
    def fun(p):
        val,g=criterion(z,p,T)
        return float(val),(p.conj()*g).imag
    return fun


def utility(z,W):
    k=len(z['nhu_mean'])
    d=z['direct_mean']@W
    A=z['matrix_mean']@W
    r=z['ground_mean']
    V=z['ground_variance']
    diag=z['direct_variance']+(squared(r)+V)@z['matrix_variance']
    background=diag@squared(W)+V@squared(A)
    ii=np.arange(len(z['direct_mean']))
    slots=ii+k
    def fun(p):
        C=r*p
        F=d+C@A
        B=background+squared(F)
        desired=B[ii,slots].copy()
        B[ii,slots]=0.
        den=1.+B.sum(axis=1)
        total=den+desired
        w=1./total[:,None]-np.full_like(B,1.)/den[:,None]
        w[ii,slots]=1./total
        g=-2.*np.imag(np.sum(C*((w*F.conj())@A.T),axis=0))/np.log(2.)
        return float(np.log2(total/den).sum()),g
    return fun


def verify_gradient(cfg):
    z=model(cfg)
    u=cfg['user'];k=16-u
    rng=np.random.default_rng([800,6*u,int(cfg['beta'])])
    t=rng.normal(size=25);p=np.exp(1j*t)
    W=rng.normal(size=(16,16))+1j*rng.normal(size=(16,16))
    W*=np.sqrt(P)/np.linalg.norm(W)
    a=fields(z,p)
    b=expanded_moments(z,p)[0]
    gap=np.max(abs(a-np.roll(b,k,axis=0)))
    need(gap<1.e-8,'moment order')
    ef=utility(z,W)
    w=physical(z,p,W)
    need(abs(w[0]-ef(p)[0])<1.e-9,'fixed beam score')
    diffs=[]
    for fun in [ef,stage(z,projector(z))]:
        y,g=fun(p)
        v=rng.normal(size=25);v/=np.linalg.norm(v)
        eps=2.e-5
        left,right=[fun(np.exp(1j*(t+j*v)))[0]for j in (-eps,eps)]
        diffs.append(float(abs((right-left)/(2.*eps)-g@v)/max(1.,abs(y),np.linalg.norm(g))))
    need(max(diffs)<1.e-7,'phase derivative')
    return dict(directional=diffs,covariance=float(gap))


def physical(z,p,W):
    k=len(z['nhu_mean'])
    C=fields(z,p)
    gain=np.einsum('ij,aij->aj',W.conj(),C@W).real
    s=np.diag(gain).copy();np.fill_diagonal(gain,0.)
    sinr=s/(1.+gain.sum(axis=1))
    return float(np.log2(1.+sinr[k:]).sum()),sinr


def one(z,T,gate,key,i):
    k=len(z['nhu_mean']);u=len(z['direct_mean'])
    tau=gate['target']
    phase,share=start_state(u,i)
    first=stage(z,T)
    scale=None
    if key=='NoRIS':phase=np.ones(25,dtype=complex)
    if key=='TwoStage':
        phase,h=phase_step(first,phase,True)
        scale=h['scale']
    previous=None
    steps=0;calls=0;phase_iterations=0;delta=None
    for it in range(1,202):
        C=fields(z,phase)
        if previous is not None:share=translate(C,W,k)
        y,a=active_step(Active(C,k,tau,P,gate),share)
        W=y['W']
        score=y['rate']
        if it==1:initial=score
        if previous is not None:
            need(score>=previous-1.e-8,'nondecreasing block steps')
            delta=float(abs(score-previous)/max(1.,abs(previous)))
        calls+=a['evals'];steps+=a['steps']
        f=utility(z,W)
        new,g=f(phase)
        need(abs(new-score)<1.e-8,'moment and utility')
        residual=float(np.linalg.norm(g))
        if key=='TwoStage':residual=float(np.linalg.norm(first(phase)[1])/scale)
        stopped=bool(residual<=1.e-6 and a['residual']<=1.e-5 and
                 (key!='AO'or (delta is not None and delta<1.e-4)))
        if stopped or key!='AO' or it==201:break
        previous=score
        phase,h=phase_step(f,phase)
        phase_iterations+=h['steps']
    final,r=physical(z,phase,W)
    err=abs(np.vdot(W,W).real-P);margin=min(r[:k])-tau
    need(err<1.e-7 and margin>=-1.e-8 and abs(final-score)<1.e-8 and
          np.max(abs(abs(phase)-1.))<1.e-10,'actual power and protection')
    trial=dict(seed=i,first=initial,score=final,stopped=stopped,cycles=it-1,active_steps=steps,
        evals=calls,phase_steps=h['steps']if key=='TwoStage'else phase_iterations,
        active_gap=float(a['residual']),phase_norm=residual,change=delta,
        power_error=float(err),protection_margin=float(margin))
    return trial,phase,W,r


def score_sample(draws,key,phase,W,k,tau):
    H,G,B,_=draws
    C=H if key=='NoRIS'else combine(H,G,B,np.broadcast_to(np.angle(phase),(len(H),25)))
    gain=squared(C@W)
    j=np.arange(16)
    s=gain[:,j,j].copy()
    gain[:,j,j]=0.
    ratio=s/(1.+gain.sum(axis=2))
    rates=np.log2(1.+ratio)
    net=rates[:,k:].sum(axis=1)
    return dict(mean=float(net.mean()),se=float(net.std(ddof=1)/np.sqrt(len(net))),
        users=rates.mean(axis=0).tolist(),outage=(ratio[:,:k]<tau).mean(axis=0).tolist(),
        samples=net.round(10).tolist())


def experiment(db,u,gate,starts=50):
    cfg=config(db,u)
    T=projector(model(cfg))
    draws=link(cfg,0,1000)
    need(gate['feasible'],'no simultaneous design')
    schemes={}
    for key in METHODS:
        z=model(cfg,key!='NoRIS')
        winner=-np.inf;trials=[]
        for i in range(starts):
            row,p,W,r=one(z,T,gate,key,i)
            trials.append(row)
            if row['score']>winner:
                winner=row['score'];choice=i;sel=(p,W,r)
        phase,W,ratios=sel
        mc=score_sample(draws,key,phase,W,16-u,gate['target'])
        schemes[key]=dict(index=choice,trials=trials,score=winner,phase=pack(phase),
              W=pack(W),sinr=ratios.tolist(),mc=mc)
    return dict(U=u,db=db,target=gate['target'],starts=starts,designs=schemes)


def inputs(root=HERE):
    cases=[]
    for label in ['common','requested']:
        for db in [0,10,20]:
            for u,z in enumerate(interval(db,root),1):
                gate=z['profiles'][label]
                need(z['db']==db and z['U']==u,'scenario order')
                if gate['feasible']:cases.append((label,db,u,gate))
    return cases


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db',type=int,choices=[0,10,20],default=20)
    p.add_argument('--users',type=int,choices=range(1,7),default=1)
    p.add_argument('--profile',choices=['common','requested'],default='requested')
    p.add_argument('--starts',type=int,default=50)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    point=interval(a.db)[a.users-1]
    gate=point['profiles'][a.profile]
    if gate['feasible']:
        rec=experiment(a.db,a.users,gate,a.starts)
        for k,v in rec['designs'].items():print(k,v['score'],v['mc']['mean'])
        if a.output:
            with a.output.open('x',encoding='utf8')as f:json.dump(rec,f,allow_nan=False)
    else:
        print('Simultaneous demand',gate['target'],'exceeds the numerical upper bound',point['bounds'][1]['upper'])

