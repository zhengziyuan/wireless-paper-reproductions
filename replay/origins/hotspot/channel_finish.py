"""Second-order checks for flagged joint and active-only trials.

The initial results and their line-search flags remain part of every mean.
This module provides a separate correction on the same input, not a restart
with a more favorable channel.
"""
from pathlib import Path
import numpy as np
from channel import need,config,link,combine
from instant_solver import evaluate,base_power,residuals,simplex,downlink,run
from joint import joint
from alternating import alternate
from phase_design import passive
from trust_phase import solve
from check_bank import FOLDER,read,rows,settings
from instant_replay import pack


def optimize(data,a,w,mode,cap=40,tol=1.e-5,*,evaluator=None):
    """Maximize the true rate in a local simplex face and on the circles."""
    H,G,B,base=data
    u=w.shape[1];m=a.shape[1];k=16-u
    joint_mode=mode in ('Joint','Polished')
    ris=mode!='Direct'

    def oracle(t,v):
        l=len(t)
        hs,gs,bs,p0=[np.repeat(x,l,axis=0)for x in data]
        fn=evaluate if evaluator is None else evaluator
        y=fn(hs,gs,bs,t,v,p0,ris)
        if l!=1:return np.column_stack((y['gs'],y['gp']))
        W,r,mar,powr=downlink(combine(H,G,B,t)if ris else H,y,k)
        gap,ang=residuals(y,v,joint_mode)
        y.update(W=W,r=r,value=float(r.sum()),margin=float(mar[0]),spent=float(powr[0]),
             residual=float(max(gap[0],ang[0])),gap=float(gap[0]),angle=float(ang[0]))
        return y

    y=oracle(a,w)
    path=[]
    final_status='budget'
    for step in range(cap+1):
        path.append(dict(physical=y['value'],power=y['gap'],angle=y['angle']))
        if y['residual']<=tol:
            final_status='tolerance'
            break
        if step==cap:break
        # A projected step can release any stream at zero power. Newton
        # calculations use a local face with the largest share as reference.
        cur=np.r_[w[0],a[0]]
        g=np.r_[y['gs'][0],y['gp'][0]]
        support=np.flatnonzero(w[0]>=1.e-8)
        ref=int(np.argmax(w))
        ids=support[support!=ref]
        directions=[]
        for z in ids:
            v=np.zeros(u+m);v[z]=1.;v[ref]=-1.
            directions.append(v)
        if joint_mode:directions.extend(np.eye(u+m)[u:])
        proposals=[]
        if directions:
            T=np.asarray(directions)
            h=np.array([min(2.e-5,.3*w[0,z],.3*w[0,ref])for z in ids]+
                       ([1.e-5]*m if joint_mode else []))
            perturb=h[:,None]*T
            states=np.vstack((cur+perturb,cur-perturb))
            g1,g0=np.split(oracle(states[:,u:],states[:,:u]),2)
            L=((g1-g0)/(2.*h[:,None]))@T.T
            eig,U=np.linalg.eigh(-.5*(L+L.T))
            v=T.T@(U@((U.T@(T@g))/np.maximum(eig,1.e-6)))
            v/=max(1.,np.max(abs(v[u:]))/.5)
            proposals.append((v[:u][None,:],v[u:][None,:]))
        proposals.append((y['gs']/(u*u),y['gp']*.125 if joint_mode else np.zeros_like(a)))
        best=None
        for dw,da in proposals:
            for line in range(16):
                alpha=.5**line
                v=simplex(w+alpha*dw)
                t=a+alpha*da
                proposal=oracle(t,v)
                change=proposal['value']-y['value']
                slope=float(y['gs'][0]@(v-w)[0]+y['gp'][0]@(t-a)[0])
                new=proposal['residual']
                descent=new<.8*y['residual']
                # Compare physical downlink values. The tiny allowance is
                # used only with a measured decrease of the joint residual.
                if (change>=max(1.e-12,1.e-4*slope)or (change>=-1.e-10 and descent)):
                    key=(new<=tol,-new if change<=1.e-10 else change)
                    if best is None or key>best[0]:best=key,proposal,v,t
                    break
            if best is not None and best[0][0]:break
        if best is None:
            final_status='line_search'
            break
        _,y,w,a=best
    need(y['value']>=path[0]['physical']-1.e-8,'physical rate')
    return dict(status=final_status,steps=step,path=path,angles=a[0].tolist(),
        shares=w[0].tolist(),rate=y['value'],spent=y['spent'],margin=y['margin'],
        gap=y['gap'],angle=y['angle'],prices=y['p'][0].tolist())


def recover(panel,index,d,mode,q,x,record=None):
    cfg=config(panel,index)
    H,G,B,t=link(cfg,d,d+1)
    base=base_power(H,16-B.shape[1])
    archive=q if mode in q['methods']else x
    block=archive['methods'][mode]
    excluded=q['admission']['excluded']
    need(d not in excluded and d in block['budget']+block['blocked'],'flagged trial')
    old=archive['raw'][mode][d-sum(j<d for j in excluded)]
    if record:
        a=np.array(record['angles'])[None,:]
        w=np.array(record['weights'])[None,:]
    else:
        need(panel=='4b' and index==6 and mode in ('Joint','Polished'),'pilot record')
        share=None
        if mode=='Polished':
            ao=alternate(H,G,B,t,base)
            share=ao['weights'];t=ao['theta']
        b=joint(H,G,B,t,base,600,initial=share)
        a=b['theta'];w=b['weights']
    phase=None
    if mode=='Trust':
        a,z=solve(H,G,B,a,cap=1000)
        phase=dict(passed=bool(z['stopped'][0]),norm=float(z['raw'][0]),
                   curvature=float(z['curvature'][0]),steps=int(z['steps'][0]))
        b=run(H,G,B,a,base,'Random',iterations=600)
        w=b['weights']
    r=optimize((H,G,B,base),a,w,mode)
    match=float(r['path'][0]['physical']-old)
    if phase is None:need(abs(match)<1.e-6,'same numerical baseline')
    return dict(panel=panel,index=index,method=mode,draw=d,reference=old,
                phase=phase,first_gap=match,passed=r['status']=='tolerance'and(phase is None or phase['passed']),**r)


def pending(panel,index,folder=FOLDER):
    q,x,_=rows(panel,index,folder)
    items=[]
    for mode in ('Direct','Random','Joint','Trust','Polished'):
        r=(q if mode in q['methods']else x)['methods'][mode]
        records={u['draw']:u for u in r.get('restart',[])}
        for i in sorted(r['blocked']+r['budget']):
            items.append(recover(panel,index,i,mode,q,x,records.get(i)))
    return items


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',type=int,choices=range(38),default=11)
    work=pending(*settings()[p.parse_args().case])
    print('eligible',len(work),'passed',sum(v['passed']for v in work))
    for x in work:print(x['draw'],x['method'],x['reference'],x['rate'],x['gap'],x['angle'])
