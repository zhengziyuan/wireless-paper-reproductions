"""A common-start study for the nine-target two-layer echo design.

Use a proximal model for the augmented Lagrangian. Each update solves
a simplex quadratic program in the number of targets. No angular Hessian
or relaxed position variable is needed. Fixed budgets are explicit.
"""
import time
from pathlib import Path
import argparse
import json
import numpy as np
from sensing import Echo,random_starts,envelope,DECLARED,RECOVERED
from aperture import squared,pack,read,need,HERE,SENSE
from maximin import dual,stationarity,improve

LAWS={'single':DECLARED,'archive':RECOVERED}
DB=10./np.log(10.)
STEPS=30
BATCH=32


def dot(a,b):
    return np.sum(a*b,axis=-1)


def norm(a):
    return np.linalg.norm(a,axis=-1)


def seed_batch(model,start,stop):
    need(0<=start<stop<=6000,'indices')
    # Each step of the portable stream consumes all placement components
    # before the phases, even when the binary schedule is recomputed.
    mod=2147483647
    length=model.k*model.offsets+model.size
    digit=241219071*pow(16807,start*length+length-model.size,mod)%mod
    stride=pow(16807,length,mod)
    rows=[]
    for i in range(start,stop):
        rows.append(digit)
        digit=digit*stride%mod
    scale=np.array([pow(16807,j+1,mod)for j in range(model.size)],dtype=np.int64)
    return (np.array(rows,dtype=np.int64)[:,None]*scale%mod)/mod*(2.*np.pi)


def observations(model,x):
    F=model.fields(*model.angles(x))
    powers=squared(F)
    echo=model.eta*powers**2
    den=1.+(model.opponents@echo)
    d=echo/den
    tags=np.argmax(d,axis=2)
    values=np.log(np.maximum(1.e-300,d.max(axis=2)))
    return values,tags


def derivative(model,x,tags):
    n=len(x)
    phi,theta=model.angles(x)
    cells=model.idx[tags]
    i=np.arange(n)[:,None,None]
    target=model.target
    j=target[None,:,None]
    a=np.broadcast_to(phi[:,None,:],(n,model.k,model.m)).copy()
    a[i,j,cells]*=theta[:,None,:]
    F=a@model.A.T
    power=squared(F)
    h=power[:,target,target]
    den=1.+model.eta*np.sum(power**2*model.opponents,axis=2)
    val=np.log(np.maximum(1.e-300,model.eta*h**2))-np.log(den)
    b=-model.eta*power*model.opponents/den[:,:,None]
    b[:,target,target]=1./np.maximum(1.e-150,h)
    g=-4.*np.imag(a*((b*F.conj())@model.A))
    return val,np.concatenate((g,g[i,j,cells]),axis=2)


def lower(f,lam,rho):
    """Minimum over the simplex of y'f + ||y - lam||²/(2 rho)."""
    low=f.min(axis=1)
    t=lam-(f-low[:,None])*rho[:,None]
    y=np.sort(t,axis=1)[:,::-1]
    cuts=(np.cumsum(y,axis=1)-1.)/np.arange(1,1+f.shape[1])
    # The projection threshold is the largest of these prefix means.
    tau=cuts.max(axis=1)
    w=np.maximum(0.,t-tau[:,None])
    v=dot(w,f)+.5*dot(w-lam,w-lam)/rho
    return v,w,low-tau/rho


def active_qp(Q,c):
    """Solve a positive-definite simplex QP. Verify by its linearized gap."""
    n,k=c.shape
    w=np.zeros_like(c)
    active=np.ones_like(c,dtype=bool)
    todo=np.arange(n)
    scale=np.maximum(1.,np.max(np.abs(c),axis=1))
    for _ in range(2*k+4):
        mask=active[todo]
        x=mask.astype(float)
        H=Q[todo]*x[:,:,None]*x[:,None,:]+np.eye(k)*(1.-x[:,None,:])
        rhs=np.stack([x,x*c[todo]],axis=2)
        z=np.linalg.solve(H,rhs)
        den=z[:,:,0].sum(axis=1)
        nu=(1.+z[:,:,1].sum(axis=1))/den
        part=z[:,:,0]*nu[:,None]-z[:,:,1]
        # If any active weight is negative, drop it before checking
        # complementary slackness on the omitted faces.
        use=part>=-1.e-12
        stable=use.all(axis=1)
        active[todo]&=use
        part=np.maximum(0.,part)
        part/=np.sum(part,axis=1)[:,None]
        w[todo]=part
        reduced=c[todo]+(Q[todo]@part[:,:,None])[:,:,0]
        first=np.argmin(reduced,axis=1)
        gap=dot(part,reduced)-np.min(reduced,axis=1)
        fail=gap>2.e-11*scale[todo]
        enter=stable&fail
        active[todo[enter],first[enter]]=True
        todo=todo[fail]
        if not len(todo):break
    for i in todo:
        w[i]=dual(Q[i],c[i])
    z=c+(Q@w[:,:,None])[:,:,0]
    gap=dot(w,z)-z.min(axis=1)
    need(min(w.ravel())>=0 and max(abs(w.sum(axis=1)-1.))<1.e-8 and
         max(gap/scale)<1.e-8,'simplex QP certificate')
    return w,gap


def optimize(model,start,stop,inner=8,outer=STEPS):
    """Track every sweep and retain the best feasible point for each start."""
    x=seed_batch(model,start,stop)
    n=len(x)
    f,idx=observations(model,x)
    best=f.min(axis=1)
    seed=best.copy()
    phase=x.copy()
    top=np.zeros(n,int)
    lam=np.zeros_like(f)
    alpha=np.full(n,4.)
    rho=np.ones(n)
    previous=np.full(n,np.inf)
    tally=np.zeros((n,4),int)
    peak=0.
    frames=[]
    for sweep in range(1,outer+1):
        remaining=np.arange(n)
        for step in range(inner):
            a=remaining
            v,J=derivative(model,x[a],idx[a])
            need(np.max(abs(f[a]-v))<1.e-8,'active echo assignment')
            base,w,eta=lower(v,lam[a],rho[a])
            grad=(w[:,None,:]@J)[:,0]
            use=norm(grad)>1.e-6
            if not use.any():break
            a=a[use]
            v,J,base=v[use],J[use],base[use]
            alpha0=alpha[a]
            h=1./rho[a,None]
            Q=(J@J.transpose(0,2,1))*alpha0[:,None,None]+np.eye(model.k)*h[:,:,None]
            c=v-lam[a]*h
            wp,gap=active_qp(Q,c-v.min(axis=1)[:,None])
            peak=max(peak,float(gap.max()))
            d=alpha0[:,None]*(wp[:,None,:]@J)[:,0]
            model_f=v+(J@d[:,:,None])[:,:,0]
            forecast=lower(model_f,lam[a],rho[a])[0]-base
            need(np.min(forecast)>-1.e-8,'proximal model')
            t=np.minimum(1.,1.5/np.maximum(1.e-9,np.max(abs(d),axis=1)))
            trial_rows=np.arange(len(a))
            tally[a,0]+=1
            for j in range(19):
                trial=x[a[trial_rows]]+t[trial_rows,None]*d[trial_rows]
                b=a[trial_rows]
                alt,offset=observations(model,trial)
                score=lower(alt,lam[b],rho[b])[0]
                tally[b,1]+=1
                ok=score>=base[trial_rows]+.025*t[trial_rows]*np.maximum(0.,forecast[trial_rows])
                if ok.any():
                    ids=b[ok]
                    x[ids]=trial[ok];f[ids]=alt[ok];idx[ids]=offset[ok]
                    moved=trial_rows[ok]
                    alpha[ids]=np.clip(1.65*t[moved]*alpha0[moved],1.e-6,2.e4)
                    improve_idx=ids[f[ids].min(axis=1)>best[ids]]
                    best[improve_idx]=f[improve_idx].min(axis=1)
                    phase[improve_idx]=x[improve_idx]
                    top[improve_idx]=(sweep-1)*inner+step+1
                trial_rows=trial_rows[~ok]
                if not len(trial_rows):break
                t[trial_rows]*=.5
            if len(trial_rows):
                tally[a[trial_rows],2]+=1
                alpha[a[trial_rows]]=np.maximum(1.e-7,.001*alpha0[trial_rows])
            remaining=a
        # No relabeling of the current point to its running best.
        _,J=derivative(model,x,idx)
        _,w,eta=lower(f,lam,rho)
        violation=np.maximum(0.,eta-f.min(axis=1))
        metric=np.max(abs(w-lam),axis=1)/rho
        grad=norm((w[:,None,:]@J)[:,0])
        miss=(grad>1.e-6)
        tally[miss,3]+=1
        achieved=f.min(axis=1)
        slack=dot(w,f-achieved[:,None])
        frames.append(np.column_stack((achieved,eta,violation,best,rho,metric,grad,slack)))
        rho=np.where(metric>.75*previous,np.minimum(2.*rho,1.e5),rho)
        previous=metric;lam=w
    final=np.stack(frames,axis=1)
    need(np.all(np.isfinite(final)) and np.min(best-seed)>=-1.e-9,'finite feasible improvement')
    return dict(seed=seed,score=best,last=achieved,stamps=top,history=final,calls=tally,
          phases=phase,final=x,weights=lam,qp_gap=peak)


def test(model,sample):
    x=sample['phases'][[0,-1]]
    f,sch=observations(model,x)
    f0,g=derivative(model,x,sch)
    lam=sample['weights'][[0,-1]]
    peak=0.
    for j,r in enumerate(x):
        vals,tag=model.choose(r)
        aug,jac=model.gradient(r,tag)
        need(np.array_equal(tag,sch[j]),'placement')
        peak=max(peak,float(max(abs(f[j]-vals))),float(max(abs(f0[j]-aug))),float(np.max(abs(jac-g[j]))))
        for rho in (.03,1.,7.,150.):
            val,w,eta=envelope(vals,lam[j],rho)
            z,v,y=lower(f[j:j+1],lam[j:j+1],np.array([rho]))
            # lower is the negative minimized objective computationally,
            # with the previous multiplier norm restored.
            peak=max(peak,abs(val+z[0]-.5*dot(lam[j],lam[j])/rho),abs(eta-y[0]),max(abs(v[0]-w)))
    need(peak<1.e-7,'gradient or scalar epigraph')
    return float(peak)



def certificate(model,x,w):
    f,idx=model.choose(x)
    score,grad=model.gradient(x,idx)
    return dict(weights=w.tolist(),scheduled=idx.tolist(),minimum=float(f.min()),
                gradient=float(np.linalg.norm(w@grad)),slack=float(w@(score-score.min())))


def group(scene,law,a,b,inner=8):
    before=time.perf_counter()
    model=Echo(scene,LAWS[law])
    res=optimize(model,a,b,inner)
    y=res['history']
    maxdiff=test(model,res)
    win=int(res['score'].argmax())
    v=res['phases'][win]
    last=res['final'][win]
    valid=(y[:,-1,2]<=1.e-6)&(y[:,-1,5]<=1.e-6)&(y[:,-1,6]<=1.e-5)
    pass_kkt=(y[:,-1,6]<=1.e-5)&(y[:,-1,7]<=1.e-6)
    values=[]
    for k in range(b-a):
        values.append([k+a,float(res['seed'][k]),float(res['last'][k]),float(res['score'][k]),
            int(res['stamps'][k]),*res['calls'][k].tolist(),*y[k,-1,4:].tolist(),float(y[k,-1,2])])
    return dict(law=law,first=a,stop=b,inner=inner,outer=STEPS,elapsed=time.perf_counter()-before,
        average=y.mean(axis=0).tolist(),raw=values,qp_gap=res['qp_gap'],check=maxdiff,
        outer_stop=int(valid.sum()),final_stationary=int(pass_kkt.sum()),winner=a+win,peak=float(res['score'][win]),
        phases=v.tolist(),last=last.tolist(),end_certificate=certificate(model,last,res['weights'][win]),
        best_certificate=stationarity(model,v))


def run(start,stop,inner=8,root=SENSE,timeout=320):
    scene=read(root/'settings.json')['points'][0]
    need(0<=start<stop<=6000 and 1<=inner<=50,'range')
    # Verify the jump-ahead indexing against the serial state recurrence.
    test_model=Echo(scene)
    reference=next(random_starts(test_model,4))[1]
    need(np.max(abs(reference-seed_batch(test_model,0,4)))<1.e-14,'initial stream')
    rows=[]
    begin=time.perf_counter()
    for a in range(start,stop,BATCH):
        b=min(a+BATCH,stop)
        for k in LAWS:rows.append(group(scene,k,a,b,inner))
        need([v[0]for v in rows[-2]['raw']]==[v[0]for v in rows[-1]['raw']],'paired starts')
        if time.perf_counter()-begin>timeout:break
    return dict(groups=rows,first=start,end=b,inner=inner,seconds=time.perf_counter()-begin)


if __name__=='__main__':
    opts=argparse.ArgumentParser(description=__doc__)
    opts.add_argument('--first',type=int,default=0)
    opts.add_argument('--end',type=int,default=32)
    opts.add_argument('--inner',type=int,default=8)
    opts.add_argument('--output',type=Path)
    args=opts.parse_args()
    q=run(args.first,args.end,args.inner,timeout=float('inf'))
    for g in q['groups']:print(g['law'],g['winner'],DB*g['peak'],g['final_stationary'])
    if args.output:
        with args.output.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)

