"""Continuous scheduling and unit phasors on the 100-cell communication sweep.

The surface positions have no coupling between users in this objective.
This experiment keeps the continuous probability vectors as variables to
measure the effect of their discretization. See communication.py for the
alternative which eliminates them at every function evaluation.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from aperture import need,pack,squared,unpack
from communication import Downlink,SNR

BUDGET=200
STAGES=40
INNER=100
TOL=1.e-6
INITIAL=10.
FLOOR=1.e-6
ROWS=(9,8,7,6,5)
LINE=40
EXITS='GIL'  # gradient, iteration budget, failed line search


def temperature(stage):
    need(0<=stage<=STAGES,'temperature stage')
    return max(FLOOR,INITIAL*2.**(1-max(1,stage)))


def dimensions(h):
    need(h in ROWS,'archival 100-cell sweep')
    return [h,10],[5,2*(10-h)],8


def rowdot(a,b):
    return np.einsum('ij,ij->i',a,b)


class Probability:
    """Use x=y^2/4 and ||y||=2 per receiver. Angles use their flat metric."""
    def __init__(self,rows):
        self.array=t=Downlink(*dimensions(rows))
        self.rows=rows
        self.dim=t.size+t.offsets*t.k
        need(t.size==100,'constant total area')
        self.flat=t.idx.ravel()

    def initial(self,first,last):
        a=self.array
        start=[]
        for j in range(first,last):
            rng=np.random.default_rng([356881,self.rows,j])
            angles=rng.uniform(-np.pi,np.pi,a.size)
            z=rng.exponential(size=(a.k,a.offsets))
            y=2.*np.sqrt(z/z.sum(axis=-1,keepdims=True))
            start.append(np.r_[angles,y.ravel()])
        return np.asarray(start)

    def view(self,u):
        return u[:,self.array.size:].reshape(len(u),self.array.k,self.array.offsets)

    def move(self,u,d):
        v=u+d
        y=self.view(v)
        y*=2./np.sqrt(np.sum(y*y,axis=-1,keepdims=True))
        return v

    def transport(self,u,d):
        v=d.copy()
        y=self.view(u);r=self.view(v)
        r-=y*(.25*np.sum(y*r,axis=-1,keepdims=True))
        return v

    def values(self,u,mu):
        t=self.array
        phi,theta=t.angles(u[:,:t.size])
        F=t.fields(phi,theta)
        G=squared(F)
        y=self.view(u)
        X=.25*y*y
        p=np.sum(G*X,axis=-1)
        m=p.min(axis=1)
        w=np.exp((m[:,None]-p)/mu)
        z=w.sum(axis=1)
        return m-mu*np.log(z),(phi,theta,F,G,X,p,w/z[:,None])

    def gradient(self,u,parts):
        t=self.array
        phi,theta,F,G,X,p,w=parts
        L=w[:,:,None]*X*F.conj()
        base=phi*(L.sum(axis=-1)@t.A)
        # Different offsets share the same second-layer phase at a cell.
        # Each correction contributes to both phase gradients.
        s=(L.transpose(0,2,1)*t.offset).reshape(-1,t.k)@t.unit.T
        common=phi[:,t.idx]*s.reshape(len(u),t.offsets,t.n)
        second=theta*common.sum(axis=1)
        q=-2.*np.imag(common*(theta[:,None,:]-1.))
        indices=self.flat+np.arange(len(u))[:,None]*t.m
        fix=np.bincount(indices.ravel(),weights=q.ravel(),minlength=base.size)
        first=-2.*base.imag+fix.reshape(base.shape)
        Y=.5*self.view(u)*w[:,:,None]*(G-p[:,:,None])
        return np.concatenate((first,-2.*second.imag,Y.reshape(len(u),-1)),axis=1)

    def diagnostic(self,u,mu):
        value,cache=self.values(u,mu)
        phi,theta,F,G,X,p,w=cache
        error=float(np.max(abs(X.sum(axis=-1)-1.)))
        need(error<2.e-12,'unit-mass columns')
        chosen=X.argmax(axis=-1)
        rounded=np.take_along_axis(G,chosen[:,:,None],axis=-1)[:,:,0].min(axis=1)
        exact=G.max(axis=-1).min(axis=1)
        small=p.min(axis=-1)
        need(np.all(exact+1.e-8>=np.maximum(rounded,small)) and np.all(value<=small+1.e-8),
            'binary assignment bounds')
        g=self.gradient(u,cache)
        with np.errstate(under='ignore'):
            underflow=np.exp(-p/mu).max(axis=-1)==0.
        need(np.isfinite(value).all()and np.isfinite(g).all()and
             np.all(small-value<=mu*np.log(self.array.k)+1.e-9),'smooth bound')
        return dict(smooth=value,continuous=small,rounded=rounded,exact=exact,
            fractional=(1.-X.max(axis=-1)).mean(axis=-1),off=(chosen!=G.argmax(axis=-1)).sum(axis=-1),
            gradient=np.sqrt(rowdot(g,g)),zero=underflow)

    def finite(self):
        u=self.initial(450,454)
        rng=np.random.default_rng(803)
        top=0.
        for mu in (10.,.5,1.e-6):
            val,q=self.values(u,mu)
            g=self.gradient(u,q)
            for name in ('first','second','probability','full'):
                d=rng.normal(size=u.shape);a=self.array
                if name=='first':d[:,a.m:]=0.
                if name=='second':d[:,:a.m]=0.;d[:,a.size:]=0.
                if name=='probability':d[:,:a.size]=0.
                d=self.transport(u,d)
                norm=np.linalg.norm(d,axis=1)
                if not np.any(norm>1.e-10):
                    need(name=='probability'and a.offsets==1,'only a singleton has no scheduling tangent')
                    continue
                need(np.min(norm)>1.e-10,'finite difference direction')
                d/=norm[:,None]
                h=1.e-5
                x,y=[self.values(self.move(u,c*d),mu)[0]for c in (h,-h)]
                top=max(top,float(max(abs(rowdot(d,g)-(x-y)/(2*h)))))
            t=self.array
            for v in u:
                p,b=t.angles(v[:t.size])
                t.response(p,b)
        need(top<2.e-6,'phase or simplex derivative')
        return top


def inner(model,u,mu,limit=INNER,tol=TOL):
    """Batched PR+ with transport, restart and Armijo backtracking."""
    active=np.arange(len(u))
    result=u.copy()
    steps=np.zeros(len(u),int)
    calls=np.zeros(len(u),int)
    flag=np.ones(len(u),int)
    norm_end=np.zeros(len(u))
    previous=None
    baseline=None
    for cycle in range(limit+1):
        x=result[active]
        val,cache=model.values(x,mu)
        calls[active]+=1
        if not cycle:
            baseline=val.copy()
        g=model.gradient(x,cache)
        norm2=rowdot(g,g)
        norm_end[active]=np.sqrt(norm2)
        need(np.all(np.isfinite(val))and np.all(np.isfinite(g)),'finite gradient')
        use=norm2>tol**2
        flag[active[~use]]=0
        if not np.any(use)or cycle==limit:break
        active=active[use]
        x,g,norm2,val=x[use],g[use],norm2[use],val[use]
        initial=np.minimum(1.,.8/np.sqrt(norm2))
        d=g
        scale=initial
        if previous is not None:
            g0,d0,n0,alpha=map(lambda v:v[use],previous)
            coeff=np.maximum(0.,rowdot(g,g-model.transport(x,g0))/n0)
            trial=g+coeff[:,None]*model.transport(x,d0)
            good=(rowdot(trial,g)>.1*norm2)&(rowdot(trial,trial)<100.*norm2)
            d=np.where(good[:,None],trial,g)
            scale=np.minimum(initial,1.65*alpha)
        slope=rowdot(d,g)
        pending=np.arange(len(g))
        for back in range(LINE):
            z=scale[pending]
            h=model.move(x[pending],z[:,None]*d[pending])
            value,cache=model.values(h,mu)
            calls[active[pending]]+=1
            take=(value>=val[pending]+1.e-4*z*slope[pending])&(value>val[pending])
            keep=active[pending[take]]
            result[keep]=h[take]
            steps[keep]+=1
            pending=pending[~take]
            if not len(pending):break
            scale[pending]*=.5
        passed=np.ones(len(g),bool)
        passed[pending]=False
        flag[active[pending]]=2
        if not np.any(passed):break
        previous=(g[passed],d[passed],norm2[passed],scale[passed])
        active=active[passed]
    return result,flag,steps,calls,baseline,norm_end


def point(model,u,stage,seed,status):
    t=model.array
    mu=temperature(stage)
    p,r=t.angles(u[:t.size])
    P=model.view(u[None])[0]
    check=model.diagnostic(u[None],mu)
    X=.25*P*P
    G=squared(t.response(p,r))
    a=X.argmax(axis=-1)
    b=G.argmax(axis=-1)
    z={k:float(q[0])for k,q in check.items()}
    need(abs(min(G[t.target,a])-z['rounded'])<1.e-8 and abs(min(G[t.target,b])-z['exact'])<1.e-8,
         'physical powers')
    _,cache=model.values(u[None],mu)
    return dict(seed=seed,stage=stage,mu=mu,exit=status,phi=pack(p),theta=pack(r),
                angles=u[:t.size].tolist(),y=P.tolist(),rounded=a.tolist(),exact=b.tolist(),
                powers=cache[5][0].tolist(),weights=cache[6][0].tolist(),metrics=z)


def solve(h,first,last):
    need(0<=first<last<=BUDGET,'experiment range')
    model=Probability(h)
    err=model.finite()
    n=last-first
    x=model.initial(first,last)
    before=model.diagnostic(x,INITIAL)
    kept=before['exact'].copy()
    states=x.copy()
    which=np.zeros(n,int)
    first_zero=np.zeros(n,int)
    stop=np.zeros(n,int)
    active=np.arange(n)
    best=np.full(n,-np.inf)
    history=[]
    # The columns include the rejected attempt, if any. Only accepted
    # columns compete with the initial state for the physical incumbent.
    status_log=np.full((n,STAGES),-1,int)
    work_log=np.zeros((n,STAGES,2),int)
    norm_log=np.zeros((n,STAGES))
    exact_log=np.zeros((n,STAGES))
    smooth_log=np.zeros((n,STAGES))
    for j in range(1,STAGES+1):
        mu=temperature(j)
        v,status,steps,calls,entry,norms=inner(model,x[active],mu)
        norm_log[active,j-1]=norms
        info=model.diagnostic(v,mu)
        status_log[active,j-1]=status
        work_log[active,j-1,0]=steps
        work_log[active,j-1,1]=calls
        exact_log[active,j-1]=info['exact']
        smooth_log[active,j-1]=info['smooth']
        need(np.all(info['smooth']>=entry-1.e-8)and
             np.all(entry>=best[active]-1.e-8),'same-temperature ascent and annealing')
        # Reproduce the historical cross-temperature outer comparison.
        # Keep the physical incumbent separately from that last state.
        good=info['smooth']>best[active]
        improve=good&(info['exact']>kept[active])
        kept[active[improve]]=info['exact'][improve]
        states[active[improve]]=v[improve]
        which[active[improve]]=j
        who=active[info['zero']&(first_zero[active]==0)]
        first_zero[who]=j
        stop[active[~good]]=j
        best[active[good]]=info['smooth'][good]
        x[active[good]]=v[good]
        history.append(dict(stage=j,mu=mu,n=len(active),accepted=int(good.sum()),
            improved=int(improve.sum()),no_move=int(np.sum(good&(steps==0))),
            new_temperature_only=int(np.sum(good&(steps==0)&(j>1)&(mu<temperature(j-1)))),
            steps=int(steps.sum()),calls=int(calls.sum()),
            exit=np.bincount(status,minlength=3).tolist(),peak=float(kept.max()),
            entry=float(entry.mean()),average={k:float(z.mean())for k,z in info.items()}))
        active=active[good]
        if not len(active):break
    records=[]
    for j in range(n):
        attempts=int(stop[j]) or STAGES
        accepted=attempts-int(stop[j]>0)
        need(1<=accepted<=attempts and np.all(status_log[j,:attempts]>=0)and
             np.all(status_log[j,attempts:]<0),'accepted stages')
        mu=temperature(accepted)
        r=model.diagnostic(x[j:j+1],mu)
        prior=int(which[j])
        score=np.r_[before['exact'][j],exact_log[j,:accepted]]
        need(prior==int(score.argmax()) and kept[j]==score[prior] and
             abs(r['smooth'][0]-best[j])<1.e-8 and
             abs(r['exact'][0]-score[-1])<1.e-8,'last and retained state')
        status=status_log[j,:attempts]
        steps,calls=work_log[j,:attempts].T
        records.append(dict(seed=j+first,stage=prior,retained_mu=temperature(prior),
             retained_exit=int(status[prior-1])if prior else -1,
             zero=int(first_zero[j]),stop=int(stop[j]),last_stage=accepted,
             last_exit=int(status[accepted-1]),mu=mu,calls=int(calls.sum()),
             steps=int(steps.sum()),exits=np.bincount(status,minlength=3).tolist(),
             exit_trace=''.join(EXITS[k]for k in status),
             step_trace=steps.tolist(),call_trace=calls.tolist(),
             norm_trace=norm_log[j,:attempts].tolist(),
             exact_trace=exact_log[j,:attempts].tolist(),
             smooth_trace=smooth_log[j,:attempts].tolist(),
             initial=float(before['exact'][j]),retained=float(kept[j]),
             last={k:float(z[0])for k,z in r.items()}))
    selected={}
    for label in ('rounded','exact','retained'):
        if label=='retained':
            j=int(np.argmax(kept))
            stage=int(which[j])
            v=states[j]
            value=kept[j]
            status=records[j]['retained_exit']
        else:
            j=int(np.argmax([z['last'][label]for z in records]))
            stage=records[j]['last_stage']
            status=records[j]['last_exit']
            v=x[j]
            value=records[j]['last'][label]
        witness=point(model,v,stage,first+j,status)
        expected=witness['metrics']['rounded'if label=='rounded'else 'exact']
        need(abs(expected-value)<1.e-8,'matching selected state')
        selected[label]=witness
    result=dict(rows=h,first=first,last=last,error=err,records=records,history=history,selected=selected)
    verify_batch(result)
    return result


def audit(model,selected):
    t=model.array
    phi,theta=map(lambda k:unpack(selected[k]),('phi','theta'))
    angles=np.asarray(selected['angles'])
    need(angles.shape==(t.size,)and np.max(abs(np.exp(1j*angles)-np.r_[phi,theta]))<1.e-12,
         'stored phases')
    F=t.response(phi,theta)
    G=squared(F)
    Y=np.array(selected['y'])
    X=Y**2/4.
    need(X.shape==G.shape and np.max(abs(X.sum(axis=-1)-1.))<1.e-12,'feasible schedule')
    i=t.target
    a,b=map(lambda k:np.array(selected[k]),('rounded','exact'))
    for choice in (a,b):
        need(choice.shape==(t.k,)and choice.dtype.kind in 'iu' and
             np.all((0<=choice)&(choice<t.offsets)),'placement indices')
    need(np.array_equal(X.argmax(axis=1),a)and
         np.max(abs(G.max(axis=1)-G[i,b]))<1.e-8,'binary choices')
    p=(X*G).sum(axis=1)
    m=selected['metrics']
    mu=selected['mu']
    need(mu==temperature(selected['stage']),'witness temperature')
    soft=p.min()-mu*np.log(np.sum(np.exp((p.min()-p)/mu)))
    expected=[min(G[i,a]),min(G[i,b]),min(p),soft,(1.-X.max(axis=1)).mean(),np.sum(a!=b)]
    keys=['rounded','exact','continuous','smooth','fractional','off']
    need(max(abs(x-m[k])for x,k in zip(expected,keys,strict=True))<1.e-8,
         'continuous and discrete powers')
    # Separately verify the stable user weights at their recorded powers.
    # Direct summation can move a power by an ulp, amplified when mu is tiny.
    raw=np.asarray(selected['powers'])
    need(raw.shape==p.shape and np.max(abs(p-raw))<1.e-8,'witness user powers')
    w=np.exp((raw.min()-raw)/mu)
    w/=w.sum()
    need(np.max(abs(w-np.asarray(selected['weights'])))<1.e-12,'soft-min weights')
    with np.errstate(under='ignore'):
        need(bool(m['zero'])==bool(np.max(np.exp(-raw/mu))==0.),'underflow indicator')
    # Dense direct differentiation, independent of the shift factorization.
    L=w[:,None]*X*F.conj()
    cell=-2.*np.imag((t.A.T@L).T*t.full(phi,theta))
    correction=cell[np.arange(t.offsets)[:,None],t.idx].sum(axis=0)
    lifted=.5*Y*w[:,None]*(G-p[:,None])
    grad=np.linalg.norm(np.r_[cell.sum(axis=0),correction,lifted.ravel()])
    need(abs(m['gradient']-grad)<1.e-7,'direct gradient')
    return True


def verify_record(row):
    """The rejected attempt is observable but ineligible for selection."""
    stop=row['stop']
    n=stop or STAGES
    last=n-int(stop>0)
    prior=row['stage']
    need(0<=stop<=STAGES and 1<=last<=n<=STAGES and 0<=prior<=last
         and row['last_stage']==last and 0<=row['zero']<=n,'outer exit')
    need(row['mu']==temperature(last) and row['retained_mu']==temperature(prior),
         'separate final and retained stages')
    flags=row['exit_trace']
    need(len(flags)==n and set(flags)<=set(EXITS)
         and row['exits']==[flags.count(k)for k in EXITS],'termination log')
    need(row['last_exit']==EXITS.index(flags[last-1])and
         row['retained_exit']==(EXITS.index(flags[prior-1])if prior else -1),'state exits')
    for k in ('call','step','exact','smooth','norm'):
        values=row[k+'_trace']
        need(len(values)==n and np.isfinite(values).all(),'stage trace '+k)
    for i,flag in enumerate(flags):
        steps,calls,norm=(row[k+'_trace'][i]for k in ('step','call','norm'))
        need(isinstance(steps,int)and 0<=steps<=INNER and isinstance(calls,int),'inner budget')
        need((flag!='G' or norm<=TOL+1.e-15)and(flag=='G'or norm>=TOL-1.e-15)
             and norm>=0. and (flag!='I'or steps==INNER)and(flag!='L'or steps<INNER),
             'inner termination')
        extra=LINE*int(flag=='L')
        need(1+2*steps+extra<=calls<=1+(1+LINE)*steps+extra,'line trial count')
    need(sum(row['call_trace'])==row['calls'] and sum(row['step_trace'])==row['steps'],
         'work totals')
    smooth=np.asarray(row['smooth_trace'])
    exact=np.asarray(row['exact_trace'])
    need(np.all(np.diff(smooth[:last])>0.)and
         (not stop or smooth[-1]<=smooth[-2]),'outer accept rule')
    need(np.all(exact>=0.)and np.all(smooth<=exact+1.e-8),'assignment bound by stage')
    physical=np.r_[row['initial'],exact[:last]]
    need(physical.argmax()==prior and float(physical[prior])==row['retained'],'best physical iterate')
    v=row['last']
    need(abs(smooth[last-1]-v['smooth'])<1.e-8 and abs(exact[last-1]-v['exact'])<1.e-8 and
         v['exact']+1.e-8>=max(v['continuous'],v['rounded']) and
         -1.e-8<=v['continuous']-v['smooth']<=row['mu']*np.log(8.)+1.e-8,'last accepted values')
    return n


def verify_batch(q):
    model=Probability(q['rows'])
    n=q['last']-q['first']
    records=q['records']
    need(0<=q['first']<q['last']<=BUDGET and n==len(records) and 0.<=q['error']<2.e-6,
         'range and derivative check')
    need([r['seed']for r in records]==list(range(q['first'],q['last'])),'ordered start IDs')
    attempts=[verify_record(r)for r in records]
    need(len(q['history'])==max(attempts),'full outer trace')
    kept=np.array([r['initial']for r in records])
    for j,info in enumerate(q['history'],1):
        ids=[i for i,k in enumerate(attempts)if k>=j]
        batch=[records[i]for i in ids]
        accepted=[i for i in ids if records[i]['last_stage']>=j]
        no_move=sum(records[i]['step_trace'][j-1]==0 for i in accepted)
        exits=[sum(r['exit_trace'][j-1]==label for r in batch)for label in EXITS]
        need(info['n']==len(batch) and info['accepted']==len(accepted)and
             info['stage']==j and info['mu']==temperature(j) and info['exit']==exits,'active population')
        need(info['steps']==sum(r['step_trace'][j-1]for r in batch)
             and info['calls']==sum(r['call_trace'][j-1]for r in batch),'stage workload')
        need(info['no_move']==no_move and info['new_temperature_only']==
             (no_move if temperature(j)<temperature(j-1)else 0),'accepted unchanged points')
        need(abs(info['average']['smooth']-np.mean([r['smooth_trace'][j-1]for r in batch]))<1.e-8
             and info['entry']<=info['average']['smooth']+1.e-8,'same-temperature gain')
        changed=0
        for i in accepted:
            now=records[i]['exact_trace'][j-1]
            if now>kept[i]:
                kept[i]=now
                changed+=1
        need(changed==info['improved'] and info['peak']==float(kept.max()),'retention history')
    need(set(q['selected'])=={'rounded','exact','retained'},'all three witnesses')
    for label,witness in q['selected'].items():
        audit(model,witness)
        prior=label=='retained'
        scores=[r['retained']if prior else r['last'][label]for r in records]
        row=records[int(np.argmax(scores))]
        stage=row['stage'if prior else 'last_stage']
        status=row['retained_exit'if prior else 'last_exit']
        need(witness['seed']==row['seed'] and witness['stage']==stage and
             witness['exit']==status and witness['mu']==temperature(stage),'winner identity')
        actual=witness['metrics']
        need(abs(actual['exact'if prior else label]-max(scores))<1.e-8 and
             (not stage or abs(actual['smooth']-row['smooth_trace'][stage-1])<1.e-8),
             'winning stage score')
    if model.array.offsets==1:
        need(all(abs(r['last']['continuous']-r['last']['exact'])<1.e-8 and
                 abs(r['last']['rounded']-r['last']['exact'])<1.e-8 for r in records),
             'full overlap has one choice')
    return n


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rows',type=int,choices=ROWS,default=9)
    parser.add_argument('--first',type=int,default=0)
    parser.add_argument('--last',type=int,default=4)
    parser.add_argument('--save',type=Path)
    z=parser.parse_args()
    need(0<=z.first<z.last<=BUDGET,'experiment range')
    q=solve(z.rows,z.first,z.last)
    for label,r in q['selected'].items():
        k='exact' if label=='retained' else label
        print(label,r['seed'],r['metrics'][k]*SNR)
    if z.save:
        with z.save.open('x',encoding='utf8')as f:json.dump(q,f,allow_nan=False)

