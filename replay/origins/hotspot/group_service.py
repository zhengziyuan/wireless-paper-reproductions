"""Schedule protection groups when simultaneous statistical service is infeasible.

Groups change the service contract. Each group gets the full instantaneous
link budget during its share of the frame. Each hotspot shares time with
every group. No figure readouts enter the grouping rule.
"""
from pathlib import Path
import argparse
import json
from itertools import combinations
import numpy as np
from uplink import (model,need,covariances,slopes,targets,inverse_power,protect,
                    adj,squared)

HERE=Path(__file__).resolve().parent
TAU=10.**.3
P=25.
LIMIT=12.5


def activity(x):
    """The protected-only test uses the same threshold as the downlink."""
    k=x['k']
    test=x['protected']
    full=protect(test,TAU,P)
    if full['feasible']:
        return dict(full=full,selection='simultaneous',parts=[dict(users=list(range(k)),base=full)])
    # Balance the sizes, then reduce interference from near-parallel
    # steering columns. No hotspot scores enter the search.
    gram=squared(adj(x['H'][:,:k])@x['H'][:,:k]/16.)
    np.fill_diagonal(gram,0.)
    attempts=[]
    rng=np.random.default_rng([14546,k])
    for groups in range(2,k+1):
        parts=partitions(gram,groups,rng)
        for credit in [LIMIT,P]:
            proposals=[]
            for rank,term in enumerate(parts):
                direct=[]
                ids=term[2]
                for members in ids:
                    q=protect(test[members],TAU,credit)
                    if not q['feasible']:break
                    direct.append(dict(users=members,base=q))
                if len(direct)==groups:
                    proposals.append((max(r['base']['required']for r in direct),rank,direct))
            attempts.append(dict(groups=groups,tested=len(parts),budget=credit,valid=len(proposals)))
            if proposals:
                cost,rank,scheduled=min(proposals)
                need(sorted(i for slot in scheduled for i in slot['users'])==list(range(k)),'coverage')
                return dict(full=full,selection='partition',parts=scheduled,attempts=attempts,
                            credit=credit,rank=rank,worst=cost)
    raise ValueError('no feasible plan')


def partitions(G,n,rng):
    """Use exhaustive balanced bipartitions only for the correlation proxy."""
    m=len(G)
    if n==2:
        first=m//2
        options=np.array(list(combinations(range(m),first)),dtype=int)
        if not m%2:options=options[options[:,0]==0]
        Z=np.zeros((len(options),m))
        Z[np.arange(len(Z))[:,None],options]=1.
        A=(Z@G)*Z
        B=((1.-Z)@G)*(1.-Z)
        order=np.lexsort((A.sum(axis=1)+B.sum(axis=1),np.maximum(A.sum(axis=1),B.sum(axis=1))))
        pools=[[opt.tolist(),np.flatnonzero(Z[i]==0).tolist()]for i in order[:16]for opt in [options[i]]]
    else:
        # Several deterministic orderings with balanced group sizes.
        rows=list(range(m))
        pools=[]
        for a in range(64):
            perm=np.argsort(-G.sum(axis=1))if a==0 else rng.permutation(rows)
            groups=[[]for j in range(n)]
            remaining=[(m+n-1-j)//n for j in range(n)]
            for j in perm:
                _,_,i=min((float(np.sum(G[j,ids])),len(ids),i)for i,ids in enumerate(groups)if remaining[i])
                groups[i].append(int(j))
                remaining[i]-=1
            pools.append(groups)
    scores={}
    for part in pools:
        ids=tuple(sorted(tuple(sorted(r))for r in part))
        sums=[float(np.sum(G[np.ix_(r,r)]))for r in ids]
        scores[ids]=(max(sums),sum(sums),[list(r)for r in ids])
    return sorted(scores.values())[:12]


def admission():
    scenes=json.loads((HERE/'scenes.json').read_bytes())
    prior=json.loads((HERE/'admission.json').read_bytes())['admission']
    output=[]
    for t in prior:
        if t['profile']!='high':continue
        x=model(scenes[t['U']-1],t['db'],ground=1.)
        q=activity(x)
        need(q['full']['feasible']==t['feasible'],'simultaneous test')
        output.append(dict(U=t['U'],db=t['db'],**q))
    return output


class Slot:
    """One scheduled hotspot. The protected group remains fixed."""
    def __init__(self,x,group,j):
        self.x=x
        self.j=j
        ids=group['users']
        self.users=ids+[j]
        self.k=len(ids)
        self.basis=np.array(group['base']['powers']+[0.])
        need(x['k']<=j<16 and all(v<x['k']for v in ids),'slot assignment')

    def recover(self,phase):
        k=self.k
        tau=TAU
        C=covariances(self.x,phase)[0][self.users]
        _,G,_,_=slopes(C,self.basis)
        prev=0.
        for step in range(1,41):
            A=(1.+tau)*np.diag(np.diag(G)[:k])-tau*G[:k,:k]
            a,b=np.linalg.solve(A,np.column_stack([np.full(k,tau),tau*G[:k,k]])).T
            p=(P-a.sum())/(1.+b.sum())
            q=np.r_[a+p*b,p]
            need(p>=prev-1.e-8 and p>0. and min(q)>0.,'positive uplink powers')
            V,G,_,gaps=slopes(C,q)
            ratio=targets(G,q)
            if np.max(abs(ratio[:k]-tau))<1.e-10:break
            prev=p
        else:raise ValueError('receive update limit')
        y=inverse_power(G,q)
        W=V*np.sqrt(y)
        test=np.sum(W.conj()*(C@W),axis=1).real
        s=test.diagonal().copy()
        np.fill_diagonal(test,0.)
        check=s/(1.+test.sum(axis=1))
        need(np.max(abs(check-ratio))<1.e-8 and abs(np.vdot(W,W).real-P)<1.e-8,'rate and power')
        # Bound the improvement under the fixed phases by a positive
        # semidefinite dual certificate for the attained SINRs.
        S=np.eye(16)+np.einsum('j,jik->ik',q,C)
        Z=S-((1.+1./ratio)*q)[:,None,None]*C
        mineig=float(np.linalg.eigvalsh(.5*(Z+adj(Z))).min())
        need(mineig> -1.e-8,'dual feasibility to tolerance')
        return W,check,dict(price=q.tolist(),power=y.tolist(),steps=step,minimum=mineig,
                min_gap=float(gaps.min()),error=float(np.max(abs(check[:k]-tau))))

    def derivative(self,W,p):
        x=self.x;j=self.j
        A=adj(x['A'])@W
        b=x['B'][:,j-x['k']].conj()
        terms=(b*p)[:,None]*A
        f=x['direct'][:,j].conj()@W+terms.sum(axis=0)
        strength=squared(f)+x['white'][j]*squared(W).sum(axis=0)
        strength+=np.sum(W.conj()*(x['extra']@W),axis=0).real
        den=1.+strength[:-1].sum()
        s=strength[-1]
        d=-2*np.imag(terms*f.conj())
        gradient=(d[:,-1]-s/den*d[:,:-1].sum(axis=1))/(np.log(2.)*(s+den))
        return float(np.log2(1.+s/den)),gradient

    def cost(self,theta):
        p=np.exp(1j*theta)
        W,r,t=self.recover(p)
        rate,g=self.derivative(W,p)
        need(abs(np.log2(1.+r[-1])-rate)<1.e-8,'envelope derivative')
        return -rate,-g

    def alignment(self):
        x=self.x;j=self.j
        b=x['B'][:,j-x['k']].conj()
        return -np.angle(b*(adj(x['A'])@x['direct'][:,j]))

    def check(self):
        rng=np.random.default_rng([17601,self.j,self.k])
        theta=rng.uniform(-np.pi,np.pi,25)
        t,g=self.cost(theta)
        error=0.
        for _ in range(3):
            v=rng.normal(size=25)
            v/=np.linalg.norm(v)
            a,b=[self.cost(theta+r*v)[0]for r in (1.e-5,-1.e-5)]
            error=max(error,abs((a-b)/2.e-5-v@g))
        need(error<1.e-5,'complete derivative at varying optimal beam')
        return float(error)


def phases(engine,cycles=8):
    from scipy.optimize import minimize
    z=engine.x
    rng=np.random.default_rng([887463,int(z['sat']),engine.j,engine.k])
    rows=[]
    best=-np.inf;selected=None
    for seed in range(cycles):
        init=engine.alignment()if not seed else rng.uniform(-np.pi,np.pi,25)
        initial=engine.cost(init)[0]
        r=minimize(engine.cost,init,jac=True,method='L-BFGS-B',
            options=dict(maxiter=500,maxls=35,gtol=1.e-8,ftol=1.e-14))
        score,g=engine.cost(r.x)
        need(score<=initial+1.e-8,'monotone')
        error=float(np.linalg.norm(g))
        z0=dict(seed=seed,value=-score,initial=-initial,steps=int(r.nit),calls=int(r.nfev),status=int(r.status),
              gradient=error,stopped=error<=1.e-5)
        rows.append(z0)
        if -score>best:
            selected=seed;winner=r.x
            best=-score
    return np.exp(1j*winner),dict(chosen=selected,runs=rows)


def random(n=1000):
    """Matched blocks. All slots share a channel draw during one frame."""
    rng=np.random.RandomState(3309957)
    def block(k,m):
        u=rng.rand(n,m,k);v=rng.rand(n,m,k)
        return (np.sqrt(-np.log(u))*np.exp(2j*np.pi*v)).transpose(0,2,1)
    return block(16,16),block(25,16),block(6,25)


def links(x,draws):
    h,g,r=draws
    H=adj(x['direct'])+h*np.sqrt(x['m']/(1+x['sat']))[None,:,None]
    G=adj(x['A'])+g*np.sqrt(x['m0']/(1+x['sat']))
    R=adj(x['B'])+r[:,:x['users']]*np.sqrt(x['mg']/(1+x['ground']))
    return H,G,R


def cx(W):return dict(real=W.real.tolist(),imag=W.imag.tolist())


def unpack(W):return np.array(W['real'])+1j*np.array(W['imag'])


def estimate(engine,links,p,W):
    D,G,R=links
    U=engine.users
    H=D[:,U,:].copy()
    j=engine.j-engine.x['k']
    H[:,-1:]+=(R[:,j:j+1]*p)@G
    power=squared(H@W)
    sig=power.diagonal(axis1=1,axis2=2).copy()
    pos=np.arange(len(U))
    power[:,pos,pos]=0.
    return sig/(1.+power.sum(axis=2))


def result(x,group,service,user,draws,control):
    e=Slot(x,group,x['k']+user)
    if control=='optim':
        p,history=phases(e)
    else:
        p=np.ones(25,complex) if control=='direct'else np.exp(1j*e.alignment())
        history=None
    W,r,dual=e.recover(p)
    ratios=estimate(e,draws,p,W)
    rate=np.log2(1.+ratios)
    outage=ratios[:,:-1]<TAU
    return dict(group=service,user=user,angles=np.angle(p).tolist(),beam=cx(W),certificate=dual,
         ratios=r.tolist(),method=control,rate=float(np.log2(1.+r[-1])),history=history,
         mc=rate.mean(axis=0).tolist(),outage=outage.mean(axis=0).tolist()),rate


def statistics(rate):
    mn=rate.mean(axis=0);se=rate.std(axis=0,ddof=1)/np.sqrt(len(rate))
    return float(mn),float(se)


def experiment(scene,gate,draws=None):
    if draws is None:draws=random()
    u=scene['U'];k=16-u
    db=gate['db']
    groups=gate['parts']
    need(gate['U']==u,'setting')
    count=len(groups)
    slots=count*u
    x=model(scene,db,ground=1.)
    cost=[0.]*k
    for group in groups:
        for i in group['users']:cost[i]=1./count
    need(min(cost)>0,'everyone is scheduled')
    direct=model(scene,db,ground=1.,cascade=0.)
    methods={};mc={};pairs=[]
    for control in ['direct','alignment','optim']:
        physical=direct if control=='direct'else x
        data=links(physical,draws)
        running=np.zeros((len(data[0]),16))
        active=np.zeros(k)
        rows=[]
        for i,group in enumerate(groups):
            ids=group['users']
            for j in range(u):
                r,t=result(physical,group,i,j,data,control)
                running[:,ids+[k+j]]+=t/slots
                active[ids]+=np.array(r['outage'])/u
                rows.append(r)
        mc[control]=running[:,k:].sum(axis=1)
        avg,se=statistics(mc[control])
        means=running.mean(axis=0)
        methods[control]=dict(points=rows,moment=float(np.mean([r['rate']for r in rows])),
                   mean=avg,SE=se,per_user=means.tolist(),protected_outage=active.tolist(),
                   min_service=float(min(means[:k])),min_hotspot=float(min(means[k:])))
    for a,b in [('alignment','direct'),('optim','direct'),('optim','alignment')]:
        mean,se=statistics(mc[a]-mc[b])
        pairs.append(dict(first=a,second=b,mean=mean,SE=se))
    need(methods['optim']['moment']>=methods['alignment']['moment']-1.e-8,'aligned start')
    return dict(U=u,db=db,groups=count,slots=slots,draws=len(draws[0]),duty=cost,methods=methods,pairs=pairs)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--case',type=int,choices=range(18),default=12)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    t=admission()[a.case]
    scenes=json.loads((HERE/'scenes.json').read_bytes())
    y=experiment(scenes[t['U']-1],t)
    for k,v in y['methods'].items():print(k,v['moment'],v['mean'],v['min_service'],v['min_hotspot'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(y,f,allow_nan=False)
