"""Protected-terminal reliability at a fixed downlink, independent of Monte Carlo.

The QoS constraint in this experiment is a ratio of expected powers.
A Gaussian quadratic-form inversion gives the probability of missing it
in an individual active slot. No distributional claim is made for the
cascaded hotspot channel or the maximum over the entire population.
"""
from functools import lru_cache
import math
from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq
from shared_model import config,model,HERE,HIGH,need,adj,squared
from corrected_rows import STAT as METHODS

TAIL=1.e-12
CUT=0.10


def spectrum(mu,variance,W,user,tau):
    """Transform h Q h^H - tau with h a row of independent proper Gaussians."""
    need(0<=user<W.shape[1] and tau>0 and min(variance)>0,'positive threshold and gains')
    desired=W[:,user]
    rest=np.delete(W,user,axis=1)
    Q=np.outer(desired,desired.conj())-tau*(rest@adj(rest))
    sd=np.sqrt(variance)
    A=sd[:,None]*Q*sd
    eig,U=np.linalg.eigh(A)
    nc=squared(adj(U)@(mu.conj()/sd))
    # Verify the first moment without diagonalizing again.
    score=squared(mu@W)+variance@squared(W)
    average=score[user]-tau*(np.delete(score,user).sum()+1.)
    mean=float(eig@(1.+nc)-tau)
    need(abs(average-mean)<1.e-9*max(1.,score[user]),'orientation or units')
    need(eig[-1]>0. and (len(eig)==1 or eig[-2]<1.e-9*eig[-1]),'positive index')
    return eig,nc


@lru_cache(None)
def nodes(order):
    return roots_legendre(order)


def invert(eig,nc,tau,order):
    """P[X < tau], where X is the indefinite quadratic form in the channel."""
    scale=float(np.sqrt((eig**2)@(1.+2.*nc)))
    need(scale>0. and np.isfinite(scale),'positive dispersion')
    z=eig/scale
    level=tau/scale
    # One or more factors decay at least as r^{-k} for r>=T.
    # Keep the monotone exponential envelope for noncentral terms.
    T=1.
    for _ in range(42):
        u=z*T
        bound=-nc@(u*u/(1.+u*u))
        rank=np.sort(abs(u))[::-1]
        k=np.arange(1,len(z)+1)
        factors=np.cumsum(np.log(np.maximum(rank,1.e-300)))
        log_tail=bound-float(np.max(factors+np.log(k*math.pi)))
        if log_tail<=math.log(TAIL):break
        T*=2.
    else:raise ArithmeticError('tail not controlled')
    # Halving pieces keep the rational factors and phase smooth.
    edges=np.r_[0.,np.exp2(np.arange(0,int(round(math.log2(T)))+1))]
    a,b=edges[:-1,None],edges[1:,None]
    grid,w=nodes(order)
    t=((b+a)+(b-a)*grid).reshape(-1)/2.
    weights=((b-a)*w).reshape(-1)/2.
    y=t[:,None]*z
    re=-.5*np.sum(np.log1p(y**2),axis=1)-(y**2/(1.+y**2))@nc
    im=np.arctan(y).sum(axis=1)+(y/(1.+y**2))@nc-level*t
    val=.5-((weights/t)@(np.exp(re)*np.sin(im)))/math.pi
    need(-1.e-8<val<1.+1.e-8,'inversion range')
    return float(np.clip(val,0.,1.)),math.exp(log_tail),T


def probability(mu,var,W,user,tau,details=False):
    d,e=spectrum(mu,var,W,user,tau)
    a,tail,T=invert(d,e,tau,32)
    for n in (64,128,256):
        b,_,_=invert(d,e,tau,n)
        delta=abs(b-a)
        if delta<2.e-10:break
        a=b
    need(delta<2.e-9,'quadrature discrepancy')
    return dict(value=b,tail=tail,T=T,delta=delta,order=n)if details else b


def explicit_test():
    """Rayleigh weighted-exponential tail and rotation invariance."""
    rng=np.random.default_rng(7732)
    worst=0.;cases=0
    for k in [4,7,11,16]:
        for _ in range(8):
            # Strictly more than one nonzero eigenvalue by construction.
            q,h=np.linalg.qr(rng.standard_normal((k,k))+1j*rng.standard_normal((k,k)))
            p=rng.uniform(.35,2.5,k)
            W=q*np.sqrt(p)
            user=2;level=rng.uniform(.25,1.)
            expected=1.-np.exp(-level/p[user])/np.prod(1.+level*np.delete(p,user)/p[user])
            found=probability(np.zeros(k),np.ones(k),W,user,level)
            worst=max(worst,abs(found-expected));cases+=1
    need(worst<1.e-9,'central Gaussian law')
    return dict(cases=cases,error=worst)


def unpack(m):
    return np.array(m['real'])+1j*np.array(m['imag'])


def check_case(q,case,group):
    t=q['target'];U=q['U'];k=16-U
    z=model(config(q['db'],U))
    out=[];active=q.get('active',list(range(k)))
    for name in METHODS:
        r=q['designs'][name]
        W=unpack(r['W'])
        need(W.shape==(16,16)and abs(np.linalg.norm(W)**2-100.)<1.e-7,'beam energy')
        for j in active:
            mu=z['nhu_mean'][j];var=z['nhu_variance'][j]
            gain=squared(mu@W)+var@squared(W)
            physical=gain[j]/(1.+np.delete(gain,j).sum())
            need(physical>t-1.e-8 and physical<=t+1.e-6,'moment constraint')
            v=probability(mu,var,W,j,t,True)
            measured=r['mc']['outage'][j]
            # A per-user quantile. Do not use the measurement to set the
            # design, compute the threshold, or select a configuration.
            func=lambda h:probability(mu,var,W,j,h)-CUT
            lo=t
            if v['value']>=CUT:
                hi=t
                for _ in range(24):
                    lo*=.6
                    if func(lo)<0.:break
            else:
                hi=t*2.
                while func(hi)<0.:hi*=2.
            value=brentq(func,lo,hi,xtol=2.e-11,rtol=1.e-11)
            check=func(value)
            need(abs(check)<1.e-7,'quantile')
            out.append(dict(group=group,case=case,db=q['db'],U=U,slot=q.get('slot',0),method=name,user=j,
                 target=t,moment=float(physical),outage=v['value'],sample=measured,delta=measured-v['value'],
                 standard_error=math.sqrt(v['value']*(1.-v['value'])/1000.),ten_percent=value,
                 shortfall_dB=10.*math.log10(t/value),residual=check,tail_bound=v['tail'],
                 quadrature_change=v['delta'],order=v['order'],endpoint=v['T']))
    return out

def calculate(group,start=0,end=None,root=HERE):
    need(group in ('field','slot'),'population')
    prefix='common-fields'if group=='field'else 'frames'
    files=sorted((root/prefix).glob(group+'-*.json'))
    if end is None:end=len(files)
    need(0<=start<end<=len(files),'file range')
    output=[]
    for i in range(start,end):
        need(files[i].name==f'{group}-{i:02}.json','ordered cases')
        q=json.loads(files[i].read_bytes())
        output.extend(check_case(q,i,group))
    return output


def grouped(rows):
    for kind in ('common','full','frame'):
        for method in METHODS:
            t=[r for r in rows if r['method']==method and
                 (kind=='common'and r['target']<1. or kind=='frame'and r['group']=='slot' or
                  kind in ('frame','full')and r['group']=='field'and r['target']>1.)]
            need(len(t)==(10 if kind=='full'else 225),'protected-link count')
            def stat(col):return np.quantile([r[col]for r in t],[0.,.5,1.]).tolist()
            yield dict(contract=kind,method=method,users=len(t),outage=stat('outage'),sample=stat('sample'),
                       loss_dB=stat('shortfall_dB'),mean_error=float(np.mean([r['delta'] for r in t])),
                       maximum_error=max(abs(r['delta'])for r in t),
                       max_standardized=max(abs(r['delta']/r['standard_error'])for r in t),
                       quadrature=max(r['quadrature_change']for r in t),tail=max(r['tail_bound']for r in t))


def records(root=HERE):
    return [z for key in ('field','slot')for f in sorted((root/'outage').glob(key+'-*.json'))for z in json.loads(f.read_bytes())]


def verify(rows,root=HERE):
    test=explicit_test()
    ids=set()
    for r in rows:
        key=(r['group'],r['case'],r['method'],r['user'])
        need(key not in ids,'one row per active protection')
        ids.add(key)
        need(r['tail_bound']<=TAIL*1.01 and r['quadrature_change']<2.e-9 and
             abs(r['residual'])<1.e-7 and 0.<=r['outage']<=1.,'numerics')
    need(len(ids)==1350,'common, requested and subframe rows')
    err=0.
    for mode,file in [('field',0),('field',16),('field',18),('slot',1),('slot',38)]:
        pair=calculate(mode,file,file+1,root)
        for z in pair:
            [y]=[x for x in rows if (x['group'],x['case'],x['method'],x['user'])==(mode,file,z['method'],z['user'])]
            err=max(err,*[abs(y[k]-z[k])for k in ('outage','ten_percent','sample')])
    need(err<1.e-7,'witnesses')
    from corrected_rows import write_table
    return dict(test=test,error=err,summary=list(grouped(rows))),write_table(rows)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--all',action='store_true')
    a=p.parse_args()
    data=records()
    if a.all:
        payload=calculate('field')+calculate('slot')
        need(len(payload)==len(data),'length')
        for x,y in zip(payload,data,strict=True):
            for k in ('group','case','method','user'):need(x[k]==y[k],'row ordering')
            for k in ('outage','ten_percent','sample','moment'):need(abs(x[k]-y[k])<1.e-7,k)
    z,text=verify(data)
    need((HERE/'outage.csv').read_bytes()==text.encode(),'table')
    print(z['summary'])

