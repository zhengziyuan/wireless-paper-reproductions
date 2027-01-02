"""Recompute matched placement contrasts and the fresh-field audit.

One replication is a slow layout. Diffuse draws are repeated observations
within it. Conditional simulation error and between-layout uncertainty are
reported separately. The same layouts drive every column in a panel.
"""
import argparse
import csv
import io
import json
import math
import numpy as np
from scipy.stats import t
from canonical import (ROOT,FOLDER,ORDER,COUNT,load_bank,require,read,fresh,scatter,
                       scalar_rates,evaluate,replay,TOL)
from matched_fast import chart,panels,pack

SIDES=('fixed','mobile')
POLICIES=('proportional','mrt','equal','zf')
COLS=tuple(s+'_'+k for s in SIDES for k in POLICIES)


def replay_first(key,rows,bank,root):
    H,p,error=fresh(key,bank,np.arange(50),1,root)
    n,m,power=p['n'],p['m'],p['power']
    weights=np.asarray([q['example']for q in rows])
    require(weights.shape==(50,2,m)and np.min(weights)>=0 and
            np.max(abs(weights.sum(axis=2)-1.))<1.e-9,'power')
    rates=[]
    for j in range(2):
        h=H[j]
        z=H[j*2]
        basic=scalar_rates(z,power)
        mrt=scalar_rates(h,power)['MRT']
        adaptive,gap=replay(h*np.sqrt(power),weights[:,j])
        require(max(gap)<=TOL and max(abs(adaptive-evaluate(h*np.sqrt(power),weights[:,j])))<1.e-7,
                'adaptive direct check')
        rates.extend([mrt,adaptive,basic['ZF'],basic['water']])
    scores=np.array(rates).T
    observed=np.array([q['rates']for q in rows])
    require(observed.shape==scores.shape and abs(scores-observed).max()<1.e-7,'first observation')
    return p,float(abs(scores-observed).max())


def case(j,folder,root,bank,full=True):
    key=ORDER[j]
    v=read(folder,'results/'+key)
    rows=v['rows']
    require(v['id']==j and v['key']==key and v['count']==COUNT and
            [r['id']for r in rows]==list(range(50)),'slow populations')
    checks=v['checks']
    require(len(checks)==25 and max(r['unitary']for r in checks)<1.e-10,'unitary coupling')
    gaps=np.array([r['gaps']for r in checks])
    require(gaps.shape==(25,2)and np.max(gaps)<=TOL,'power optimality residuals')
    cfg,err=replay_first(key,rows,bank,root)
    if full:
        info=read(folder,'native/'+key)
        e=np.array(info['errors'])
        require(info['cases']==1 and info['states']==100000 and e.shape==(10,)and
                e[6]<=TOL and np.max(np.delete(e,6))<1.e-7,'MATLAB replication')
    values=np.array([r['means']for r in rows])
    sd=np.array([r['sd']for r in rows])
    require(values.shape==(50,8)and sd.shape==(50,4)and np.min(sd)>=0 and
            np.isfinite(values).all()and np.isfinite(sd).all()and np.min(values)>=0,
            'paired layout outcomes')
    require(np.min(values[:,1::2]-values[:,0::2])>=-1.e-7,'optimized allocation')
    diff=values[:,4:]-values[:,:4]
    if cfg['m']==1:
        require(np.max(abs(diff))<1.e-10 and np.max(sd)<1.e-10,'single user')
        diff[:]=0.
    meta={k:cfg[k]for k in ('n','m','kappa','power')}
    tag=dict(key=key,**meta)
    data=dict(tag,**{k:float(a)for k,a in zip(COLS,values.mean(axis=0),strict=True)})
    data['gap']=float(gaps.max())
    data['repairs']=sum(sum(t['repairs'])for t in checks)
    data['short_caps']=sum(sum(t['capped'])for t in checks)
    # With 50 layout pairs, use t critical values as an approximation.
    # Multiple tests reuse the samples. Bonferroni does not need their
    # independence. The layout sampling model is still an assumption.
    z=float(t.ppf(.975,49))
    joint=float(t.isf(.025/(57*4),49))
    for i,policy in enumerate(POLICIES):
        mu=float(diff[:,i].mean())
        se=float(diff[:,i].std(ddof=1)/math.sqrt(50))
        mc=float(np.linalg.norm(sd[:,i])/(50*math.sqrt(COUNT)))
        data[policy]=mu
        data[policy+'_se']=se
        data[policy+'_conditional']=mc
        for label,ratio in (('',z),('_family',joint)):
            data[policy+label+'_lo']=mu-ratio*se
            data[policy+label+'_hi']=mu+ratio*se
    layouts=[dict(key=key,layout=i,**{k:float(v)for k,v in zip(COLS,row,strict=True)})
             for i,row in enumerate(values)]
    return data,layouts,err


def raw_draws(folder):
    first=read(folder,'first')
    expected=np.asarray(first['real'])+1j*np.asarray(first['imag'])
    actual=np.concatenate([scatter(range(j,j+5))[:,0]for j in range(0,50,5)])
    require(expected.shape==actual.shape and np.max(abs(expected-actual))<1.e-13,'common scatter')


def compare(rows):
    from plots import Frame
    g=Frame('MA   /   Rechecking weak line-of-sight gains',
            'Placement effect in bit/s/Hz   ·   Paired layout means ± two standard errors   ·   Five lowest Rician factors',
            'The two samples use different diffuse couplings. Each comparison uses the same 50 layouts. These are pointwise error bars.',4)
    g.legend([('10 fades · original pairing','#b14c30',False),
              ('1,000 fresh fades · canonical pairing','#007362',False)])
    keys={r['key']:r for r in rows}
    with (ROOT/'controls'/'contrasts.csv').open(encoding='utf8')as f:
        short={r['key']:r for r in csv.DictReader(f)}
    db=range(-20,1,5)
    labels=[f'{d} dB' for d in db]
    for part,(k,title) in enumerate((('mrt','MRT · adaptive'),('zf','ZF · water filling'))):
        for num,n in enumerate((6,4)):
            groups=[]
            for table,c in ((short,'#b14c30'),(keys,'#007362')):
                cases=[table[f'k-{n}-{d+20}']for d in db]
                groups.append(([dict(mean=float(r[k]),se=float(r[k+'_se']))for r in cases],c))
            g.interval_panel(part*2+num,f'N = {n}    /    {title}',labels,groups,.025)
    return g.close()


def aggregate(folder=FOLDER,root=ROOT):
    raw_draws(folder)
    bank=load_bank(root)
    data=[];pairs=[]
    for i in range(len(ORDER)):
        r,x,_=case(i,folder,root,bank)
        data.append(r);pairs.extend(x)
    keys={r['key']:r for r in data}
    require(len(keys)==61 and sum(r['m']>1 for r in data)==57,'settings')
    index=pack([dict(figure=f,panel=n,x=x,**keys[key])for f,n,x,key in panels()])
    return {'paired.csv':index,'layouts.csv':pack(pairs),
            'power.svg':chart(data,fresh=True),'users.svg':chart(data,True,True),
            'factor.svg':compare(data)}


def verify():
    for k,v in aggregate().items():
        released=(FOLDER/k).read_text('utf8')
        if v==released:continue
        require(k.endswith('.csv'),'chart '+k)
        for p,q in zip(csv.reader(io.StringIO(released)),csv.reader(io.StringIO(v)),strict=True):
            for a,b in zip(p,q,strict=True):
                if a!=b:require(abs(float(a)-float(b))<1.e-7,'table '+k)


if __name__=='__main__':
    verify()
    print('Rebuilt 61 independent-fading checks on 50 layout pairs, with 1,000 observations per layout.')
