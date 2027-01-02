"""Check a second rounding effect: products too small for binary64.

Widen the direct strict gate only when b has rounded to zero and the
auxiliary is positive in magnitude but smaller than sqrt(tiny). Test the
sign of b / |a| before multiplying by |a| again. Scores stay unchanged.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from selection import (qt, POWER, TARGET, N, K, U, CYCLES, PROPOSALS, solve_step,
                       field_terms, proposals, need, unpack)
from rounding_tables import read, dump, csv_text

SMALL = np.sqrt(np.finfo(float).tiny)
SELECTED = ('rate20','rate100',*[f'u{j}_{i}' for i in (20,100) for j in range(1,U+1)])
DIAGNOSTICS = ('recovered_first','recovered_candidates','rejected','different_strict',
               'different_domain','held','split_strict','split_domain','drop','active_gap',
               'passive_gap','root_error','power_error','shortfall')


def select(step,d,C,protected,draw,i):
    b = step['b']
    mask = step['strict']
    idx = step['idx']
    exemplar = None
    # No change unless an exactly zero unshifted term came from a tiny auxiliary.
    if np.any(b==0.):
        W = step['follow'][0][1]
        phase = step['phase']
        a = qt.physical(d+phase@C,protected,W)[0]
        rho = np.abs(a)
        small = (rho>0.) & (rho<SMALL)
        if np.any(small):
            trial, _ = proposals(step['V'],phase,draw,i)
            rebuilt,s,D = field_terms(d,C,W,trial,a)
            need(np.max(abs(rebuilt-b))<1.e-8 and
                 np.array_equal((rebuilt==0.)[:,small],(b==0.)[:,small]),'same candidates')
            unit = np.divide(a,rho,where=rho>0.,out=np.zeros_like(a))
            test = 2.*(unit.conj()*s).real-rho*D
            rescue = (b==0.) & small & (test>0.)
            mask = ((b>0.)|rescue).all(axis=1)
            # Retain a clear underflow example, far from the last subnormal.
            eligible = rescue[0] & (rho<1.e-168) & (rho>1.e-240)
            if np.any(eligible):
                j = int(np.flatnonzero(eligible)[0])
                exemplar=dict(draw=draw,cycle=i,user=j+1,beam=qt.pack(W),angles=np.angle(phase).tolist(),
                    signal=float(abs(s[0,j])),denominator=float(D[0,j]),rho=float(rho[j]),
                    original=float(b[0,j]),rescaled=float(test[0,j]),
                    log10_b=float(2.*np.log10(abs(s[0,j]))-np.log10(D[0,j])),
                    direct_accepted=bool(step['strict'][0]),scaled_accepted=bool(mask[0]))
    need(np.all(~step['strict']|mask) and np.all(~mask|step['domain']),'nested tests')
    chosen = int(np.where(mask,step['scores'],0.).argmax())
    if chosen in idx:
        point = step['follow'][idx.index(chosen)]
        rates = step['users'][idx.index(chosen)]
    else:
        w,warm = step['follow'][0][1:3]
        y = d+trial[chosen]@C
        value = qt.physical(y,protected,w)[1]
        rates = qt.stats(y,y@w)[1].tolist()
        point = (trial[chosen],w,warm,value)
    need(abs(sum(rates)-point[-1]) < 1.e-8 and point[-1]>=step['scores'][chosen]-1.e-7,
         'physical score and lower bound')
    return chosen,point,rates,mask,exemplar


def recompute(draw,arrays,library,source,clocks):
    h,g,r,t=(v[draw] for v in arrays[:4])
    d=h[K:]
    C=r[:,:,None]*g[None]
    protected=h[:K]
    phase=np.exp(1j*t)
    W,_=qt.initial(h,g,r,t)
    initial=qt.physical(d+phase@C,protected,W)[1]
    need(abs(initial-source['initial'])<1.e-7,'initial design')
    point=(phase,W,None,initial)
    q=dict(draw=draw,**dict.fromkeys(DIAGNOSTICS,0))
    saved=None
    for i in range(1,CYCLES+1):
        step=solve_step(library,d,C,protected,point,draw,i,clocks)
        chosen,point,rates,mask,ex=select(step,d,C,protected,draw,i)
        if ex is not None and saved is None:
            saved=ex
        mismatch=mask & ~step['strict']
        q['recovered_first']+=int(mismatch[0])
        q['recovered_candidates']+=int(sum(mismatch[1:]))
        q['rejected']+=int(not mask[0])
        q['held']+=int(chosen==0)
        q['drop']+=int(point[3]<step['active']-1.e-7)
        for key,idx in zip(('strict','domain'),step['idx'],strict=True):
            if chosen!=idx:
                q['different_'+key]+=1
                if not q['split_'+key]:
                    q['split_'+key]=i
        for key,v in zip(('active_gap','passive_gap','root_error','power_error','shortfall'),
                    (step['ar']['gap'],step['qr']['gap'],step['error'],abs(step['watts']-POWER),
                     -step['margin']),strict=True):
            q[key]=max(q[key],float(v))
        if i in qt.POINTS:
            for which in ('strict','domain'):
                if not q['split_'+which]:
                    ref=source[which]['points'][qt.POINTS.index(i)]
                    need(abs(ref['rate']-point[-1])<1.e-7 and
                         max(abs(np.asarray(ref['users'])-rates))<1.e-7,'common path checkpoints')
            q[f'rate{i}']=point[-1]
            for j,v in enumerate(rates,1):
                q[f'u{j}_{i}']=v
    return q,saved


def source_rows(paths):
    data={}
    for f in paths:
        z=read(f)
        need(not z['pilot'] and z['meta']['watts']==POWER and z['meta']['threshold']==TARGET
             and z['admission']['admitted']==N,'paired inputs')
        for v in z['entries']:
            need(v['draw'] not in data,'draw overlap')
            data[v['draw']]=v
    need(sorted(data)==list(range(N)),'draw coverage')
    return data


def run(paths,root=qt.STRICT):
    data=source_rows(paths)
    # If there is no split and strict accepted all incumbents, widening the
    # gate cannot change the winner: it already maximizes the larger domain
    # with the earliest tie index. The argument repeats at each new state.
    ids=[i for i in range(N) if data[i]['split'] or data[i]['strict']['rejected']]
    library=qt.solvers(root)
    records=[]
    witness=None
    clocks=np.zeros(3)
    with qt.limits(POWER,TARGET):
        arrays,_,_=qt.inputs()
        for j in ids:
            rec,example=recompute(j,arrays,library,data[j],clocks)
            if example is not None and witness is None:
                witness=example
            records.append(rec)
    need(witness is not None,'clear subnormal example')
    return dict(records=records,witness=witness,solves=len(ids)*CYCLES,cost=clocks.tolist())


def artifacts(data,strict):
    computed={q['draw']:q for q in data['records']}
    expected=[i for i,s in enumerate(strict) if s['split'] or s['rejected']]
    need(sorted(computed)==expected and len(expected)==len(data['records']),'replay IDs')
    full=[]
    audit=[]
    for i,s in enumerate(strict):
        current=computed.get(i,s)
        out=dict(draw=i,initial=s['initial'],replayed=int(i in computed))
        out.update({k:current[k] for k in SELECTED})
        full.append(out)
        if i in computed:
            audit.append(dict(draw=i,**{k:current[k] for k in DIAGNOSTICS}))
    files={'rescaled.csv':csv_text(full),'rescaled-audit.csv':csv_text(audit),
           'underflow.json':dump(data['witness'])}
    return full,files


def audit(raw,full,review):
    ids=[i for i,r in enumerate(raw) if r['split'] or r['rejected']]
    need(ids==[r['draw'] for r in review]==[r['draw'] for r in full if r['replayed']], 'replayed draws')
    need(len(raw)==len(full)==N and ids, 'full sample')
    for i,(x,y) in enumerate(zip(raw,full,strict=True)):
        need(x['draw']==y['draw']==i and x['initial']==y['initial'],'common input')
        if not y['replayed']:
            need(not x['rejected'] and not x['split'] and all(x[k]==y[k] for k in SELECTED),
                 'unchanged incumbent and shared path')
    peaks={k:max(float(r[k]) for r in review) for k in DIAGNOSTICS[-5:]}
    need(max(peaks.values())<=1.e-7,'repeat checks')
    counts={k:int(sum(r[k] for r in review)) for k in DIAGNOSTICS[:6]}
    return dict(replayed=len(ids),identical=N-len(ids),additional_cycles=len(ids)*CYCLES,
                extra_proposals=len(ids)*CYCLES*PROPOSALS,peaks=peaks,events=counts,
                changed_vs_strict=sum(int(r['split_strict']!=0) for r in review),
                changed_vs_domain=sum(int(r['split_domain']!=0) for r in review))


def check_signal(w,arrays):
    j=w['draw']
    h,g,r=(a[j]for a in arrays[:3])
    phase=np.exp(1j*np.asarray(w['angles']))
    W=unpack(w['beam'])
    H=h[K:]+r@np.diag(phase)@g
    qt.physical(H,h[:K],W)
    user=w['user']-1
    y=H[user]@W
    s=y[user]
    D=1.+sum(abs(np.delete(y,user))**2)
    a=s/D
    test=2*(((a/abs(a)).conjugate())*s).real-abs(a)*D
    logb=float(2.*np.log10(abs(s))-np.log10(D))
    need(w['original']==0. and test>0. and logb<-326.
         and abs(logb-w['log10_b'])<1.e-6 and abs(test/w['rescaled']-1.)<1.e-6, 'underflow replay')
    return logb


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('inputs',type=Path,nargs='+')
    cli.add_argument('--output',type=Path,required=True)
    args=cli.parse_args()
    t=perf_counter()
    q=run(args.inputs)
    with args.output.open('x',encoding='utf8',newline='') as f:
        json.dump(q,f,allow_nan=False)
    print(len(q['records']),'full path replays',perf_counter()-t,'s')
