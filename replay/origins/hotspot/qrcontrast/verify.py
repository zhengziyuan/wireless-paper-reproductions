"""Offline ledger, physical and numerical checks independent of the optimizers."""
import argparse
import json
import math
from pathlib import Path
import numpy as np

from selection import (HERE, PREVIOUS, qt, need, NAMES, U, K, N, CYCLES, PROPOSALS,
                       compare, unpack, POWER, TARGET, LN2)
import decision
import rescale
from results import (read, rows, number_rows, from_old, summarize, old_replay, EPS,
                     BUDGETS, POOLS)


def close(a,b,atol=1.e-9,rtol=1.e-10):
    if isinstance(a,dict):
        need(set(a)==set(b),'dictionary fields')
        for k in a:
            close(a[k],b[k],atol,rtol)
    elif isinstance(a,list):
        for x,y in zip(a,b,strict=True):
            close(x,y,atol,rtol)
    elif isinstance(a,str):
        need(a==b,'strings')
    elif isinstance(a,bool):
        need(str(a)==str(b),'boolean')
    else:
        need(math.isclose(float(a),float(b),abs_tol=atol,rel_tol=rtol),f'numbers {a} {b}')


def tiny_terms():
    # Both strict tests must see the same positive, zero and signed terms.
    b = np.array([[2.**-60,1.],[.5,.25],[0.,1.5],[-.25,3.],[-1.,80.],[-2.,100.]])
    idx,score,strict,shifted,domain = compare(b)
    need(strict.tolist()==[True,True,False,False,False,False], 'strict sign')
    need(shifted.tolist()==[False,True,False,False,False,False], 'shifted sign')
    need(domain.tolist()==[True]*4+[False]*2 and idx==(0,3), 'log boundary')
    need(abs(score[3]-np.log2(3.))<1.e-12 and score[4]==-np.inf, 'negative contribution')
    z = np.array([[0.,1.],[0.,2.]])
    need(compare(z)[0]==(0,1), 'zero stream retains the incumbent under the strict rule')


def direct_channels(h,g,r,angle,W):
    A = np.vstack([h[K:]+r@np.diag(np.exp(1j*np.asarray(angle)))@g,h[:K]])
    Y = A@W
    signal = Y.diagonal().copy()
    np.fill_diagonal(Y,0.)
    D = 1.+(abs(Y)**2).sum(axis=1)
    sinr = abs(signal)**2/D
    need(min(sinr[U:])>=TARGET-1.e-7 and abs((abs(W)**2).sum()-POWER)<1.e-7,
         'downlink constraints')
    return A,signal[:U],D[:U],np.log1p(sinr[:U])/LN2


def active_error(A,W,rec,s,D):
    price = np.asarray(rec['multipliers'])
    before = unpack(rec['auxiliary'])
    need(price.shape==(17,) and min(price)>0., 'price vector')
    minor = 2.*(before.conj()*s).real-abs(before)**2*D
    close(np.log1p(minor).sum()/LN2,rec['active_objective'],1.e-7)
    weights = np.r_[price[:U]*abs(before)**2,price[U:16]]
    S = A.conj().T@(weights[:,None]*A)+price[-1]*np.eye(16)
    self_term = np.r_[weights[:U],weights[U:]*(1.+1./TARGET)]
    G = S@W-A.conj().T*(self_term*np.diag(A@W))
    G[:,:U] -= A[:U].conj().T*(price[:U]*before)
    return float(np.linalg.norm(G))


def cone_error(h,g,r,W,a,rec):
    L = unpack(rec['factor'])
    X = L@L.conj().T
    need(X.shape==(26,26),'lifted state')
    F = np.zeros_like(X)
    obj = 0.
    for i in range(U):
        z = np.vstack([r[i,:,None]*g,h[K+i]])@W
        d = z[:,i].copy()
        z[:,i]=0.
        C = -abs(a[i])**2*(z@z.conj().T)
        C[:-1,-1] += a[i].conj()*d[:-1]
        C[-1,:-1] += a[i]*d[:-1].conj()
        b = 2.*(a[i].conj()*d[-1]).real-abs(a[i])**2+np.vdot(C,X).real
        need(b>-1.,'SDP domain')
        obj += np.log1p(b)/LN2
        F += C/((1.+b)*LN2)
    S = np.diag(rec['diagonal'])-F
    return float(max(abs(X.diagonal()-1.).max(), -np.linalg.eigvalsh(S).min(),
                     abs(obj-rec['passive_objective']), abs(np.vdot(S,X).real-rec['passive_gap'])))


def states(folder,summ,tables):
    with qt.limits(POWER,TARGET):
        (h,g,r,t,_),_,_ = qt.inputs()
    count = 0
    peak = np.zeros(5)
    for draw in summ['witness_ids']:
        q = read(folder/f'witness-{draw:04}.json')
        need(q['draw']==draw, 'witness draw')
        channel = (h[draw],g[draw],r[draw])
        close(np.array(q['start']).tolist(),t[draw].tolist(),1.e-10)
        _,_,_,start = direct_channels(*channel,q['start'],unpack(q['initial']))
        ref = tables['strict'][draw]
        close(start.sum(),ref['initial'],1.e-8)
        cycles = sorted({1,*BUDGETS,int(ref['split']),int(ref['first_weak'])}-{0})
        for m,key in enumerate(NAMES):
            path = q['steps'][key]
            need([p['cycle'] for p in path]==cycles,'witness steps')
            for p in path:
                n = p['cycle']
                W = unpack(p['beam'])
                need(p['active_gap']<=EPS and p['passive_gap']<=EPS, 'recorded gaps')
                A,s,D,u = direct_channels(*channel,p['prior'],W)
                close(u.sum(),p['active'],EPS)
                a = s/D
                active = active_error(A,W,p,s,D)
                passive = cone_error(*channel,W,a,p)
                count += 1
                for j,angle in enumerate([p['prior'], *p['angles']]):
                    _,v,den,rate = direct_channels(*channel,angle,W)
                    b = 2*(a.conj()*v).real-abs(a)**2*den
                    raw = np.array(p['b'][j])
                    relative = np.max(abs(b-raw)/np.maximum(1.e-280,abs(raw)))
                    need(min(b)>-1. and (min(b)>0)==(min(raw)>0), 'recomputed sign')
                    value = np.log1p(b).sum()/LN2
                    e = 0.
                    if j:
                        choice = p['choices'][j-1]
                        need(0<=choice<=PROPOSALS, 'proposal index')
                        if choice==0:
                            need(max(abs(np.exp(1j*np.array(angle))-np.exp(1j*np.array(p['prior']))))<1.e-8,
                                 'incumbent retained')
                        if j==1 and choice>0:
                            need(min(b)>0., 'accepted strict choice')
                        if j==2:
                            need(value>=u.sum()-EPS, 'incumbent bound')
                        e = np.max(abs(rate-p['users'][j-1]))
                        if m==j-1 and n in BUDGETS:
                            this = tables[key][draw]
                            close(rate.sum(),this[f'rate{n}'],EPS)
                            close(choice,this[f'chosen{n}'])
                    peak = np.maximum(peak,[relative,abs(value-p['scores'][j]),active,passive,e])
                    need(value<=rate.sum()+EPS, 'QT lower bound')
    need(peak[0]<1.e-4 and peak[1:].max()<1.e-5, 'state diagnostics')
    return dict(states=count,relative_b=float(peak[0]),surrogate=float(peak[1]),
                active=float(peak[2]),passive=float(peak[3]),individual=float(peak[4]))


def check(folder=HERE):
    tiny_terms()
    tables = {**from_old(), **{k:number_rows(folder/f'{k}.csv') for k in NAMES}}
    tables['scaled'] = number_rows(folder/'rescaled.csv')
    summary,pairs,picks,service = summarize(tables,number_rows(folder/'rescaled-audit.csv'))
    close(summary,read(folder/'statistics.json'))
    close(pairs,rows(folder/'paired.csv'))
    close(picks,rows(folder/'portfolio.csv'))
    close(service,read(folder/'portfolio.json'))
    old = rows(folder/'precedent.csv')
    close(old_replay(),old,1.e-11)
    # Absolute tolerances alone cannot detect the loss of a very small sign.
    for w in old:
        need((float(w['min_b'])>0)==(w['strict']=='True'), 'archived sign')
    traj=rows(folder/'trajectory.csv')
    for k in NAMES:
        path=[v for v in traj if v['method']==k]
        need([int(v['step']) for v in path]==list(range(1,CYCLES+1)),'trajectory')
        for cycle in BUDGETS:
            close(summary['methods'][f'{k}{cycle}']['mean'],path[cycle-1]['rate'],1.e-8)
        for name in ('rejected','different','held','empty','invalid','rounded_rejections','rounded_incumbent','drop'):
            close(sum(int(v[name]) for v in path), summary['stats'][k]['counts'][name])
    # Scalar portfolio replay with exact tie order and intact vectors.
    for j,r in enumerate(picks):
        score = {k:pairs[j][k+'100'] for k in tables}
        score.update(AO=pairs[j]['AO100'],Joint=pairs[j]['Joint600'])
        for key,pool in POOLS.items():
            winner=max(pool,key=score.__getitem__)
            need(winner==r[key+'_choice'] and r[key+'_rate']==score[winner], 'portfolio order')
        values=[r[f'u{i}'] for i in range(1,U+1)]
        need(abs(math.fsum(values)-r['complete_rate'])<3.51e-9 and
             sum(a<EPS for a in values)==r['complete_silent'], 'served vector')
    q = read(folder/'decision.json')
    decision.check(q)
    j = q['draw']
    p = q['state']
    need(tables['strict'][j]['split']==q['cycle'], 'same split')
    with qt.limits(POWER,TARGET):
        arr,_,_ = qt.inputs()
    channels = [x[j] for x in arr[:3]]
    W = unpack(p['beam'])
    A,s,D,u = direct_channels(*channels,p['prior'],W)
    a = s/D
    need(active_error(A,W,p,s,D)<1.e-5 and cone_error(*channels,W,a,p)<1.e-5,'example certificates')
    for i,angle in enumerate(p['angles']):
        _,v,den,rate = direct_channels(*channels,angle,W)
        b = 2.*(a.conj()*v).real-abs(a)**2*den
        close(b.tolist(),p['b'][i+1],1.e-7)
        close(rate.sum(),q['physical'][i],1.e-7)
        need((min(b)>0.)==(i==0), 'opposing signs')
    log_min = rescale.check_signal(read(folder/'underflow.json'),arr)
    return dict(draws=N,archive=len(old),decision_draw=j,underflow_log10=log_min,
                **states(folder,summary,tables))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--folder',type=Path,default=HERE)
    print(json.dumps(check(cli.parse_args().folder),indent=2))
