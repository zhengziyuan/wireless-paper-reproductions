"""Reallocate transmission at fixed RIS phases to equalize statistical HU SINR."""
import json, argparse, csv
from solve import (np,ROOT,Path,P,TAU,complex_state,pack,draws,channel_law,fields,score_sample,
                   verify_solution,need)
from uplink import Active,slopes,targets,inverse_power
from check import check_design

def allocate(C,k,gate):
    u=16-k
    start=Active(C,k,TAU,P,gate).solve(np.ones(u)/u,grad=False)
    y=np.log(start['prices'])
    # The last equation fixes total power. Other equations pin the k
    # ordinary links and equalize the last u received power fractions.
    def f(v):
        p=np.exp(v)
        V,G,lam,_=slopes(C,p)
        l=np.log(lam*p)
        a=np.r_[l[:k]-np.log(TAU/(1+TAU)),l[k:-1]-l[-1],np.log(p.sum()/P)]
        J=np.eye(16)-G*p[None,:]/(1.+G@p)[:,None]
        D=np.vstack((J[:k],J[k:-1]-J[-1],p/p.sum()))
        return a,D,V,G,p,J
    for it in range(50):
        a,D,V,G,p,J=f(y)
        norm=max(abs(a))
        if norm<1.e-12:break
        step=np.linalg.solve(D,-a)
        for i in range(25):
            trial=y+step*2.**(-i)
            if max(abs(f(trial)[0]))<norm:
                y=trial
                break
        else:raise ValueError('line search')
    need(norm<1.e-11,'equalization')
    down=inverse_power(G,p)
    W=V*np.sqrt(down)
    r=targets(G.T,down)
    need(max(abs(r[:k]-TAU))<1.e-8 and min(r[k:])>0. and np.ptp(r[k:])<1.e-7,'achieved ratios')
    # A positive price vector of sum > P and positive dual slacks
    # excludes the slightly higher trial target, at these fixed phases.
    lo=min(r[k:])
    increment=1.e-6*min(1.,lo)
    high=lo+increment
    frac=lo/(1.+lo)
    logchange=np.log(high/(1.+high)/frac)
    for shrink in (1.e-2,1.e-3,1.e-4,1.e-5,1.e-6):
        dy=np.linalg.solve(J,np.r_[np.full(k,-shrink),np.full(u,.45)]*logchange)
        price=p*np.exp(dy)
        limit=np.r_[np.full(k,TAU),np.full(u,high)]
        S=np.eye(16)+np.einsum('i,ijk->jk',price,C)
        margin=float(np.linalg.eigvalsh(S-((1+1/limit)*price)[:,None,None]*C).min())
        if margin>0. and price.sum()>P+1.e-10:break
    need(margin>0 and price.sum()>P+1.e-10,'fixed-phase upper bound')
    cert=dict(upper=high,prices=price.tolist(),slack=margin,iterations=it)
    return W,r,cert

def evaluate(q,extra):
    u=q['U'];k=16-u
    z=channel_law(q['model'],u,q['db'])
    samp=draws(z,u)
    output={}
    for key,b in [*q['designs'].items(),('Extra',extra)]:
        direct=key=='NoRIS'
        x=z if not direct else dict(z,ground_mean=z['ground_mean']*0,ground_variance=z['ground_variance']*0)
        phase=complex_state(b['phase'])
        C=fields(x,phase)
        W,r,cert=allocate(C,k,q['gate'])
        h=x['direct_mean']+(x['ground_mean']*phase)@x['matrix_mean']
        h=h/np.linalg.norm(h,axis=1,keepdims=True)
        overlap=np.mean(abs(h@h.conj().T)[np.triu_indices(u,1)]**2)
        d=dict(W=pack(W),phase=b['phase'],sinr=r.tolist(),score=float(np.log2(1+r[k:]).sum()),
               certificate=cert,overlap=float(overlap))
        d['power_check']=verify_solution(z,u,key,d)
        d['mc']=score_sample(samp,key,phase,W,k,TAU)
        logs=dict(power_error=float(abs(np.vdot(W,W).real-P)),protection_margin=float(min(r[:k])-TAU))
        err=dict.fromkeys(('score','ratios','samples','mean','se','users','outage'),0.)
        check_design(z,samp,k,key,d,logs,err)
        d['check']=err
        output[key]=d
    return dict(model=q['model'],case=q['case'],U=u,db=q['db'],designs=output)

def run(folder=ROOT/'results',extra=ROOT/'extra.json'):
    records=[]
    for v in json.loads(extra.read_bytes())['rows']:
        if v['U']==1:continue
        q=json.loads((folder/("{model}{case:02}.json".format(**v))).read_bytes())
        need(q['case']==v['case'] and q['model']==v['model'],'configuration')
        records.append(evaluate(q,v['design']))
    return dict(rows=records)

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--results',default=ROOT/'results',type=Path)
    cli.add_argument('--extra',default=ROOT/'extra.json',type=Path)
    cli.add_argument('--out',type=Path,required=True)
    a=cli.parse_args()
    out=run(a.results,a.extra)
    with a.out.open('x',encoding='utf8')as f:json.dump(out,f,allow_nan=False,separators=(',',':'))
