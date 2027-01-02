"""Derive the case 13 admission decision and a physical downlink.

Use --draws 1000 and a single BLAS thread for the full Figure 4b point.
The default checks four channels. No recorded scores or beams enter.
"""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from shared_model import P,HIGH,config,model,fields,bracket,audit
from channel import combine,need
from instant_solver import limits,evaluate,downlink
from transfer import parameters,generate
from joint import joint


def moments(u):
    z=model(config(20,u))
    j=np.arange(1,17)
    w=(np.cos(.41*j)+1j*np.sin(.91*j))
    w/=np.linalg.norm(w)
    phase=np.exp(1j*np.arange(25)*.37)
    C=fields(z,phase)
    k=16-u
    h=z['direct_mean']@w
    a=z['matrix_mean']@w
    r=z['ground_mean']*phase
    vh=z['direct_variance']@(abs(w)**2)
    va=z['matrix_variance']@(abs(w)**2)
    vr=z['ground_variance']
    mean=abs(h+r@a)**2
    terms=np.stack((mean,vh,(abs(r)**2)@va,vr@(abs(a)**2),vr@va),axis=1)
    actual=(w.conj()@(C[k:]@w).T).real
    err=np.max(abs(actual-terms.sum(axis=1)))
    need(err<1.e-10,'four uncorrelated residual powers')
    bounds=[]
    for power in (P,None):
        q=bracket(C[:k],power)
        a,b=audit(C[:k],q)
        need(a>0. and b>0. and (q['lower']>HIGH or q['upper']<HIGH),'admission')
        bounds.append(dict(watts=power,lower=q['lower'],upper=q['upper'],db=10*np.log10(q['lower']),
                     admitted=q['lower']>HIGH,primal_gap=a,minimum_eigenvalue=b))
    return dict(users=u,terms=terms[0].tolist(),actual=actual[0],max_error=err,intervals=bounds)


def sensitivity(H,G,B,angles,base):
    n,u,m=B.shape
    s=np.ones((n,u))/u
    t=angles
    v=np.linspace(-1.,1.,u)
    v/=np.linalg.norm(v)
    a=np.cos(np.arange(m))
    a/=np.linalg.norm(a)
    state=evaluate(H,G,B,t,s,base)
    directions=[]
    for dx,dy in ((v,a*0.),(v*0.,a),(v,a)):
        theory=state['gs']@dx+state['gp']@dy
        estimates=[]
        for h in (1.e-4,2.e-5):
            d=[evaluate(H,G,B,t+e*dy,s+e*dx,base)['rate']for e in (-h,h)]
            fd=(d[1]-d[0])/(2.*h)
            estimates.append(dict(step=h,draw0=float(fd[0]),worst=float(max(abs(fd-theory)))))
        need(estimates[-1]['worst']<5.e-6,'constrained derivative')
        directions.append(dict(draw0=float(theory[0]),tests=estimates))
    W,rates,margin,power=downlink(combine(H,G,B,t),state,16-u)
    need(max(abs(state['p'].sum(1)-power))<1.e-7,'sum power identity')
    return dict(rate0=float(rates[0].sum()),directions=directions)


def fresh(draws):
    cfg=parameters('4b',6)
    with limits(P,HIGH):
        batch,ids,_=generate(cfg,draws)
        need(np.array_equal(ids,np.arange(draws)),'protected-only test')
        H,G,B,angles,base=batch
        derivative=sensitivity(*(a[:4]for a in batch))
        q=joint(*batch,iterations=600)
        D=H.copy()
        D[:,10:]+=np.einsum('bim,bm,bmj->bij',B,np.exp(1j*q['theta']),G)
        T=abs(D@q['W'])**2
        signal=np.diagonal(T,axis1=1,axis2=2).copy()
        T[:,range(16),range(16)]=0.
        sinr=signal/(1.+T.sum(axis=2))
        actual=np.log2(1.+sinr[:,10:])
        power=(abs(q['W'])**2).sum(axis=(1,2))
        mismatch=max(np.max(abs(actual-q['rates'])),np.max(abs(q['prices'].sum(1)-power)))
        need(abs(power-P).max()<1.e-7 and sinr[:,:10].min()>=HIGH-1.e-8 and mismatch<1.e-7,
             'direct signal, interference, noise and power')
        r=actual.sum(1)
        return dict(draws=draws,derivative=derivative,rate0=float(r[0]),users0=actual[0].tolist(),
                    margin=float(sinr[:,:10].min()-HIGH),power0=float(power[0]),
                    average=float(r.mean()),se=float(r.std(ddof=1)/np.sqrt(draws)),
                    stopped=int(sum(q['stopped'])),max_error=float(mismatch))


def compute(draws=4):
    need(4<=draws<=1000,'draws')
    return dict(case13=moments(1),six=moments(6),instant=fresh(draws))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--draws',type=int,default=4)
    args=parser.parse_args()
    print(json.dumps(compute(args.draws),indent=2,allow_nan=False))
