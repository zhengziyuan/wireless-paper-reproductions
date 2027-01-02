"""Verify single-stream downlinks and dual witnesses, without running a search."""
from pathlib import Path
import argparse,csv,json
import numpy as np
from envelope import (adj,array,P,need,herm,CASES,setup,HERE,fields,review)


def inertia(M,nneg):
    """Hermitian congruence by diagonal row scaling preserves inertia."""
    H=herm(M)
    for j in range(3):
        norms=np.max(np.abs(H),axis=1)
        need(min(norms)>0. and np.isfinite(norms).all(),'nonzero rows')
        d=1./np.sqrt(norms)
        H=d[:,None]*H*d[None,:]
    spec=np.linalg.eigvalsh(herm(H))
    need(np.isfinite(spec).all(),'finite spectrum')
    margin=min(spec[nneg],-spec[nneg-1]if nneg else np.inf)/max(abs(spec))
    need(margin>1.e-14,('inertia',nneg,margin,spec[:3]))
    return float(margin)


def downlink(z,tau,witness):
    W=array(witness['lower_W'])
    phi=array(witness['phase'])
    need(W.shape==(16,16) and phi.shape==(25,) and
         np.max(abs(abs(phi)-1.))<1.e-12,'physical controls')
    rx=fields(z,phi)
    p=float(np.vdot(W,W).real)
    need(0.<p<P,'total power')
    G=(adj(W)@rx@W).diagonal(axis1=1,axis2=2).real
    useful=G.diagonal().copy()
    G=G.copy()
    np.fill_diagonal(G,0.)
    sinr=useful/(1.+G.sum(axis=1))
    need(min(sinr[:-1])>tau and sinr[-1]>0.,'protected and hotspot SINR')
    return float(np.log2(1.+sinr[-1])),p,float(min(sinr[:-1]))


def check(w):
    """The lower endpoint uses actual beams. The upper covers every phase."""
    v=w['design']
    case,ris=v['case'],v['ris']
    z,tau,C,D,A=setup(case,ris)
    m,n=len(C),len(A)
    low,p,g=downlink(z,tau,v)
    first=review(v)
    need(abs(low-first['lower'])<1.e-9,'two downlink calculations')
    trial=w['threshold']
    slack=tau-2.e-8
    price_count=0
    conditional=0
    worst=1.
    min_schur=1.
    R=None
    chain=w['chain']
    need(0.<trial and len(chain)>0 and (ris or len(chain)==1),'price chain')
    for row in chain:
        y=np.array(row['prices'])
        L=P+2.e-7-sum(y)
        need(y.shape==(m,)and min(y)>0. and L>0.,'positive dual coefficients')
        S=herm(np.eye(16)+np.einsum('i,ijk->jk',y,C))
        B=S+L*D
        if not ris:B=B+L*adj(A)@A
        tests=row['tests']
        need(len(tests)==(m if price_count else 0),'one test per receiver')
        for i in range(m):
            H=herm(B-(1.+1./slack)*y[i]*C[i])
            mu,s=tests[i] if tests else (0.,0.)
            if mu==s==0.:
                worst=min(worst,inertia(H,0))
            else:
                need(mu>=0. and R is not None and ris,'conditional phase test')
                worst=min(worst,inertia(H,1))
                # Schur complements give F_i - mu U_prev + s I
                # minus (1-mu+n s)e0 e0^H in the lower-right block.
                E=s*np.eye(n)
                E[0,0]-=1.-mu+n*s
                X=np.sqrt(L)*A
                Y=np.sqrt(mu*prev_L)*A
                O=np.zeros_like(H)
                K=np.block([[H,O,adj(X)],[O,R,adj(Y)],[X,Y,E]])
                worst=min(worst,inertia(K,1))
                conditional+=1
        price_count+=1
        if price_count<len(chain):
            R=herm(trial*S-L*D)
            min_schur=min(min_schur,inertia(R,0))
            prev_L=L
    d=np.asarray(w['diagonal'])
    cap=w['cap']
    need(d.shape==(n,)and min(d)>0. and sum(d)<1.-1.e-10 and cap>0.,'phase majorant')
    R=herm(cap*S-L*D)
    min_schur=min(min_schur,inertia(R,0))
    X=np.sqrt(L)*A
    phase_margin=inertia(np.block([[R,adj(X)],[X,np.diag(d)]]),0)
    upper=float(np.log2(1.+max(cap,trial)))
    need(low<=upper<=first['upper']+1.e-8,'rate enclosure')
    return dict(case=case,ris=int(ris),target=tau,power_W=p,min_protected=g,
                lower=low,unconditional=first['upper'],upper=upper,gap=upper-low,
                depth=price_count,conditional=conditional,price_margin=worst,
                schur_margin=min_schur,phase_margin=phase_margin,trace_margin=float(1.-sum(d)))


def slug(i,ris):
    return ('ris' if ris else 'direct')+'-'+str(i)+'.json'


def load(folder):
    rows=[]
    for i in CASES:
        for ris in (False,True):
            item=json.loads((folder/slug(i,ris)).read_bytes())
            need(item['design']['case']==i and item['design']['ris'] is ris,'filename')
            rows.append(check(item))
    return rows


def verify(folder):
    rows=load(folder)
    with (folder/'bounds.csv').open(encoding='utf8')as f:
        old=list(csv.DictReader(f))
    need(len(old)==len(rows),'row count')
    for a,b in zip(rows,old,strict=True):
        need(a.keys()==b.keys(),'certificate fields')
        for key in a:
            if key.endswith('_margin'):
                need(a[key]>0. and float(b[key])>0.,'strict test')
            else:need(abs(a[key]-float(b[key]))<1.e-8,key)
    return rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder',type=Path,default=HERE/'bounds')
    for row in verify(parser.parse_args().folder):
        print(row['case'],row['ris'],row['lower'],row['upper'],row['conditional'])
