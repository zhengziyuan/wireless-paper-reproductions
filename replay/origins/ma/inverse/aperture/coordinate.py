"""Construct a single feasible array by updating one regularized inverse."""
import json
import argparse
from pathlib import Path
from prediction import HERE,Region,N,M,D,DIST,EXTRA,np,require
from frame import (Centered,MA,LEVELS,POWER,Geometry,region,mobile,
                   FastRate,SEARCH,CHECK,RESCORE,sum_rate)

CYCLES=6


def value(response,idx,k,beta,reg):
    rows=response[idx]
    Q=np.linalg.inv(k*(rows.conj().T@rows)+reg*np.eye(M))
    return float(np.log2(1.+beta*(D+1./Q.diagonal().real-reg)).sum())


def trial_values(response,idx,k,beta,reg):
    """Score every possible additional position from a single M x M inverse."""
    other=response[idx]
    Q=np.linalg.inv(k*(other.conj().T@other)+reg*np.eye(M))
    rank=response@Q
    denominator=1.+k*np.sum(rank*response.conj(),axis=1).real
    diag=Q.diagonal().real-k*abs(rank)**2/denominator[:,None]
    require(np.min(diag)>0.,'positive inverse diagonal')
    return np.log2(1.+beta*(D+1./diag-reg)).sum(axis=1)


def valid(points,used):
    if not used:
        return np.ones(len(points),bool)
    offset=points[:,None,:]-points[used][None,:,:]
    return np.min(np.sum(offset**2,axis=2),axis=1)>=DIST**2-1.e-12


def construct(ap,k,beta,reg=D+EXTRA,cycles=CYCLES):
    """Greedy addition then cyclic exchanges on a 1/6 wavelength grid."""
    rows,pts=ap.responses,ap.aperture
    positions=[]
    trace=[]
    count=0
    solves=0
    for j in range(N):
        ok=valid(pts,positions)
        scores=trial_values(rows,positions,k,beta,reg)
        solves+=1
        count+=int(ok.sum())
        best=max(scores[ok])
        # At the first step all locations are tied. Use row-major order
        # on numerical ties to make the choice independent of BLAS noise.
        chosen=int(np.flatnonzero(ok&(scores>=best-1.e-10))[0])
        positions.append(chosen)
        trace.append(float(scores[chosen]))
    indices=positions.copy()
    moves=0
    require(1<=cycles<=64,'exchange limit')
    for turn in range(cycles):
        changed=0
        for j in range(N):
            others=positions[:j]+positions[j+1:]
            ok=valid(pts,others)
            scores=trial_values(rows,others,k,beta,reg)
            solves+=1
            count+=int(ok.sum())
            best=max(scores[ok])
            old=positions[j]
            require(bool(ok[old]),'eligible incumbent')
            if best>scores[old]+1.e-9:
                positions[j]=int(np.flatnonzero(ok&(scores>=best-1.e-10))[0])
                changed+=1
                moves+=1
            trace.append(float(scores[positions[j]]))
        if not changed:
            break
    score=value(rows,positions,k,beta,reg)
    require(abs(score-trace[-1])<5.e-9 and min(np.diff(trace[N-1:]))>=-5.e-9,'scores')
    return pts[positions].copy(),dict(greedy=indices,selected=positions,history=trace,
            inverses=solves,candidates=count,moves=moves,stable=changed==0,cycles=turn+1)


def optimize(ap,b,db,extra=EXTRA,cycles=CYCLES):
    k=10.**(db/10.)
    beta=b*POWER/((1.+k)*M)
    ref=ap.solve(k,POWER,b,extra=extra)
    start,info=construct(ap,k,beta,D+extra,cycles)
    geo=Geometry(N,region(N,2.))
    args=(N,ap.u,b,k,POWER)
    physical=FastRate(*args,SEARCH)
    raw=sum_rate(start,ap.u,b,k,POWER,order=RESCORE)
    t,log=mobile(Centered(physical,start,k),geo,start)
    exact=sum_rate(t,ap.u,b,k,POWER,order=RESCORE)
    fine,grad=FastRate(*args,CHECK,step=.051)(t)
    margin,r,c=geo.residuals(t.ravel(),grad)
    require(margin>=-2.e-9 and abs(exact-fine)<1.e-7 and exact>=raw-1.e-7
            and exact<=ref['upper']+1.e-7,'physical and predictor checks')
    return dict(db=db,bound=ref,initial=info,raw=raw,rate=exact,position=t.tolist(),
                log=log,margin=margin,residual=max(r,c),difference=fine-exact)


def study(bank,layout,levels=LEVELS,extra=EXTRA):
    u=np.array(bank['folded'][layout][:M])
    b=np.array(bank['gain'][layout][:M])
    ap=Region(u)
    return dict(layout=layout,extra=extra,levels=[optimize(ap,b,db,extra)for db in levels])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    parser.add_argument('--first',type=int,default=0)
    parser.add_argument('--stop',type=int,default=100)
    args=parser.parse_args()
    require(0<=args.first<args.stop<=100,'layout range')
    bank=json.loads((MA/'inputs/geometry.json').read_bytes())
    args.folder.mkdir(exist_ok=True,parents=True)
    for i in range(args.first,args.stop):
        record=study(bank,i)
        path=args.folder/f'layout-{i:02d}.json'
        with path.open('x',encoding='utf8')as f:
            json.dump(record,f,separators=(',',':'),allow_nan=False)
        print(path)
