"""Three slow criteria on the same start, with equal fast ZF powers."""
import argparse
import json
import sys
import time
from pathlib import Path
import numpy as np
from scipy.special import hyp1f1

HERE=Path(__file__).resolve().parent
MA=HERE.parent
sys.path[:0]=[str(HERE),str(MA)]
from channels import require,load_bank,population,channel,lattice
from archive import region
from contacts import final_selection
from accelerate import Criterion,Geometry,refine
from rician import MeanBound
from projector import sum_rate
from rate_gradient import Rate

N,M=6,5
POWER=1.
LEVELS=tuple(range(-20,31,5))
TAGS=('fixed','original','repeat','inverse','rate')
ORDERS=(48,72)
WORK=24


def setting(db):
    require(db in LEVELS,'Figure 7 factor')
    return 'p-100-30' if db==20 else 'k-6-'+str(db+20)


def baseline(db,root=MA):
    key=setting(db)
    record=json.loads((root/'refined'/(key+'.json')).read_bytes())
    p=record['setup']
    require((p['n'],p['m'],p['power'],p['aperture'])==(N,M,POWER,2.) and
            abs(10*np.log10(p['kappa'])-db)<1.e-9,'same physical conditions')
    a=np.array(record['ZF']['positions'])
    for j,row in final_selection(root).get((key,'ZF'),{}).items():
        a[j]=row['variable']
    require(a.shape==(50,N,2),'50 layouts')
    return a,p['kappa']


def mobile(f,geometry,start):
    t,log=refine(f,geometry,start)
    x,g=f(t.ravel())
    slack,residual,comp=geometry.residuals(t.ravel(),g)
    log.update(final=x,margin=slack,worst=max(residual,comp))
    require(slack>=-2.e-9 and np.isfinite(residual),'chosen design')
    return t,log


def bounds(t,u,b,k):
    a=np.exp(2j*np.pi*(t@u.T))
    _,s,VH=np.linalg.svd(a*np.sqrt(k),full_matrices=False)
    delta=s*s
    weights=abs(VH.T)**2
    beta=POWER*b/(M*(1.+k))
    B0=weights@(1./(1.+delta/N))/(N-M)
    B1=weights@hyp1f1(1.,float(N),-delta)/(N-M)
    L0=float(np.log2(1.+beta/B0).sum())
    L1=float(np.log2(1.+beta/B1).sum())
    L2=MeanBound(N,u,b,k,POWER)(t.ravel())[0]
    U=float(np.log2(1.+beta*(N-M+1+N*k)).sum())
    return L0,L1,L2,U


def empirical(t,u,b,k,samples):
    h=channel(t[None],u[None],b[None],samples[None],k)[0]
    # With H=QR the squared norm of precoder column i before
    # normalization is the squared norm of row i in R^{-1}.
    _,R=np.linalg.qr(h)
    cost=np.sum(abs(np.linalg.inv(R))**2,axis=2)
    return np.log2(1.+POWER/(M*cost)).sum(axis=1)


def compute(bank,db,index,order=WORK,root=MA):
    source,k=baseline(db,root)
    require(0<=index<50,'layout')
    u,b,raw=population(bank,N,M,[index])
    u,b,raw=u[0],b[0],raw[0]
    incoming=source[index]
    geo=Geometry(N,region(N,2.))
    base=Criterion('ZF',N,u,b,k,POWER)
    exact=MeanBound(N,u,b,k,POWER)
    direct=Rate(N,u,b,k,POWER,order)
    trials={'fixed':(lattice(N,.5),{}),'original':(incoming,{})}
    for tag,fn in zip(TAGS[2:],(base,exact,direct),strict=True):
        trials[tag]=mobile(fn,geo,incoming)
    fresh=population(bank,N,M,[index],fresh=1000)[2][0]
    record={}
    for tag,(t,log) in trials.items():
        a,c,d,h=bounds(t,u,b,k)
        low,high=[sum_rate(t,u,b,k,POWER,order=p)for p in ORDERS]
        stored=empirical(t,u,b,k,raw)
        samples=empirical(t,u,b,k,fresh)
        require(max(a-c,c-d,d-high,high-h)<1.e-7,'ordered downlink bounds')
        require(abs(low-high)<1.e-6,'physical rate quadrature check')
        require(abs(base(t.ravel())[0]-a)<1.e-7,'original formula')
        score=dict(L0=a,L1=c,mean_bound=d,upper=h,rate=high,order_change=low-high,
                   legacy=float(stored.mean()),mc=float(samples.mean()),
                   mc_se=float(samples.std(ddof=1)/np.sqrt(len(samples))))
        record[tag]=dict(position=t.tolist(),log=log,**score)
    return dict(db=db,layout=index,key=setting(db),order=order,kappa=k,designs=record)


def run(db,first,stop,order=WORK,root=MA,budget=None):
    require(0<=first<stop<=50 and order>=16,'range')
    bank=load_bank(root)
    start=time.monotonic()
    data=[]
    for i in range(first,stop):
        data.append(compute(bank,db,i,order,root))
        if budget and time.monotonic()-start>=budget:
            break
    return data


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db',type=int,choices=LEVELS,default=20)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--stop',type=int,default=1)
    p.add_argument('--order',type=int,default=WORK)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    records=run(a.db,a.first,a.stop,a.order)
    for row in records:
        print(row['db'],row['layout'],{tag:round(z['rate'],8) for tag,z in row['designs'].items()})
    if a.output:
        with a.output.open('x',encoding='utf8')as f:
            json.dump(records,f,allow_nan=False)
