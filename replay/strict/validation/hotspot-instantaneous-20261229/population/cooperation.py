"""Power-only cooperative receiver envelopes for instantaneous downlink experiments."""
from pathlib import Path
import sys
import math
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
OLD=ROOT.parent/'hotspot-fig9-20261229'
if OLD.is_dir():
    sys.path[:0]=list(map(str,[OLD,ROOT,ROOT/'axes']))
from sources_axis import axis
from rebuild import scene
from instant import POWER,TOL,need,read

LN2=math.log(2.)
SAMPLE=1000
JOINT=180
POLICY={'expectation':0.,'individual_99':math.sqrt(99./SAMPLE),
        'simultaneous_95':math.sqrt((JOINT/.05-1.)/SAMPLE)}
# These choices depend only on channel moments, never on the readings.
BUDGET=[j*.25 for j in range(1,41)]
ENLARGEMENTS=(1.,4.,12.,32.)


def moments(cfg,u,d):
    setting=axis(cfg,u,d)
    y=setting['reported']
    need(y['power_w']==POWER and y['kappa_ground_db']==0 and
         y['subsurface_element_count']==28000 and y['subsurface_elements']==[200,140],'chapter assumptions')
    # Only read deterministic fields. Discard all random terms.
    f,_=scene(setting,np.random.default_rng(3309957).bit_generator.state)
    m=f['mean_inputs']
    return {k:np.asarray(m[k])for name in ('direct','ground','matrix') for k in (name+'_mean',name+'_variance')}


def positive(y):
    need(np.min(y,initial=0.)>=-1.e-10 and np.all(np.isfinite(y)),'negative second moment')
    return np.maximum(0.,y)


def expectation(v,m,A):
    return float((m.conj()@(A@m)).real+np.diag(A).real@v)


def variance(v,m,A):
    return float(v@abs(A)**2@v+2*v@abs(A@m)**2)


def gram(m,v):
    return m[:,None]*m.conj()[None,:]+np.diag(v)


def stats(q):
    D,V,C,R,G,L=[q[k+'_'+s]for k in ('direct','ground','matrix') for s in ('mean','variance')]
    u,m=D.shape
    n=G.shape[0]
    need(V.shape==D.shape and C.shape==R.shape==(u,n) and G.shape==L.shape==(n,m),'moments')
    need(min(V.min(),L.min(),R.min())>=0,'variances')
    c=np.stack([gram(z,v)for z,v in zip(C.T,R.T,strict=True)])
    g=np.stack([gram(z.conj(),v)for z,v in zip(G,L,strict=True)])
    td=D@D.conj().T+np.diag(V.sum(axis=1))
    t=np.trace(g,axis1=1,axis2=2).real
    diag=np.einsum('lij,l->ij',c,t)
    vv=np.array([variance(v,z.conj(),np.eye(m)) for v,z in zip(L,G,strict=True)])
    between=np.einsum('aij,bji->ab',g,g).real
    dg=D@g@D.conj().T
    for l in range(n):dg[l]+=np.diag(V@np.diag(g[l]).real)
    return dict(td=td,tg=t,vg=vv,c=c,g=g,diag=diag,between=between,dg=dg,D=D,V=V,C=C,R=R,G=G)

def shape_terms(s,A):
    """Fourier coefficients of tr(A H H*) and their second moments."""
    tg,vg=s['tg'],s['vg']
    D,V,C,R=(s[k]for k in ('D','V','C','R'))
    c=s['c']
    m0=float(np.trace(A@s['td']).real)
    m1=float(np.trace(A@s['diag']).real)
    vd=sum(variance(v,z,A) for v,z in zip(V.T,D.T,strict=True))
    uc=np.trace(A@c,axis1=1,axis2=2).real
    vc=np.array([variance(v,z,A)for v,z in zip(R.T,C.T,strict=True)])
    vv=float(vc@(vg+tg*tg)+vg@(uc*uc))
    first=positive(np.einsum('lij,lji->l',A@c@A,s['dg']).real)
    pair=positive((np.einsum('aij,bji->ab',A@c,A@c).real*s['between'])[np.triu_indices(len(c),1)])
    return np.array([m0,m1]),np.r_[vd,vv,first,pair]


def combine(stats,A,B,alpha,beta):
    """Interpolate linear and quadratic terms exactly in the two slopes."""
    x,r=shape_terms(stats,A)
    y,s=shape_terms(stats,B)
    _,t=shape_terms(stats,A+B)
    l=alpha[:,None]
    h=beta[:,None]
    return l*x+h*y,positive(l*l*r+h*h*s+l*h*(t-r-s))


def law(m,q,edges,rho,mode):
    """Per-realization mean and standard-deviation bounds before adding the intercept."""
    need(mode in ('direct','random','free'),'phase regime')
    if mode=='direct':
        return m[:,0],np.sqrt(q[:,0])
    mu=m[:,0]+rho*rho*m[:,1]
    var=q[:,0]+rho**4*q[:,1]
    linear=q[:,2:2+edges]
    pair=q[:,2+edges:]
    if mode=='random':
        return mu,np.sqrt(var+2*rho**2*linear.sum(1)+2*rho**4*pair.sum(1))
    extra=2*rho*np.sqrt(linear).sum(1)+2*rho**2*np.sqrt(pair).sum(1)
    return mu+extra,np.sqrt(var)+extra


def envelope(s,rho):
    u=len(s['D']);n=len(s['c'])
    A=np.full((u,u),1./u)
    B=np.eye(u)-A
    # Offers span low and high angular spread without using a fitted prior.
    target=s['td']+rho**2*s['diag']
    primary=float(np.trace(A@target).real)
    minor=float(np.trace(B@target).real)/max(1,u-1)
    mu=np.repeat(BUDGET,len(ENLARGEMENTS))/(POWER+TOL)
    y0=np.maximum(5.,primary/mu)
    y1=np.maximum(5.,minor*np.tile(ENLARGEMENTS,len(BUDGET))/mu)
    def tangent(y):return (y-1.)/(mu*y**2),np.log(y)-2.+2./y
    a,b=tangent(y0)
    c,d=tangent(y1)
    intercept=mu*(POWER+TOL)+b+(u-1)*d
    avg,quad=combine(s,A,B,a,c)
    result={}
    for mode in ('direct','random','free'):
        # Always compute the direct-channel envelope using rho=0 separately.
        if (rho==0)!=(mode=='direct'):continue
        mean,sd=law(avg,quad,n,rho,mode)
        point={}
        for label,v in POLICY.items():
            values=(intercept+mean+v*sd)/LN2
            j=int(np.argmin(values))
            point[label]=dict(bound=float(values[j]),slope=[float(a[j]),float(c[j])],mu=float(mu[j]),
                offset=float(intercept[j]),offer=j,mean=float(mean[j]),sd=float(sd[j]),
                supports=[float(y0[j]),float(y1[j])])
        result[mode]=point
    return result


def panel_list():
    choices={k:[]for k in ('4a','4b','8a','8b','9')}
    for i in range(1,7):
        choices['4a'].append((i,10,28000))
        choices['4b'].append((i,20,28000))
    choices['8a']=[(6,d,28000)for d in range(0,25,3)]
    choices['8b']=[(1,d,28000)for d in range(0,22,3)]
    choices['9']=[(6,12,j)for j in range(4000,28001,4000)]
    need(sum(map(len,choices.values()))*5==JOINT,'axis length')
    return choices


def results(cfg):
    banks={};out=[]
    for name,levels in panel_list().items():
        for u,d,n in levels:
            if (u,d)not in banks:
                m=moments(cfg,u,d)
                s=stats(m)
                banks[u,d]=s,envelope(s,0.)['direct']
            s,direct=banks[u,d]
            out.append(dict(panel=name,U=u,db=d,elements=n,direct=direct,**envelope(s,n/28000)))
    return out

