"""Exchange of sidelobe witnesses for a continuous-sector phase design.

All slots stay fixed at their initial positions. Each numerical bound refers
to the resulting phase vector and schedule, never to an unknown optimum.
"""
from pathlib import Path
import argparse
import json
import time
import numpy as np
from scipy.optimize import minimize
from scipy.ndimage import maximum_filter
from aperture import HERE,need,read,steering,rays,pack,unpack,squared
from contrast import EPS,DECLARED,PITCH,Lattice,SCENE,targets
from off_grid import branch,rectangles,design
from ensemble import DB

TEMPERATURES=(.12,.06,.03,.015,.008,.004,.002,.001,.0005,.00025,.00012,
              6.e-5,3.e-5,1.5e-5,7.5e-6,3.e-6,1.e-6)


def valid(v,pt):
    boxes=np.degrees(rectangles(*pt))
    return np.any(np.all((v>=boxes[:,:2]-1.e-8)&(v<=boxes[:,2:]+1.e-8),axis=1))


class Sector:
    def __init__(self,positions):
        self.model=Lattice()
        self.slots=np.array(positions)
        self.cells=self.model.idx[self.slots]
        self.angles=targets(SCENE)
        self.cuts=[[tuple(a)for j,a in enumerate(self.angles)if j!=i]for i in range(9)]

    def add(self,i,angle):
        need(valid(np.array(angle),self.angles[i]),'admissible competitor')
        p=tuple(map(float,angle))
        if p not in self.cuts[i]:self.cuts[i].append(p)

    def fields(self,x):
        p,t=self.model.angles(x)
        w=np.tile(p,(9,1))
        w[np.arange(9)[:,None],self.cells]*=t
        return w

    def exchange(self,x,initial=False,limit=.003):
        w=self.fields(x)
        # Use the strongest local maxima of the design grid as additional
        # samples. Branch-and-bound supplies a continuous witness per beam.
        raw=abs(self.model.pattern@w.T)
        out=[]
        for i in range(9):
            visible=self.model.outside[i].copy()
            visible[:9]=False
            a=np.where(visible,raw[:,i],-np.inf)[9:].reshape(60,60)
            maxima=np.isfinite(a)&(a>=maximum_filter(a,size=3,mode='nearest'))
            ids=np.flatnonzero(maxima)+9
            ids=ids[np.argsort(-raw[ids,i],kind='stable')]
            for j in ids[:20 if initial else 4]:self.add(i,self.model.scan[j])
            signal=DECLARED*raw[i,i]**4
            low,high,pt,count,_=branch(w[i],self.angles[i],self.cuts[i],limit)
            self.add(i,pt)
            lower=float(DB*np.log(signal/(DECLARED*high**4+EPS)))
            upper=float(DB*np.log(signal/(DECLARED*low**4+EPS)))
            out.append(dict(target=i,slot=int(self.slots[i]),signal=float(signal),sample=pt,
                lower=lower,upper=upper,voltage=low,bound=high,boxes=count))
        need(min(t['upper']-t['lower']for t in out)>=-1.e-10,'witness intervals')
        return out

    def basis(self):
        self.at=np.repeat(np.arange(9),list(map(len,self.cuts)))
        xy=np.array([a for row in self.cuts for a in row])
        self.A=steering([20,20],rays(*xy.T),PITCH,False)

    def objective(self,x,mu,detail=False):
        # Log ratio rather than log of a smoothed ratio. The unsmoothed
        # objective has the same ordering even if some sidelobes vanish.
        w=self.fields(x)
        f=np.einsum('ij,ij->i',self.model.A,w)
        p=squared(f)
        z=np.einsum('ij,ij->i',self.A,w[self.at])
        q=squared(z)
        reg=q*q+EPS/DECLARED
        levels=2.*np.log(np.maximum(p[self.at],1.e-150))-np.log(reg)
        m=levels.min()
        raw=np.exp((m-levels)/mu)
        alpha=raw/raw.sum()
        value=m-mu*np.log(raw.sum())
        coeff=np.bincount(self.at,weights=alpha,minlength=9)*f.conj()/np.maximum(p,1.e-150)
        lhs=coeff[:,None]*self.model.A
        rhs=(alpha*q*z.conj()/reg)[:,None]*self.A
        layers=np.add.reduceat(rhs,np.r_[0,np.cumsum(list(map(len,self.cuts)))[:-1]],axis=0)
        g=-4.*np.imag(w*(lhs-layers))
        grad=np.r_[g.sum(axis=0),g[np.arange(9)[:,None],self.cells].sum(axis=0)]
        if detail:
            return dict(weights=alpha.tolist(),gradient=float(np.linalg.norm(grad)),
                sampled=float(m*DB),smooth=float(value*DB),weighted=float((levels@alpha)*DB),
                margin=float(mu*np.log(len(raw))*DB))
        return -value,-grad

    def test(self,x):
        rng=np.random.default_rng(17864)
        err=0.
        for mu in (.1,.002):
            for sl in (slice(None,400),slice(400,None)):
                d=np.zeros(656);d[sl]=rng.normal(size=d[sl].shape)
                d/=np.linalg.norm(d)
                h=1.e-5
                a,b=[self.objective(x+j*d,mu)[0]for j in (h,-h)]
                err=max(err,abs((a-b)/(2*h)-self.objective(x,mu)[1]@d))
        need(err<1.e-5,'directional derivatives')
        return float(err)


def run(paths,inner=115,wall=float('inf')):
    start=time.perf_counter()
    ranking={}
    for path in paths:
        data=read(path)
        rows,_=design(data)
        ranking[path.stem]=min(t['lower_db']for t in rows)
    source=max(paths,key=lambda p:ranking[p.stem])
    initial=read(source)
    m=Sector(initial['point']['slots'])
    x=np.angle(np.r_[unpack(initial['phi']),unpack(initial['theta'])])
    seeds=m.exchange(x,True,.001)
    m.basis()
    err=m.test(x)
    winner=-1
    value=min(t['lower']for t in seeds)
    opt=x.copy()
    history=[]
    for j,mu in enumerate(TEMPERATURES):
        m.basis()
        fun=lambda p:m.objective(p,mu)
        r=minimize(fun,x,jac=True,method='L-BFGS-B',options=dict(
            maxiter=inner,maxcor=14,ftol=1.e-14,gtol=1.e-8,maxls=28))
        if r.fun<=fun(x)[0]+1.e-12:x=r.x
        d=m.objective(x,mu,True);d.pop('weights')
        levels=m.exchange(x)
        lower=min(v['lower']for v in levels)
        upper=min(v['upper']for v in levels)
        need(upper<d['sampled']+1.e-6,'upper via samples')
        history.append(dict(stage=j,mu=mu,n=len(m.at),lower=lower,upper=upper,
             steps=int(r.nit),calls=int(r.nfev),status=int(r.status),**d))
        if lower>value:value=lower;winner=j;opt=x.copy()
        if time.perf_counter()-start>wall:break
    bounds=m.exchange(opt,False,.001)
    mu=history[winner]['mu']if winner>=0 else history[0]['mu']
    m.basis()
    p,t=m.model.angles(opt)
    best=m.model.view(opt,m.slots)
    dense=Lattice(121).view(opt,m.slots)
    result=m.objective(opt,mu,True)
    lo=min(v['lower']for v in bounds);hi=min(v['upper']for v in bounds)
    need(hi<=min(best['min_db'],dense['min_db'])+1.e-6 and result['sampled']>=hi-1.e-6,
         'continuous includes finite sets')
    result['residual_db']=float(result['weighted']-lo)
    return dict(source=source.stem,initial=ranking,derivative=err,inner=inner,mu=mu,
                winner=winner,history=history,phi=pack(p),theta=pack(t),
                point=best,dense=dense,levels=bounds,lower=lo,upper=hi,
                cuts=[[list(v)for v in a]for a in m.cuts],test=result)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inner',type=int,default=115)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    r=run(sorted((HERE/'contrast').glob('path-*.json')),a.inner)
    print(r['source'],r['initial'][r['source']],r['lower'],r['upper'],r['test']['gradient'])
    if a.output:
        with a.output.open('x',encoding='utf8')as f:json.dump(r,f,allow_nan=False)

