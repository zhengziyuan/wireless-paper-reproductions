"""Keep each illuminated direction and the profiled NMSE while optimizing rate.

A supplementary control on exactly the two directions marked in aim().
The paired reference is the fixed-orientation joint endpoint, not a
column from one of the legacy figures.
"""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize,nnls

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from second_order import encode,beam,field,NOISE,N,LN2,TINY,need
from rolling import layout,coordinates,decode
from rescan_fields import load_bank

ID=(46,43,45,42)
LABELS=('fixed','BS','RIS','both')
TOL=1.e-8
LIMIT=240
CHECK=1.e-4


def reference(files):
    """One common input to all four searches on each realization."""
    pool=[r for r in load_bank(files).values()if int(r['id'])==5046]
    need(len(pool)==1,'unique joint reference')
    v=pool[0];t=layout()[0][46]
    need(np.array_equal(t.vector(),np.ravel(v['config'])),'reference')
    need(np.max(abs(v['angle']))==0. and len(v['w'])==100,'locked reference')
    return [tuple(v[k][j]for k in ('w','phase','angle'))for j in range(100)]


def physical(x,s):
    w,p,r=[q[None]for q in s]
    score=x.evaluate(w,p,r)
    z=score['pattern'][0,x.desired>0.]
    need(len(z)==2 and x.b==2 and x.watts==1.,'reference model')
    need(abs(np.linalg.norm(w)-1.)<1.e-9 and np.max(abs(abs(p)-1.))<1.e-9 and
         np.max(abs(r)-x.limits)<1.e-9,'feasibility')
    return np.r_[score['rate'][0],-score['nmse'][0],z]


def derivatives(x,w,p,r,*,packet=None):
    """Unscaled first derivatives of rate, negative NMSE and target powers."""
    F,D,_,z,free=field(x,0,p,r) if packet is None else packet
    k=x.k
    m,b=w.shape
    Y=F.conj().T@w
    G=D.conj().transpose(0,2,1)@w
    A=abs(Y)**2
    J=encode(2*F.T[:,:,None]*Y[:,None,:])
    phase=2*(G*Y.conj()).real
    W=np.hstack((J,phase.sum(2).T))
    j=np.arange(k)
    signal=A[j,j].copy()
    A[j,j]=0.
    I=NOISE+A[:k].sum(1)
    Rate=np.log1p(signal/I).sum()/LN2
    M=J[:k].reshape(k,b,-1).copy()
    M[j,j]=0.
    air=phase[:,:k].sum(2).T-phase[:,j,j].T
    L=np.hstack((M.reshape(k,-1),air))
    g=(W[:k]/(signal+I)[:,None]-L/I[:,None]).sum(0)/LN2
    pattern=A[k:].sum(1)
    a=pattern@x.desired
    b2=pattern@pattern
    beta=a/b2 if b2>TINY else 0.
    e=x.desired-beta*pattern
    nmse=(e@e)/x.energy
    sp=W[k:]
    de=(2*beta/x.energy)*(e@sp)
    target=x.desired>0.
    return np.r_[Rate,-nmse,pattern[target]],np.vstack((g,de,sp[target])),z


class Model:
    def __init__(self,x,ref,baseline):
        self.x=x
        self.free=x.limits>0.
        self.base=baseline
        self.wref,self.phase,_=ref
        self.n=2*self.wref.size
        self.s=self.n+N
        self.scale=np.r_[np.ones(self.n),np.full(N,3.),np.full(self.free.sum(),.18)]
        self.level=np.maximum(np.array([.1,1.,1.]),abs(baseline[1:]))
        self.upper=x.limits[self.free]/.18
        self.cache=None
        self.evaluations=0
        self.best=None
        self.track=True

    def encode(self,w,p,r):
        return np.r_[encode(w),np.angle(p*self.phase.conj()),r[self.free]]/self.scale

    def decode(self,y):
        v=y*self.scale
        r=np.zeros(6)
        r[self.free]=v[self.s:]
        return beam(v[:self.n],self.x.m),self.phase*np.exp(1j*v[self.n:self.s]),r

    def current(self,y):
        if self.cache is None or not np.array_equal(y,self.cache):
            self.evaluations+=1
            w,p,r=self.decode(y)
            val,J,z=derivatives(self.x,w,p,r)
            d=self.n
            grad=J*self.scale
            v=y[:d]
            self.power=float(v@v-1.)
            self.grad=grad
            self.values=val
            self.grazing=z
            self.cache=y.copy()
            self.gaps=(val[1:]-self.base[1:])/self.level
            if self.track and abs(self.power)<2.e-11 and self.gaps.min()>=-TOL/2:
                if self.best is None or val[0]>self.best[0]:
                    self.best=(float(val[0]),y.copy())
        return self

    def norm(self,y):
        return y[:self.n]@y[:self.n]-1.

    def slope(self,y):
        return np.r_[2*y[:self.n],np.zeros(len(y)-self.n)]

    def conditions(self,y):
        # Distances are in scaled coordinates. The projected residual
        # uses unscaled variables and includes nonnegative multipliers
        # for illumination, negative NMSE and the binding box faces.
        self.current(y)
        v=self.grad/self.scale
        E=np.eye(len(y))
        m=self.n
        Q=E.copy()
        Q[:m,:m]-=np.outer(y[:m],y[:m])
        y1=y[self.s:]
        hi=self.upper-y1
        lo=self.upper+y1
        slack=np.r_[self.gaps,.18*hi,.18*lo]
        live=slack<1.e-6
        g=Q@v[0]
        C=np.vstack((-v[1:]/self.level[:,None],E[self.s:],-E[self.s:]))@Q
        if live.any():
            try:
                a,l2=nnls(C[live].T,g,maxiter=400)
                compl=float(np.max(abs(slack[live]*a)))
            except (RuntimeError,np.linalg.LinAlgError):
                l2=np.linalg.norm(g);compl=0.
        else:
            l2=np.linalg.norm(g);compl=0.
        return float(max(l2,compl,abs(self.norm(y)),-slack.min()))

    def optimize(self,start,limit=LIMIT):
        x0=self.encode(*start)
        bounds=[(None,None)]*self.s+[(-a,a)for a in self.upper]
        restrictions=[dict(type='eq',fun=self.norm,jac=self.slope),
            dict(type='ineq',fun=lambda y:self.current(y).gaps,
                 jac=lambda y:self.current(y).grad[1:]/self.level[:,None])]
        self.best=None
        self.cache=None
        self.evaluations=0
        self.track=True
        result=minimize(lambda y:(-self.current(y).values[0],-self.grad[0]),x0,
             jac=True,bounds=bounds,constraints=restrictions,method='SLSQP',
             options=dict(maxiter=limit,ftol=2.e-11))
        self.track=False
        candidates=[]
        for point in ([result.x] if self.best is None else [result.x,self.best[1]]):
            a=point.copy()
            if not np.isfinite(a).all()or np.linalg.norm(a[:self.n])<=1.e-10:continue
            a[:self.n]/=np.linalg.norm(a[:self.n])
            a[self.s:]=np.clip(a[self.s:],-self.upper,self.upper)
            self.current(a)
            if self.gaps.min()<-TOL or self.values[2:].sum()<=1.e-14:continue
            b=self.decode(a)
            z=physical(self.x,b)
            need(np.max(abs(z-self.values))<1.e-7,'physical objective')
            if np.min((z[1:]-self.base[1:])/self.level)<-TOL:continue
            residual=self.conditions(a)
            candidates.append((z,b,residual,self.grazing))
        note=dict(status=int(result.status),iterations=int(result.nit),evaluations=self.evaluations)
        if not candidates:return None,None,dict(note,feasible=False)
        winner=max(candidates,key=lambda t:(round(float(t[0][0]),9),-t[2]))
        z,b,error,edge=winner
        return z,b,dict(note,feasible=True,rate=float(z[0]),residual=error,edge=float(edge))


def pair(scene,ref,seed):
    # One start is exactly feasible. The second is deliberately off the
    # active sensing faces and depends only on seed and allowed rotations.
    rng=np.random.default_rng([181291071,seed,2])
    w,p,r=ref
    b=w+.09*(rng.standard_normal(w.shape)+1j*rng.standard_normal(w.shape))
    b/=np.linalg.norm(b)
    t=p*np.exp(1j*rng.uniform(-1.,1.,N))
    y=rng.uniform(-1.,1.,6)*scene.limits
    return [ref,(b,t,y)]


def verify_derivatives(seed,ref):
    rng=np.random.default_rng([5731221,seed])
    errors=[]
    for k in ID:
        x=layout()[0][k].active([seed])
        m=Model(x,ref,physical(x,ref))
        w,p,r=pair(x,ref,seed)[-1]
        y=m.encode(w,p,r)
        m.current(y)
        need(np.max(abs(physical(x,(w,p,r))-m.values))<1.e-8,'test field')
        grad=m.grad
        if m.grazing<=1.e-4:continue
        for a,b in ((0,m.n),(m.n,m.s),(m.s,len(y))):
            if a==b:continue
            for j in range(2):
                d=np.zeros_like(y)
                d[a:b]=rng.standard_normal(b-a)
                d/=np.linalg.norm(d)
                def central(h):
                    u=m.current(y+h*d).values
                    v=m.current(y-h*d).values
                    return (u-v)/(2*h)
                exact=grad@d
                approx=(4*central(2.e-5)-central(4.e-5))/3
                errors.append(float(np.max(abs(approx-exact)/(1+abs(exact)))))
    need(len(errors)>0 and max(errors)<1.e-6,'service derivatives')
    return len(errors),max(errors)


def study(seed,ref,limit=LIMIT):
    source=layout()[0]
    f=source[46].active([seed])
    base=physical(f,ref)
    result=[]
    for k in ID:
        x=source[k].active([seed])
        need(np.max(abs(physical(x,ref)-base))<1.e-8,'nested locked policy')
        m=Model(x,ref,base)
        v=m.encode(*ref)
        need(np.max(abs(m.current(v).values-base))<1.e-7,'common point')
        options=[(base,ref,m.conditions(v),-1)]
        records=[]
        for j,init in enumerate(pair(x,ref,seed)):
            outcome,state,run=m.optimize(init,limit)
            records.append(run)
            if state is None:continue
            if outcome[0]>=base[0]-1.e-9:
                options.append((outcome,state,run['residual'],j))
        best=max(u[0]for u,_,_,_ in options)
        u,state,error,index=min((a for a in options if a[0][0]>=best-1.e-9),key=lambda a:a[2])
        result.append(dict(id=k,chosen=index,runs=records,kkt=error,metrics=u.tolist(),
                           solution=coordinates(state)))
    return dict(seed=int(seed),reference=coordinates(ref),baseline=base.tolist(),data=result)


def main():
    opt=argparse.ArgumentParser(description=__doc__)
    opt.add_argument('destination',type=Path)
    opt.add_argument('--reference',type=Path,help='optional folder including angular-046.mat')
    opt.add_argument('--start',type=int,default=1)
    opt.add_argument('--stop',type=int,default=100)
    opt.add_argument('--limit',type=int,default=LIMIT)
    q=opt.parse_args()
    need(1<=q.start<=q.stop<=100 and q.limit>0,'options')
    q.destination.mkdir(parents=True,exist_ok=True)
    if q.reference is not None:
        fixed=reference([q.reference/'angular-046.mat'])
    for i in range(q.start,q.stop+1):
        if q.reference is None:
            row=json.loads((HERE/'results'/f'seed-{i:03d}.json').read_bytes())
            ref=decode(row['reference'],4)
        else:
            ref=fixed[i-1]
        record=study(i,ref,q.limit)
        with (q.destination/f'seed-{i:03d}.json').open('x',encoding='utf8')as o:
            json.dump(record,o,allow_nan=False,separators=(',',':'))
        print(i,[r['metrics'][0]for r in record['data']],flush=True)


if __name__=='__main__':
    main()
