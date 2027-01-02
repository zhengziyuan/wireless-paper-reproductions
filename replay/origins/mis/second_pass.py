"""Phase refinement at a selected state, separately from fixed-budget paths.

The trial model uses one legal translation per terminal as a branch of a
pointwise maximum. The monotonicity check always reconsiders the full set.
"""
import numpy as np
from aperture import need
from maximin import dual,stationarity


class Metric:
    """Limited-memory positive inverse curvature, applied to several columns."""
    def __init__(self,scale,memory=9):
        self.scale=scale
        self.initial=scale
        self.history=[]
        self.memory=memory

    def product(self,U):
        v=U.copy();work=[]
        for s,y,rho in reversed(self.history):
            a=rho*(s@v)
            work.append(a)
            v-=y[:,None]*a
        v*=self.scale
        for s,y,rho in self.history:
            b=rho*(y@v)
            v+=s[:,None]*(work.pop()-b)
        return v

    def update(self,s,y):
        c=float(s@y)
        if c<=max(1.e-20,1.e-7*np.linalg.norm(s)*np.linalg.norm(y)):return False
        self.scale=float(np.clip(c/(y@y),1.e-6,1.e4))
        self.history.append((s.copy(),y.copy(),1./c))
        if len(self.history)>self.memory:self.history.pop(0)
        return True


def correction(P,Q,f,w,cap):
    """Recover ties among active user levels near a curved intersection."""
    act=np.flatnonzero(w>1.e-8)
    if len(act)<2 or cap<=0.:return None
    B=Q[np.ix_(act,act)]
    # Sum of the correction coefficients is zero. Eliminate the last
    # coefficient and the unknown common objective offset.
    D=B[:-1,:-1]+B[-1,-1]-B[:-1,-1,None]-B[None,-1,:-1]
    d=f[act[-1]]-f[act[:-1]]
    eps=1.e-12*max(1.,np.max(abs(D)))
    a=np.linalg.solve(D+eps*np.eye(len(d)),d)
    s=P[:,act]@np.r_[a,-a.sum()]
    size=np.linalg.norm(s)
    if size>cap or not np.isfinite(size):return None
    return s


def accelerate(model,x,cap=900):
    x=np.array(x,dtype=float).copy()
    s0=float(model.m/max(1,model.k))
    H=Metric(s0);w=None
    v,order=model.choose(x)
    first=float(min(v))
    evals=1;updates=0;corrected=0;resets=0;history=[]
    exit_code='budget'
    for step in range(cap+1):
        f,J=model.gradient(x,order)
        need(np.max(abs(v-f))<1.e-8,'current translation')
        low=f.min()
        if step%25==0:history.append([step,float(low)])
        A=H.product(J.T)
        Q=J@A
        Q=(Q+Q.T)*.5
        w=dual(Q,f-low,w)
        gap=float(w@(Q@w+f-low)-np.min(Q@w+f-low))
        need(abs(sum(w)-1.)<1.e-9 and min(w)>-1.e-10 and gap<1.e-7*max(1.,Q.max()),'simplex QP')
        g=w@J
        d=A@w
        forecast=float(np.min(f+J@d)-low)
        length=float(np.linalg.norm(d))
        if np.linalg.norm(g)<=1.e-5 and w@(f-low)<=1.e-6:
            if stationarity(model,x)['passed']:
                exit_code='stationary'
                break
        if step==cap:break
        take=False
        if forecast>1.e-14:
            t=min(1.,1./max(1.e-16,np.max(abs(d))))
            for back in range(27):
                trial=x+t*d
                val,idx=model.choose(trial)
                evals+=1
                # A trial translation can only increase that user's value.
                if back==0 and length*t<1.5 and (idx==order).all():
                    c=correction(A,Q,val,w,min(.7*t*length,4.*length**2*t*t))
                    if c is not None:
                        fc,ic=model.choose(trial+c)
                        evals+=1
                        if fc.min()>val.min():
                            trial+=c;val=fc;idx=ic
                            if fc.min()>=low+.01*t*forecast:corrected+=1
                if val.min()>=low+.01*t*forecast and val.min()>v.min():
                    take=True
                    break
                t*=.5
        if not take:
            if H.history:
                resets+=1
                H=Metric(s0)
                w=None
                continue
            exit_code='resolution'
            break
        if np.array_equal(order,idx):
            grad=model.gradient(trial,order)[1]
            updates+=int(H.update(trial-x,w@(J-grad)))
        else:
            H=Metric(s0)
            resets+=1
        x,v,order=trial,val,idx
    check=stationarity(model,x)
    end=float(min(model.choose(x)[0]))
    need(end+1.e-9>=first and np.isfinite(end),'monotone refinement')
    return dict(first=first,end=end,steps=step,calls=evals,bfgs=updates,corrections=corrected,
          changes=resets,history=history,reason=exit_code,x=x.tolist(),certificate=check)


def tests():
    rng=np.random.default_rng(35511)
    d,n=47,9
    F=Metric(1.)
    for j in range(20):
        L=rng.normal(size=(d,6))
        x=rng.normal(size=d)
        need(F.update(x,L@(L.T@x)+.1*x),'curvature')
    H=F.product(np.eye(d))
    need(np.max(abs(H-H.T))<1.e-10 and np.linalg.eigvalsh(H).min()>0.,'inverse metric')
    J=rng.normal(size=(n,d))
    P=F.product(J.T)
    need(np.max(abs(P-H@J.T))<1.e-9,'multiple right sides')
    v=rng.normal(size=n)
    c=correction(P,J@P,v,np.ones(n)/n,np.inf)
    residual=np.ptp(v+J@c)
    need(residual<1.e-8,'correction')
    return float(residual)
