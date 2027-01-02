"""Minimum scheduled SNR with two sliding surfaces or one fixed surface.

The recovered numerical program uses columns for x (cosine of azimuth)
and rows for y (sine). The alternative printed axes remain selectable.
"""
import numpy as np
from aperture import Array,need,squared,rays,steering,pack,read,COMM
from maximin import precondition,improve,stationarity

SNR=.01


class Downlink(Array):
    def __init__(self,first,second,users,columns=True):
        uv=rays(np.linspace(-60.,60.,users),45.)
        super().__init__(first,second,steering(first,uv,.5,columns))
        self.scale=users / (self.m*self.m)

    def payout(self,F):
        return self.scale*squared(F)

    def gradient(self,x,selected):
        phi,theta=self.angles(x)
        mat=self.A*phi
        cells=self.idx[selected]
        if self.n:mat[self.target[:,None],cells]*=theta
        h=mat.sum(axis=1)
        a=-2*self.scale*(mat*h.conj()[:,None]).imag
        b=a[self.target[:,None],cells]
        return self.payout(h),np.column_stack((a,b))

    def batch(self,x,mu):
        # Exact best offsets for fixed phases. Accumulate only the
        # contributions at these offsets after the inexpensive field scan.
        phi,theta=self.angles(x)
        F=self.fields(phi,theta)
        values=self.payout(F)
        ids=np.argmax(values,axis=2)
        rows=np.arange(len(phi))[:,None];cols=self.target[None,:]
        h=F[rows,cols,ids];q=values[rows,cols,ids]
        low=q.min(axis=1)
        weights=np.exp((low[:,None]-q)/mu)
        coeff=weights*h.conj()/weights.sum(axis=1)[:,None]
        p=phi*(coeff@self.A)
        if self.n:
            ix=self.idx[ids]
            taps=self.A[self.target[:,None],ix]
            link=(coeff[:,:,None]*taps)*phi[rows[:,:,None],ix]
            shifted=link*theta[:,None,:]
            b=shifted.sum(axis=1)
            # Add every overlapping contribution, including repeated cells.
            loc=(ix+np.arange(len(phi))[:,None,None]*self.m).ravel()
            v=np.bincount(loc,weights=(shifted-link).imag.ravel(),minlength=p.size)
            grad=np.column_stack([p.imag+v.reshape(p.shape),b.imag])
        else:grad=p.imag
        return low,-2*self.scale*grad


def panel(figure,point):
    [row]=[t for t in read(COMM/'configurations.json') if t['figure']==figure and t['point']==point]
    return row


def benchmark(row,columns=True):
    shape=row['first']
    if row['figure']==10:
        root=round(row['SMS_elements']**.5)
        need(root*root==row['SMS_elements'],'reference aperture')
        shape=[root,root]
    return Downlink(shape,[0,0],row['K'],columns)


def initial(model,i,j,seed):
    rng=np.random.default_rng([8,seed,model.k,*model.first,*model.second,i])
    z=rng.uniform(-np.pi,np.pi,(j-i,model.size))
    # A projected combination of target steering vectors supplies every
    # fourth start. The rest are independent random circle phases.
    rows=np.arange(0,j-i,4)
    q=np.exp(1j*rng.uniform(-np.pi,np.pi,(len(rows),model.k)))
    z[rows,:model.m]=-np.angle(q@model.A)
    if not i:
        z[0,:model.m]=-np.angle(model.A[0])
        z[0,model.m:]=0.
    return z


def screen(model,count,seed=0,steps=32,block=64):
    scores=[];candidates=[]
    begin=[];step_sums=np.zeros(steps+1)
    for a in range(0,count,block):
        x=initial(model,a,min(a+block,count),seed)
        v=np.zeros_like(x);s=np.zeros_like(x)
        best=np.full(len(x),-np.inf)
        saved=x.copy()
        for j in range(steps+1):
            mu=max(.012,.5*2**(-j/5.))
            value,g=model.batch(x,mu)
            if not j:begin.extend(value.tolist())
            step_sums[j]+=value.sum()
            good=value>best
            saved[good]=x[good]
            best[good]=value[good]
            if j==steps:break
            # Angles remain unconstrained. The best physical endpoint is
            # retained even if an accelerated iterate overshoots.
            v=.8*v+.2*g;s=.96*s+.04*g*g
            x+=.18*(1.-.72*j/steps)*v/(np.sqrt(s)+1.e-12)
        scores.extend(best.tolist())
        candidates.append(saved)
    return np.array(scores),np.vstack(candidates),step_sums/count,np.array(begin)


def optimize(model,count=200,seed=0,steps=32,top=3,cap=180,baseline=None):
    scores,candidates,path,raw=screen(model,count,seed,steps)
    # Preserve the stationary design as an extra feasible candidate even if
    # all random screening scores happen to be low.
    winners=np.argsort(-scores,kind='stable')[:top].tolist()
    if baseline is not None:
        need(model.n>0 and len(baseline)==model.m,'first-layer control')
        warm=np.r_[np.angle(baseline),np.zeros(model.n)]
        candidates=np.vstack((candidates,warm))
        winners.append(-1)
    best=-np.inf;traces=[]
    for idx in winners:
        x,sm=precondition(model,candidates[idx],stages=(.16,.032,.0064,.00128,.000256))
        y,b=improve(model,x,cap)
        scale=SNR/model.scale
        traces.append(dict(start=int(idx),score=float(b['last']*scale),
                   smooth=sm,stop=b['return_reason'],iterations=b['steps'],passes=b['passed'],
                   first=b['first'],gradient=b['gradient'],slack=b['slack']))
        if b['last']>best:
            optimum=y;best=b['last'];info=b;start=int(idx)
    phi,theta=model.angles(optimum)
    G=SNR*squared(model.response(phi,theta))
    values=G.max(axis=1)
    need(abs(float(values.min())-best*scale)<1.e-8 and best+1.e-9>=max(scores),'returned power')
    prefixes={str(n):dict(peak=float(max(scores[:n])*scale),raw=float(max(raw[:n])*scale),
                   q90=float(np.quantile(scores[:n],.9)*scale))
              for n in sorted({v for v in (200,300,2400,4800,count)if v<=count})}
    q=dict(first=model.first,second=model.second,users=model.k,score=float(values.min()),
       per_user=values.tolist(),phi=pack(phi),theta=pack(theta),selected=start,
       refinement=traces,certificate=info,screening=dict(count=count,steps=steps,seed=seed,prefix=prefixes,
           means=(path*scale).tolist(),median=float(np.median(scores)*scale),
           initial_median=float(np.median(raw)*scale),best=float(scores.max()*scale)))
    return q,(scores*scale).tolist()
