"""Reproducible phase and stop proposals for a fixed physical travel budget."""
import numpy as np
from visit_model import need,length,hard,soft


def path_bank(v,copies,count,rng):
    """One turn per trip along each axis, including constant/monotone sweeps."""
    t=np.linspace(-np.pi/3,np.pi/3,v.k)
    sin=(np.sin(t)/np.sin(np.pi/3)+1)*.5
    cos=2*(np.cos(t)-.5)
    bank=[(sin,cos),(1-sin,cos),(cos,sin),(cos,1-sin),
          (sin,sin),(sin,1-sin),(1-sin,sin),(1-sin,1-sin)]
    for _ in range(count-len(bank)):
        def track():
            # Each excursion begins and ends at zero outside the served
            # slots. Sampling a triangular wave can only remove variation.
            turns=int(rng.integers(1,copies+1))
            if rng.random()<.5:
                order=np.sort(rng.uniform(0,1,v.k))
            else:
                order=np.arange(v.k)/max(1,v.k-1)
            start=rng.uniform(0.,.49)
            end=turns-rng.uniform(0.,.49)
            p=start+(end-start)*order
            return (1.-np.abs(2*(p%1)-1.))*rng.uniform(.7,1.)
        bank.append((track(),track()))
    r,c=np.asarray(bank).clip(0.,1.).transpose(1,0,2)
    r=np.rint(r*(v.h-1)).astype(int)
    c=np.rint(c*(v.w-1)).astype(int)
    # Override ambiguous halfway samples of a turn by contraction, if
    # needed. Fall back to the same row/column ordering on one trip.
    result=r*v.w+c
    for j,path in enumerate(result):
        if length(path,v.dist)>copies*v.trip:
            result[j]=result[j%8]
        need(length(result[j],v.dist)<=copies*v.trip,'constructed round trip')
    return result


def chirp(v,path):
    """Fit an affine reciprocal direction to the prescribed stop coordinates.

    A symmetric 2x2 slope corresponds to complementary quadratic phase
    profiles. Only the covered area is fitted. The actual score includes
    every uncovered cell and every steering term.
    """
    beta=np.linspace(-np.pi/3,np.pi/3,v.k)
    y,x=np.divmod(path,v.w)
    zero=np.zeros_like(x)
    one=zero+1
    fit=np.vstack((np.column_stack((one,zero,x,y,zero)),
                   np.column_stack((zero,one,zero,x,y))))
    target=np.pi/np.sqrt(2.)*np.r_[np.cos(beta),np.sin(beta)]
    a,b,c,d,e=np.linalg.lstsq(fit,target,rcond=1.e-11)[0]
    def quad(shape,constant):
        row,col=np.indices(shape).reshape(2,-1)
        return ((a*col+b*row)*constant+
                (c*col**2+2*d*row*col+e*row**2)/2)
    return np.r_[-quad(v.first,1.),quad(v.second,0.)]


def align(v,x,route):
    """Increase the sum of coherent amplitudes by two coordinate cycles."""
    p,t=v.angles(x)
    ix=v.idx[route]
    at=(v.target[:,None],ix)
    for _ in range(2):
        a=v.A.copy()
        a[at]*=t
        u=np.exp(-1j*np.angle(a@p))[:,None]
        p=np.exp(-1j*np.angle((u*a).sum(axis=0)))
        t=np.exp(-1j*np.angle((u*(v.A*p)[at]).sum(axis=0)))
    return np.angle(np.r_[p,t])


def pool(v,stage,carry,seed=2301,tracks=24):
    """Combine hard and soft optimal routes with visible and random sweeps."""
    copies=(1,2,4)[stage]
    budget=v.trip*copies
    rng=np.random.default_rng([seed,v.k,*v.first,*v.second,copies])
    rows=[]
    def add(tag,x,r):
        rows.append((tag,x,r))
    for tag,x in [('input',v.mobile),('transfer',carry)]:
        if x is None:
            continue
        table=v.table(x)
        score,r=hard(table,budget)
        add(tag,x,r)
        for mu in (.18,.04):
            add(tag+'-smooth',x,soft(table,budget,mu,score)[1])
    # The two layers with a transparent slider realize the chosen static
    # pattern at every stop, using any ordered schedule.
    bank=path_bank(v,copies,tracks,rng)
    for i,path in enumerate(bank):
        add('fixed',v.fixed,path)
        if i<8:
            s=chirp(v,path)
            add('chirp',s,path)
            add('aligned',align(v,s,path),path)
        random=rng.uniform(-np.pi,np.pi,v.size)
        add('random',align(v,random,path) if i%2 else random,path)
    return rows


def screen(v,rows,steps=35,block=20):
    """Screen complete routes, retaining the best physical iterate per start."""
    labels,x,path=zip(*rows)
    angles=np.array(x)
    route=np.array(path)
    peak=np.full(len(x),-np.inf)
    saved=angles.copy()
    for i in range(0,len(x),block):
        s=slice(i,i+block)
        p=angles[s]
        grad=np.zeros_like(p)
        sq=np.zeros_like(p)
        for it in range(steps+1):
            score,g=v.batch_routes(p,route[s],max(.01,.45*2**(-it/5)))
            improved=score>peak[s]
            saved[s][improved]=p[improved]
            peak[s][improved]=score[improved]
            if it==steps:
                break
            grad=.8*grad+.2*g
            sq=.96*sq+.04*g**2
            p+=.16*(1.-.8*it/steps)*grad/(np.sqrt(sq)+1.e-12)
    need(np.isfinite(peak).all() and np.isfinite(saved).all(),'screening')
    return [(float(peak[i]),labels[i],saved[i],route[i]) for i in np.argsort(-peak,kind='stable')]
