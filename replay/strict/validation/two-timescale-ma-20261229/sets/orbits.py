"""Numerical screen of canonical shapes with exact expansion of all survivors."""
import ctypes as ct
from itertools import product,combinations
from functools import lru_cache
from pathlib import Path
from fractions import Fraction
import hashlib
import math
import time
import numpy as np

MODES=('MRT','ZF')
TOL=1.e-5


def require(value,label):
    if not value:
        raise ValueError(label)


def aligned(x):
    raw=np.empty(x.size*8+32,dtype='u1')
    offset=(-raw.ctypes.data)%32
    y=raw[offset:offset+x.size*8].view('f8').reshape(x.shape)
    y[...]=x
    require(y.ctypes.data%32==0 and y.flags.c_contiguous,'alignment')
    return y


def library(file):
    dll=ct.CDLL(str(Path(file).resolve()))
    fn=dll.screen
    fn.argtypes=[ct.c_int]*5+[ct.c_void_p]*9
    fn.restype=ct.c_int
    return fn


def translated(ix,d):
    """Expand both orientations and all placements of the bounding rectangle."""
    w=ix[-1]//d
    h=max(a%d for a in ix)
    require(ix==tuple(sorted(set(ix))) and ix[0]<d and min(a%d for a in ix)==0,'canonical origin')
    flip=tuple(w*d+h-a for a in reversed(ix))
    require(ix<=flip,'canonical direction')
    for z in ([ix] if ix==flip else [ix,flip]):
        for x in range(d-w):
            for y in range(d-h):
                yield tuple(a+x*d+y for a in z)


@lru_cache(maxsize=6)
def aperture(xs,ys,n):
    d=len(xs)
    require(len(ys)==d and 3<=d<=(12 if n==6 else 18),'grid length')
    xx=[Fraction(x) for x in xs]
    yy=[Fraction(x) for x in ys]
    # Evaluate the exact binary spacing once for each of the two axes.
    dx=[[4*(x-u)**2 for u in xx]for x in xx]
    dy=[[4*(y-v)**2 for v in yy]for y in yy]
    masks={(i,j):int(dx[0][i]+dy[0][j]>=1)for i in range(d)for j in range(d)}
    allowed=np.empty((d*d,d*d),dtype='u1')
    for i,j,u,v in product(range(d),repeat=4):
        t=masks[abs(u-i),abs(v-j)]
        require(t==(dx[i][u]+dy[j][v]>=1),'translation changes spacing')
        allowed[i*d+j,u*d+v]=t
    if n==4:
        # A pair of low-index vertices and an edge in the remaining common neighborhood.
        higher=[sum(1<<int(k)for k in np.flatnonzero(row)if k>i)for i,row in enumerate(allowed)]
        total=0
        for s in higher:
            q=s
            while q:
                b=q&-q
                x=s&higher[b.bit_length()-1]
                while x:
                    a=x&-x
                    total+=(x&higher[a.bit_length()-1]).bit_count()
                    x-=a
                q-=b
    elif all(masks[i]for i in masks if i!=(0,0)):
        total=math.comb(d*d,n)
    else:
        require(n==6 and all(v for (i,j),v in masks.items()if i>=2),'column distance')
        total=count_six(d,masks)
    return allowed,total



def count_six(d,masks):
    # Transfer by columns. Zeta sums count prior states allowed next to this column.
    size=1<<d
    groups=[[]for _ in range(7)]
    for mask in range(size):
        if mask.bit_count()>6:continue
        pos=[i for i in range(d)if mask>>i&1]
        if not all(masks[0,j-i]for i,j in combinations(pos,2)):continue
        free=sum(1<<i for i in range(d)if all(masks[1,abs(j-i)]for j in pos))
        groups[len(pos)].append((mask,free))
    dp=np.zeros((size,7),dtype='i8')
    dp[0,0]=1
    for _ in range(d):
        for j in range(d):
            v=dp.reshape(-1,2,1<<j,7)
            v[:,1]+=v[:,0]
        more=np.zeros_like(dp)
        for j,mask in enumerate(groups):
            if mask:
                here,allowed=zip(*mask)
                more[list(here),j:]=dp[list(allowed),:7-j]
        dp=more
    return int(dp[:,6].sum())



def prepare(t,n,d):
    """Verify the phasor bounds needed to screen representatives instead of placements."""
    grid,beta,f,w,z=t
    m=n-1
    pairs=list(combinations(range(m),2))
    xs,ys=tuple(grid[::d,0].tolist()),tuple(grid[:d,1].tolist())
    require(np.array_equal(grid,[[x,y]for x in xs for y in ys]),'rectangular aperture')
    require(beta.shape==(m,)and np.all((beta>1.e-14)&(beta<1.e-5)),'positive gains')
    require(w.shape==(d*d,m) and z.shape==(d*d,len(pairs)),'primitive size')
    require(np.max(abs(np.asarray(f)-math.sqrt(100/101)))<1.e-14,'gain scale')
    require(max(abs(abs(v)-1).max()for v in [w,z])<1.e-13,'unit moduli')
    lo,hi=zip(*pairs)
    discrepancy=float(np.max(abs(z-w[:,lo]*w[:,hi].conj())))
    # Test the phase difference of all pairs of sites against one value
    # determined solely by their signed grid displacement.
    a,b=np.indices((d,d)).reshape(2,-1)
    I=a[:,None]-a
    J=b[:,None]-b
    p=np.maximum(I,0)*d+np.maximum(J,0)
    q=np.maximum(-I,0)*d+np.maximum(-J,0)
    for h in z.T:
        diff=h[:,None]*h.conj()
        discrepancy=max(discrepancy,float(abs(diff-diff[p,q]).max()))
    require(discrepancy<1.e-11,'phase equivalence')
    graph,count=aperture(xs,ys,n)
    par=np.zeros(25)
    par[:m]=n*1.e-11*beta.sum()
    par[5:5+m]=beta**2*(n*n+n*201/(101**2))
    par[10:10+m]=beta/(m*1.e-11)
    for j,(u,v) in enumerate(pairs):
        a=beta[u]*beta[v]/101**2
        par[u]+=a*(n*201)
        par[v]+=a*(n*201)
        par[j+15]=a*10000
    return graph,count,par,z,discrepancy


def shortlist(models,n,d,fn,begin=0,end=None,capacity=32768):
    """Call the single-threaded C screen on 1–4 independently checked frozen models."""
    if end is None:end=d
    require(1<=len(models)<=4 and n in (4,6) and 0<=begin<end<=d,'block')
    prep=[prepare(t,n,d)for t in models]
    graph,expected=prep[0][:2]
    require(all(v[1]==expected and np.array_equal(v[0],graph)for v in prep),'identical spacing')
    slots=[prep[i%len(prep)]for i in range(4)]
    params=aligned(np.stack([r[2]for r in slots],axis=-1))
    square=np.stack([r[3] for r in slots],axis=-1)
    kernels=aligned(np.stack([square.real,square.imag],axis=-2))
    require(params.shape==(25,4) and kernels.shape==(d*d,math.comb(n-1,2),2,4),'SIMD layout')
    work=aligned(np.zeros((135,2,4)))
    best=np.zeros((2,4),float)
    used=np.zeros((2,4),np.int32)
    scores=np.zeros((2,4,capacity),float)
    sites=np.zeros((2,4,capacity,6),np.int32)
    sizes=np.zeros(3,dtype=np.uint64)
    t=time.monotonic()
    ok=fn(n,d,begin,end,capacity,*(x.ctypes.data for x in
          (graph,params,kernels,best,used,scores,sites,sizes,work)))
    duration=time.monotonic()-t
    require(ok==1 and np.all((used>=0)&(used<=capacity)),'kernel capacity or arithmetic')
    count,flats,hard=map(int,sizes)
    require(0<=hard<=flats<=count<=expected,'enumeration')
    if begin==0 and end==d:
        require(count==expected and np.all(used>0),'independent enumeration')
    out=[]
    for j,slot in enumerate(prep):
        data=dict(first=begin,last=end,total=count,expected=expected,
                  shapes=flats,phase_error=slot[4],second_pass=hard)
        for i,key in enumerate(MODES):
            v=best[i,j]
            sel=np.flatnonzero(scores[i,j,:used[i,j]]>=v*(1-TOL))
            keep=sites[i,j,sel,:n].tolist()
            require(len(keep)==len(set(map(tuple,keep))),'duplicate canonical sets')
            data[key]=dict(short=keep,maximum=float(v),values=scores[i,j,sel].tolist())
        out.append(data)
    return out,duration


def merge(reports,n,d):
    count=0
    a=0
    for t in reports:
        require(t['first']==a<t['last']<=d,'disjoint pages')
        a=t['last']
        count+=t['total']
    require(a==d and all(q['expected']==count for q in reports),'coverage')
    summary=dict(total=count,shapes=sum(q['shapes'] for q in reports),
                 phase_error=max(q['phase_error'] for q in reports))
    for mode in MODES:
        high=max(q[mode]['maximum'] for q in reports)
        entries=[]
        groups=0
        for t in reports:
            q=t[mode]
            for ix,value in zip(q['short'],q['values'],strict=True):
                if value<high*(1-TOL):continue
                groups+=1
                for s in translated(tuple(ix),d):entries.append((s,value))
        require(0<len(entries)==len(set(q[0] for q in entries)) and high>0,'shortlist')
        summary[mode]=dict(groups=groups,maximum=high,entries=sorted(entries))
    return summary


def choose(summary,mode,exact):
    """Score all surviving placements on their own frozen operands."""
    info=summary[mode]
    items=[]
    worst=0.
    for ix,v in info['entries']:
        q=exact(ix,mode)
        worst=max(worst,abs(float(q)/v-1))
        items.append((q,ix))
    require(worst<TOL/10,'representative discrepancy')
    val=max(q for q,_ in items)
    ties=[ix for q,ix in items if q==val]
    return dict(indices=list(min(ties)),total=summary['total'],shapes=summary['shapes'],
                phase_error=summary['phase_error'],contenders=info['groups'],screening_max=info['maximum'],
                finalists=len(items),ties=len(ties),max_product_error=worst,score=math.log2(float(val)),
                product=[str(val.numerator),str(val.denominator)])



def from_four(packet):
    """Use the exact stored values of the two four-element design models."""
    from ranking import operands,product
    axis,beta,f,stack=packet
    d=len(axis)
    grid=np.array([[x,y]for x in axis for y in axis],float)
    a=np.asarray(stack)
    require(a.shape==(d*d,12),'packed four-element waves')
    p=a[:,::2]+1j*a[:,1::2]
    z,w=p[:,:3],p[:,3:]
    direct=z.T[[0,1,0,2,1,2]].copy()
    direct[[2,4,5]]=direct[[2,4,5]].conj()
    graph,_=aperture(tuple(axis),tuple(axis),4)
    args=dict(grid=grid,D=d,scale=np.asarray(f),beta=np.asarray(beta))
    full={'MRT':operands(dict(args,mode='MRT',waves=direct),graph),
          'ZF':operands(dict(args,mode='ZF',waves=w),graph)}
    return (grid,args['beta'],args['scale'],w,z),lambda ix,m:product(full[m],ix,m)


def make_four(d,g):
    from physics import generated
    from ranking import primitives
    from portable import compress
    a,b,c=generated(4,3,g)[:3]
    job=dict(N=4,M=3,power=1.,kappa=100,figure=19,point=d,brute_force_D=d,
             region_lower=[-1.6,-1.6],region_upper=[1.6,1.6],
             geometry=dict(distances_m=a,elevation=b,azimuth=c))
    return compress({m:primitives(job,m)for m in MODES})

