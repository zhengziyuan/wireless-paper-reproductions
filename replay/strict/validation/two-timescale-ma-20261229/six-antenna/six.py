"""Figure 20. Complete six-point sets, then compare exact frozen-model products."""
import math
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, islice
from pathlib import Path
import sys
import numpy as np

if __name__=='__main__':
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from physics import generated, scenario, channel, mobile

MODES=('MRT','ZF')
PAIRS=tuple(combinations(range(5),2))
N=6
M=5
NOISE=1e-11
K=100
TOL=1e-5


def need(x,why):
    if not x: raise ValueError(why)


def layout(d,g):
    need(type(d)is int and 3<=d<=12 and 0<=g<100,'grid and geometry')
    distance,th,ph,_,_=generated(6,5,g)
    axis=np.linspace(-1.6,1.6,d)
    height=np.linspace(-1.6,2.4,d)
    grid=np.array([[x,y]for x in axis for y in height])
    dirs=np.c_[np.cos(th)*np.sin(ph),np.sin(th)]
    beta=1e-4*np.asarray(distance)**-2.8
    waves=np.exp(2j*np.pi*(grid@dirs.T))
    diffs=np.stack([np.exp(2j*np.pi*(grid@(dirs[i]-dirs[j])))for i,j in PAIRS],axis=1)
    return grid,beta,math.sqrt(100/101),waves,diffs


def pack(raw):
    grid,beta,f,w,z=raw
    a=np.column_stack((w,z))
    return [grid.tolist(),beta.tolist(),f,np.stack([a.real,a.imag],axis=2).reshape(len(grid),30).tolist()]


def unpack(data,d):
    grid,beta,f,parts=data
    grid=np.array(grid);beta=np.array(beta);v=np.asarray(parts)
    need(grid.shape==(d*d,2)and beta.shape==(5,)and v.shape==(d*d,30),'aperture')
    z=v[:,::2]+1j*v[:,1::2]
    need(abs(abs(z)-1).max()<1.e-13 and min(beta)>1.e-16 and max(beta)<1.e-4,'primitive range')
    need(abs(f-math.sqrt(100/101))<2.e-15,'Rician factor')
    return grid,beta,float(f),z[:,:5],z[:,5:]

def det(a):
    """Bareiss elimination on a positive definite Hermitian integer matrix."""
    n=len(a)
    b=[list(r)for r in a]
    previous=1
    for k in range(n-1):
        pivot,s=b[k][k]
        need(pivot>0 and s==0,'positive pivot')
        for j in range(k+1,n):
            u,v=b[k][j]
            for h in range(j,n):
                x,y=b[k][h]
                r,t=b[j][h]
                p,a1=divmod(r*pivot-(u*x+v*y),previous)
                q,a2=divmod(t*pivot-(u*y-v*x),previous)
                need(a1==a2==0,'integer minor')
                b[j][h]=p,q
        previous=pivot
    r,t=b[-1][-1]
    need(r>0 and t==0,'positive determinant')
    return r


def integers(a,f):
    pairs=[[(F(float(z.real))*f,F(float(z.imag))*f)for z in row]for row in a]
    scale=max(t.denominator for row in pairs for p in row for t in p)
    need((scale&(scale-1))==0,'dyadic')
    return scale,[[(int(x*scale),int(y*scale))for x,y in row]for row in pairs]


class Model:
    def __init__(self,raw):
        grid,beta,f,w,z=raw
        self.grid=grid
        self.beta=list(map(F,map(float,beta)))
        self.den,self.p=integers(w,F(float(f)))
        self.base,self.q=integers(z,F(1))
        self.noise=F(NOISE)

    def exact(self,ix,mode):
        need(len(ix)==6 and len(set(ix))==6 and mode in MODES,'six point set')
        b=self.beta
        if mode=='MRT':
            den=[N*self.noise*sum(b)for j in range(M)]
            for k,(u,v)in enumerate(PAIRS):
                x=sum(self.q[i][k][0]for i in ix)
                y=sum(self.q[i][k][1]for i in ix)
                phi=F(x*x+y*y,self.base**2)
                cross=b[u]*b[v]*(N*(2*K+1)+K*K*phi)/(K+1)**2
                den[u]+=cross
                den[v]+=cross
            signal=N*N+F(N*(2*K+1),(K+1)**2)
            return math.prod(1+x*x*signal/v for x,v in zip(b,den,strict=True))

        scale=N*(K+1)*self.den**2
        a=[[(0,0)]*M for _ in range(M)]
        for j in range(M):
            for h in range(j,M):
                r=N*self.den**2 if j==h else 0
                t=0
                for i in ix:
                    x,y=self.p[i][j]
                    u,v=self.p[i][h]
                    r+=(K+1)*(x*u+y*v)
                    t+=(K+1)*(x*v-y*u)
                a[j][h]=r,t
        numerator=det(a)
        result=F(1)
        for j in range(M):
            co=det([row[:j]+row[j+1:]for s,row in enumerate(a)if s!=j])
            result*=1+b[j]*(N-M)*numerator/(M*self.noise*scale*co)
        return result


@lru_cache(maxsize=4)
def allowed(packed):
    grid=[(F(x),F(y))for x,y in packed]
    return np.asarray([[(x-u)**2+(y-v)**2>=F(1,4)for u,v in grid]for x,y in grid],dtype=bool)


def arrays(points,chunk=16384):
    """Stream increasing subsets and test the 15 separation constraints."""
    good=allowed(tuple(map(tuple,points.tolist())))
    if np.all(good|np.eye(len(good),dtype=bool)):
        source=combinations(range(len(good)),6)
    else:
        def search(ix,choices):
            if len(ix)==6:
                yield tuple(ix)
            else:
                for x in choices[:len(choices)-5+len(ix)]:
                    later=choices[(choices>x)&good[x,choices]]
                    if len(later)+1+len(ix)>=6:
                        yield from search(ix+[x],later)
        source=search([],np.arange(len(good)))
    while True:
        part=list(islice(source,chunk))
        if not part:break
        yield np.asarray(part,dtype=np.int32)


def approximate(raw,ix):
    grid,beta,f,w,z=raw
    n=len(ix)
    cross=np.zeros((n,M))
    squares=abs(z[ix].sum(axis=1))**2
    for i,(u,v)in enumerate(PAIRS):
        a=beta[u]*beta[v]*(N*(2*K+1)+K*K*squares[:,i])/(K+1)**2
        cross[:,u]+=a
        cross[:,v]+=a
    mrt=(1+beta**2*(N*N+N*(2*K+1)/(K+1)**2)/(cross+NOISE*N*beta.sum())).prod(axis=1)
    p=f*w[ix]
    eye=np.eye(M)
    cov=eye/(K+1)+(p.conj().transpose(0,2,1)@p)/N
    v=np.linalg.inv(cov)
    err=float(abs(cov@v-eye).max())
    diag=v.diagonal(axis1=1,axis2=2).real
    need(abs(v).max()<102 and err<1.e-10 and diag.min()>.99,'inverse enclosure')
    zf=(1+beta*(N-M)/(M*NOISE*diag)).prod(axis=1)
    need(np.isfinite(mrt).all()and np.isfinite(zf).all()and min(mrt.min(),zf.min())>=1,'positive product')
    return (mrt,zf),err


def rank(raw,brute=False,chunk=16384):
    model=Model(raw)
    best=np.zeros(2)
    candidates=[[],[]]
    residual=0.
    count=0
    for ix in arrays(raw[0],chunk):
        count+=len(ix)
        y,e=approximate(raw,ix)
        residual=max(residual,e)
        for j,k in enumerate(MODES):
            best[j]=max(best[j],y[j].max())
            keep=0. if brute else (1-TOL)*best[j]
            candidates[j].extend((tuple(int(t)for t in ix[p]),float(y[j][p])) for p in np.flatnonzero(y[j]>=keep))
    need(count>0,'empty feasible set')
    result={}
    for j,mode in enumerate(MODES):
        floor=0. if brute else best[j]*(1-TOL)
        exact=[(model.exact(idx,mode),idx,x)for idx,x in candidates[j]if x>=floor]
        optimum=max(a[0]for a in exact)
        need(all(abs(float(v)/p-1)<TOL/4 for v,_,p in exact),'candidate screen')
        ties=[idx for val,idx,p in exact if val==optimum]
        winner=min(ties)
        result[mode]=dict(indices=list(winner),total=count,finalists=len(exact),ties=len(ties),
             product=[str(optimum.numerator),str(optimum.denominator)],score=math.log2(float(optimum)),
             screening_max=float(best[j]),residual=residual if j else None)
    return result


def receive(g,points,mode):
    rates,power,leak=mobile(channel(np.asarray(points),scenario(N,M,g,K)),1.,mode)
    gap=float(abs(power-1).max())
    largest=float(leak.max())if mode=='ZF'else 0.
    need(len(rates)==1000 and np.isfinite(rates).all()and rates.min()>0,'physical rate')
    need(gap<1e-8 and largest<1e-9,'transmitter power and leakage')
    return rates,dict(mean=float(rates.mean()),power_error=gap,leak=largest)


def check_job(job,d,g):
    header=dict(figure=20,N=6,M=5,kappa=100,power=1.,A=2.,point=d,brute_force_D=d,realization=g,
                region_lower=[-1.6,-1.6],region_upper=[1.6,2.4])
    need(all(job[k]==v for k,v in header.items()),'Fig20 header')
    geom=job['geometry']
    for k,v in zip(('distances_m','elevation','azimuth'),generated(N,M,g)[:3],strict=True):
        need(np.array_equal(v,geom[k]),'user geometry')
    z=generated(N,M,g)[3]
    need(np.array_equal(z.real,job['nlos_re'])and np.array_equal(z.imag,job['nlos_im']),'1000 common scattering matrices')


def decode_hex(record,d):
    parts=np.frombuffer(bytes.fromhex(record),dtype='>f8').astype(np.float64)
    need(parts.shape==(6+32*d*d,),'native model length')
    grid=parts[6:].reshape(32,d*d).T
    return unpack([grid[:,:2],parts[:5],parts[5],grid[:,2:]],d)


def inspect_native(raw,local):
    for x,y in zip(raw,local,strict=True):
        need(np.max(abs(x-y))<=1.e-12*np.max(abs(y)),'primitive agreement')
    axes=raw[0]
    for j in range(2):
        v=np.unique(axes[:,j])
        need(np.diff(v).min()>.5,'explicitly separated grid')
    need(len(np.unique(axes,axis=0))==len(axes),'grid points')


def read_result(primitive,native,d,g):
    """Check the MATLAB exact products and all samples. Run Python independently."""
    model=decode_hex(native['primitives'],d)
    inspect_native(model,primitive)
    verified=rank(model)
    result={}
    for mode in MODES:
        src=native[mode]
        a=verified[mode]
        for tag in ('indices','total','ties','product'):
            need(a[tag]==src[tag],'native result '+tag)
        pos=model[0][a['indices']]
        rates,diag=receive(g,pos,mode)
        e=float(abs(rates-src['rates']).max())
        need(e<1.e-8 and abs(diag['mean']-src['mean'])<1.e-9,'native receiver')
        need(src['leak']<1.e-9 and src['power_error']<1.e-8,'native constraints')
        result[mode]=dict(a,**diag,native_error=e,native_mean=src['mean'],
                       native_finalists=src['finalists'],native_residual=src['residual'])
    return result

