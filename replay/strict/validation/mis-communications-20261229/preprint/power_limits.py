"""Weighted norm certificates. Inputs are dimensions, directions and phases only."""
import sys
import numpy as np
from panels import HERE,read,require,response,prod,RHO,configurations
from geometry import enumerate_rows


def layouts():
    entries=set()
    for r in enumerate_rows():
        if r['figure']<9:
            continue
        a,b=r['first']
        entries.update(((a,b,r['K']),(b,a,r['K'])))
    return sorted(entries)


def system(key):
    a,b,k=key
    return response((a,b),np.linspace(-60.,60.,k))


def weights(z):
    q=np.exp(z-z.max())
    return q/q.sum()


def span(a,w,v):
    return np.sqrt(w[:,None])*a/np.sqrt(v)


def smooth(z,a,q):
    # log Schatten power mean of the squared singular values. Optimize
    # only the *search* for a small bound. Certification uses a direct SVD.
    k,m=a.shape
    w,v=weights(z[:k]),weights(z[k:])
    h=span(a,w,v)
    lam,u=np.linalg.eigh(h@h.conj().T)
    peak=lam[-1]
    powers=(np.maximum(lam,0)/peak)**q
    objective=np.log(peak)+np.log(powers.sum())/q
    active=powers>0.
    s=powers[active]/powers.sum()
    p=u[:,active]
    r=h.conj().T@p
    gw=abs(p)**2@s-w
    gv=v-abs(r)**2@(s/lam[active])
    return float(objective),np.r_[gw,gv]


def search(key):
    from scipy.optimize import minimize
    a=system(key)
    z=np.zeros(sum(a.shape))
    stages=[]
    for q in (8,64,512,4096,32768):
        result=minimize(smooth,z,args=(a,q),jac=True,method='L-BFGS-B',bounds=[(-14,14)]*len(z),
                        options=dict(maxiter=180,maxls=35,maxcor=10,ftol=1e-12,gtol=1e-9))
        require(np.isfinite(result.fun) and np.isfinite(result.x).all(),'finite bound search')
        k=a.shape[0]
        z=result.x
        stages.append(dict(power=q,iterations=int(result.nit),status=int(result.status),
                           residual=float(abs(result.jac).max()),objective=float(result.fun)))
    return dict(key=list(key),w=weights(z[:k]).tolist(),v=weights(z[k:]).tolist(),search=stages)


def certificate(z):
    key=z['key']
    a=system(key)
    k,m=a.shape
    w,v=map(np.asarray,(z['w'],z['v']))
    for x,n in ((w,k),(v,m)):
        require(x.shape==(n,)and np.all(x>0)and abs(x.sum()-1)<1.e-10,'positive weights')
    uniform=float(np.linalg.svd(a,compute_uv=False)[0]**2*m/k)
    h=span(a,w/w.sum(),v/v.sum())
    weighted=float(np.linalg.svd(h,compute_uv=False)[0]**2)
    require(0<weighted<1.e8 and uniform<=m*m+1.e-8,'static bound')
    return dict(key=key,upper=RHO*weighted,uniform=RHO*uniform)


def verify(items,native):
    keys=layouts()
    require(len(items)==len(native)==len(keys),'missing proof')
    result=[]
    for key,z,y in zip(keys,items,native):
        require(tuple(z['key'])==key and list(key)==y['key'],'layout order')
        r=certificate(z)
        for field in ('uniform','upper'):
            d=abs(r[field]-y[field])
            require(d<1.e-9,'native bound')
            r[field+'_error']=d
        result.append(r)
    return result


def apply_limits(records,weights,matlab):
    proofs=verify(weights,matlab)
    lookup={tuple(z['key']):z for z in proofs}
    for r in records['rows']:
        m,n=r['first'],r['second']
        for tag,shape in [('model',m),('transposed',m[::-1])]:
            cert=lookup[(*shape,r['K'])]
            # If the patch spans the entire aperture the resulting phases
            # form a single stationary vector. Otherwise a shift affects N entries.
            amp=0 if n==m else 2*prod(n)
            cap=(min(cert['upper'],cert['uniform'])**.5+amp*RHO**.5)**2
            ceiling=min(cap,RHO*prod(m)**2)
            if r['v1']==8:
                if tag=='model':
                    r['stationary_bound']=cert['upper']
                    r['absolute_bound']=ceiling
                continue
            if tag not in r:
                if r['v1']==10:
                    continue
                r[tag]=dict(spectral=min(RHO*prod(m)**2,(cert['uniform']**.5+amp*RHO**.5)**2))
            q=r[tag]
            limit=min(q['spectral'],ceiling,q.get('pair',float('inf')))
            q.update(weighted=cap,upper=limit,excess=r['value']-limit,
                     excluded=r['value']-r['allowance']>limit+1.e-9)
    return dict(certificates=proofs,rows=records['rows'])



def start_comparison(two,directory=HERE.parent):
    from population import checked_rows,check_rows,name,REASON
    data=[]
    for j,size in enumerate([6000,1726]):
        for scheme in ('MIS','SMS'):
            rows=[]
            for i in range((size+1499)//1500):
                p=directory/'population'/name('11-index',str(j)+scheme,i)
                rows.extend(checked_rows(p,REASON))
            summary=check_rows(rows,size,REASON)
            upper=two[j]['peak'] if scheme=='MIS' else two[j]['snr'][0][0]
            passing=max((r for r in rows if r['all_stops']),key=lambda r:r['binary_snr'])
            require(summary['maximum']<=upper+1.e-9,'recorded score exceeds achievable maximum')
            data.append(dict(point=j,scheme=scheme,upper=upper,records=size,passed=summary['passed'],
                      best=summary['maximum'],best_start=summary['highest_index'],
                      gap=upper-summary['maximum'],feasible_passing=passing['binary_snr'],
                      passing_start=passing['start'],passing_gap=upper-passing['binary_snr']))
    return data

