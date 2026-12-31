"""Batched fixed-BS/no-RIS Algorithm 1 with an independent clock per channel."""
from pathlib import Path
import json,sys
import numpy as np
from reference import scenario_at
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'curves'))
from fixed_sensing import array
from banks import direct,scene_check
from paper_axes import need


def adj(a):
    return a.conj().swapaxes(-2,-1)


def norm(x):
    return np.sqrt((abs(x)**2).sum(axis=(-2,-1)))


def setup(i,root):
    c=scenario_at(i,root)
    from core import initialize,channels
    # Rebuild the unmodified link gains for the scene audit, then disable
    # only the BS-to-RIS bridge for the entire no-RIS design.
    f=c['case_metadata']
    from banks import raw
    v=raw(f['K'],f['bs_shape'],i%100)
    scene_check(dict(c,br_gain_re=v['br_gain'].real.tolist(),br_gain_im=v['br_gain'].imag.tolist()))
    w,t,r=initialize(c)
    field=channels(t,r,c)[0]
    k=f['K'];a,b=f['bs_shape'];p=f['b']
    h=direct(v,a,b,p)
    s,target=array(a,b,p)
    need(max(abs(field[:,:k]-h).max(),abs(field[:,k:]-s).max())<1e-11 and
         np.array_equal(c['desired_pattern'],target),'direct fields')
    need(not (np.any(r) or np.any(t!=1)) and np.count_nonzero(target)==2,'initial state')
    return dict(index=i,H=field[:,:k],S=field[:,k:],target=target,w=w,power=f['power'],b=p,
               shape=[a,b],directions=v['bu'],gains=v['bu_gain'])


def bisect(lam,energy,power):
    need(lam.min()>0,'positive eigenvalues')
    def value(t):return (energy/(lam+t[:,None])**2).sum(axis=1)
    lo=np.zeros(len(power))
    hi=(value(lo)>power).astype(float)
    while (grow:=value(hi)>power).any():
        hi[grow]*=2
        need(np.isfinite(hi).all(),'finite bracket')
    count=np.zeros(len(power),int)
    while (use:=hi-lo>1.e-12*np.maximum(1.,hi)).any():
        m=(hi+lo)*.5
        big=value(m)>power
        lo=np.where(use&big,m,lo)
        hi=np.where(use&~big,m,hi)
        count+=use
    return hi,count


def fields(w,h,s,t):
    y=adj(h)@w
    z=adj(s)@w
    power=abs(y)**2
    k=h.shape[-1]
    signal=np.diagonal(y[:,:,:k],axis1=1,axis2=2)
    total=power.sum(axis=2)+.001
    interference=total-abs(signal)**2
    rate=np.log2(total/interference).sum(axis=1)
    p=(abs(z)**2).sum(axis=2)
    e=(p*t).sum(axis=1)
    need((e>1.e-14).all(),'zero overlap')
    exact=(p*p).sum(axis=1)/e
    return signal,total,interference,rate,z,p,exact


def utility(f,t,amplitude,rho=10.):
    return f[3]-rho*((f[5]-amplitude[:,None]*t)**2).sum(axis=1)/(2*amplitude**2)


def step(w,h,s,t,limit,f,amp,dual=bisect,rho=10.):
    y,total,j,rate,z,pattern,_=f
    k=h.shape[-1];m=h.shape[-2]
    mu=abs(y)**2/j
    eta=y/total
    q=(h*((1+mu)*abs(eta)**2)[:,None,:])@adj(h)/np.log(2.)
    p=np.zeros_like(w)
    p[:,:,:k]=h*((1+mu)*eta)[:,None,:]/np.log(2.)
    a=(abs(s)**2).sum(axis=1)
    lip=(12*limit[:,None]*a**2+4*amp[:,None]*t*a).sum(axis=1)
    ga=4*s@((pattern-amp[:,None]*t)[:,:,None]*z)
    factor=rho/(4*amp**2)
    q+=(factor*lip)[:,None,None]*np.eye(m)
    p+=factor[:,None,None]*(lip[:,None,None]*w-ga)
    lam,V=np.linalg.eigh(q)
    r=adj(V)@p
    energy=(abs(r)**2).sum(axis=2)
    nu,count=dual(lam,energy,limit)
    x=V@(r/(lam+nu[:,None])[:,:,None])
    station=norm((q+nu[:,None,None]*np.eye(m))@x-p)
    actual=norm(x)**2
    comp=nu*abs(limit-actual)
    stats=np.stack([actual,station,comp,station/np.maximum(norm(p),1.),nu],axis=1)
    need(np.isfinite(stats).all() and (actual<=limit+1.e-7).all(),'QCQP output')
    return x,count,stats


def solve(data,dual=bisect,rho=10.):
    """Advance each unfinished channel by exactly one W-step per pass."""
    need(0<len(data)<=100 and len({u['index']//100 for u in data})==1,'one setting')
    need(0 < rho <= 1000,'weight')
    def collect(k):return np.stack([u[k]for u in data])
    h,s,t,limit,w=map(collect,('H','S','target','power','w'))
    f=fields(w,h,s,t)
    amp=f[-1].copy()
    ao=utility(f,t,amp,rho)
    obj=ao.copy()
    records=[dict(index=u['index'],objective=[float(q)],blocks=[])for u,q in zip(data,ao)]
    idx=np.arange(len(data))
    inner=idx*0
    totals=idx*0
    peak=np.zeros((len(idx),5))
    minimum=np.full(len(data),np.inf)
    while len(idx):
        x,n,q=step(w,h,s,t,limit,f,amp,dual,rho)
        f=fields(x,h,s,t)
        val=utility(f,t,amp,rho)
        diff=val-obj
        need(np.isfinite(val).all() and diff.min()>=-1.e-7,'QT/MM change')
        rel=diff/np.maximum(abs(obj),np.finfo(float).tiny)
        mov=norm(x-w)/np.maximum(norm(w),np.finfo(float).tiny)
        w=x
        totals+=n
        inner+=1
        peak=np.maximum(peak,q)
        minimum=np.minimum(minimum,diff)
        obj=val
        stop=(rel<1.e-6)|(mov<1.e-6)
        done=stop|(inner>=10000)
        if not done.any():continue
        new=utility(f,t,f[-1],rho)
        need(np.all(new[done]>=ao[done]-1.e-7),'alternating objective')
        keep=np.ones(len(idx),bool)
        for j in np.flatnonzero(done):
            r=records[idx[j]]
            r['blocks'].append(dict(amplitude=float(amp[j]),start=float(ao[j]),end=float(obj[j]),
                iterations=int(inner[j]),converged=bool(stop[j]),
                termination='relative_objective_tolerance' if rel[j]<1.e-6 else (
                    'relative_step_tolerance' if mov[j]<1.e-6 else 'maximum_iterations_without_criterion_stop'),
                relative_objective=float(rel[j]),relative_step=float(mov[j]),bisections=int(totals[j]),
                min_change=float(minimum[j]),peak_power=float(peak[j,0]),max_stationarity=float(peak[j,1]),
                complementarity=float(peak[j,2]),scaled_stationarity=float(peak[j,3]),peak_dual=float(peak[j,4])))
            r['objective'].append(float(new[j]))
            halt=(new[j]-ao[j])/max(abs(ao[j]),np.finfo(float).tiny)<1.e-5
            if halt or len(r['blocks'])>=500:
                keep[j]=False
                r.update(iterations=len(r['blocks']),ao_stop=bool(halt),
                  full=bool(halt and all(b['converged']for b in r['blocks'])),
                  w_re=w[j].real.tolist(),w_im=w[j].imag.tolist(),iota=float(f[-1][j]),
                  sinr=(abs(f[0][j])**2/f[2][j]).tolist(),rate=float(f[3][j]),
                  nmse=float(np.sum((f[5][j]-f[-1][j]*t[j])**2)/(2*f[-1][j]**2)))
        ao[done]=new[done]
        amp[done]=f[-1][done]
        obj[done]=new[done]
        inner[done]=0
        totals[done]=0
        peak[done]=0
        minimum[done]=np.inf
        if not keep.all():
            idx,w,h,s,t,limit,ao,obj,amp,inner,totals,peak,minimum=(
                x[keep]for x in (idx,w,h,s,t,limit,ao,obj,amp,inner,totals,peak,minimum))
            f=tuple(x[keep]for x in f)
    return records



def pack(items,dest):
    """Transfer original physical directions to MATLAB, together with checks."""
    from scipy.io import savemat
    records=np.empty((1,len(items)),dtype=object)
    for j,item in enumerate(items):
        records[0,j]={k:np.asarray(x,complex if np.iscomplexobj(x) else float)for k,x in item.items()}
    with Path(dest).open('xb')as fp:savemat(fp,dict(items=records),oned_as='column')


def unpack(file):
    from scipy.io import loadmat
    raw=loadmat(file,simplify_cells=True)['items']
    if not isinstance(raw,list):
        if isinstance(raw,dict):raw=[raw]
        else:raw=list(raw.ravel())
    out=[]
    for r in raw:
        for name in ('index','b'):r[name]=int(r[name])
        out.append(r)
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError('checks require assertions')
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('index',type=int)
    parser.add_argument('--mat',type=Path,help='create one MATLAB exchange file')
    parser.add_argument('--library',type=Path,help='optional local bisection accelerator')
    opt=parser.parse_args()
    root=HERE.parents[4]/'strict'/'rotatable-isac'
    data=[setup(opt.index,root)]
    if opt.mat:pack(data,opt.mat)
    dual=bisect
    if opt.library:
        from bisection import compiled
        dual=compiled(opt.library)
    print(json.dumps(solve(data,dual)[0],allow_nan=False))
