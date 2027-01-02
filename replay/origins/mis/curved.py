"""Second-order repair of a maximin solution with fixed unit magnitudes.

Choose a currently best offset per target only for the local model.
Check all trial angles against the full set of offsets. No reference
curves, multipliers from other programs or perturbed problem data enter.
"""
import numpy as np
from scipy.linalg import cho_factor,cho_solve,eigvalsh
from aperture import need
from maximin import stationarity,dual
from sensing import Echo
from communication import Downlink


def hessian(model,x,order,weights):
    """Exact angular Hessian of a weighted sum on the specified branches.

    Each offset adds a copy of a subset of first-layer angle changes.
    Gather this map by columns for all low-rank terms. Its action on
    the diagonal also creates off-diagonal pairs between the layers.
    """
    p,t=model.angles(x)
    m,k,n=model.m,model.k,model.n
    H=np.zeros((m+n,m+n))
    sf=np.zeros(m+n)
    first=[];second=[]
    ids=m+np.arange(n)
    for i in np.flatnonzero(weights>0):
        a=weights[i]
        q=model.idx[order[i]]
        mixed=p.copy()
        mixed[q]*=t
        if isinstance(model,Echo):
            Z=model.A*mixed
            F=Z.sum(axis=1)
            u=F.real**2+F.imag**2
            others=model.opponents[i]
            den=1.+model.eta*(others@(u*u))
            need(u[i]>1.e-70,'desired echo too small')
            c=-2.*model.eta/den*others*u
            # d f/d u and d2 f / d u2. The outer product in the
            # denominator excludes user i before the desired term enters.
            d=-2.*model.eta/den*others
            d[i]=-2./(u[i]*u[i])
            S=np.diag(d)+np.outer(c,c)
            c[i]=2./u[i]
        else:
            need(isinstance(model,Downlink),'channel law')
            Z=model.A[i:i+1]*mixed
            F=Z.sum(axis=1)
            c=np.array([model.scale])
            S=None
        L=-2.*a*(c@(Z*F.conj()[:,None])).real
        sf[:m]+=L
        sf[m:]+=L[q]
        H[ids,q]+=L[q]
        H[q,ids]+=L[q]
        D=np.concatenate((Z,Z[:,q]),axis=1)
        b=(2.*a*c)[:,None]
        first.extend([D.real,D.imag])
        second.extend([b*D.real,b*D.imag])
        if S is not None:
            J=-2.*np.imag(D*F.conj()[:,None])
            first.append(J)
            second.append(a*(S@J))
    H.flat[::len(sf)+1]+=sf
    H+=np.vstack(first).T@np.vstack(second)
    need(np.isfinite(H).all(),'nonfinite angular Hessian')
    return (H+H.T)*.5


def test(model,x,rng):
    v,ix=model.choose(x)
    w=rng.random(model.k);w/=w.sum()
    H=hessian(model,x,ix,w)
    # A common phase of the full first layer changes no received power.
    gauge=np.r_[np.ones(model.m),np.zeros(model.n)]
    need(np.linalg.norm(H@gauge)<1.e-8*(1.+np.linalg.norm(H)),'global phase')
    err=[]
    for _ in range(3):
        d=rng.normal(size=model.size)
        d/=np.linalg.norm(d)
        def difference(s):
            a=w@model.gradient(x+s*d,ix)[1]
            b=w@model.gradient(x-s*d,ix)[1]
            return (a-b)/s*.5
        r=(4*difference(2.e-5)-difference(4.e-5))/3.
        err.append(float(np.linalg.norm(r-H@d)/max(1.,np.linalg.norm(r))))
    need(max(err)<2.e-7,'weighted second derivative')
    return err


def tests():
    rng=np.random.default_rng(3910719)
    models=[Echo(dict(ms1=[6,6],ms2=[n,n],Kphi=3,Ktheta=2,power_dbm=30),ref)
          for n in [3,6]for ref in (4.096e-6,.005)]
    models+=[Downlink([4,5],n,7)for n in ([0,0],[3,2],[4,5])]
    return [test(m,rng.normal(size=m.size),rng)for m in models]


def step(J,f,B,w,reg):
    """Concave quadratic model with an adaptively regularized metric."""
    n=B.shape[0]
    M=B.copy()
    M.flat[::n+1]+=reg
    neg=None
    try:L=cho_factor(M,lower=True,check_finite=False)
    except np.linalg.LinAlgError:
        neg=float(eigvalsh(B,subset_by_index=[0,0],check_finite=False)[0])
        shift=max(0.,-neg)+max(.05*abs(neg),reg)
        M.flat[::n+1]+=shift-reg
        reg=shift
        L=cho_factor(M,lower=True,check_finite=False)
    P=cho_solve(L,J.T,check_finite=False)
    Q=J@P
    Q=.5*(Q+Q.T)
    z=f-f.min()
    a=dual(Q,z,w)
    d=P@a
    guess=float(min(z+J@d))
    err=float(a@(Q@a+z)-guess)
    need(err<1.e-6*max(1.,np.max(abs(Q))),'subproblem dual gap')
    return d,a,guess,reg,err,neg


def restore(model,x,order,active,limit):
    """Correct the loss of a linearized tie before a step is rejected."""
    a=np.flatnonzero(active>1.e-8)
    if len(a)<2:return x
    y=x.copy()
    for j in range(2):
        f,J=model.gradient(y,order)
        r=f[a[-1]]-f[a[:-1]]
        if max(abs(r))<1.e-13:break
        D=J[a[:-1]]-J[a[-1]]
        p=D@D.T
        p.flat[::len(p)+1]+=1.e-12*max(1.e-8,abs(p).max())
        c=D.T@np.linalg.solve(p,r)
        if np.linalg.norm(y+c-x)>limit:break
        y+=c
    return y


def solve(model,start,cap=36):
    x=np.array(start,dtype=float)
    z=stationarity(model,x)
    before=float(model.choose(x)[0].min())
    scales=[];steps=[];backtracks=0;corrected=0;resets=0
    status='budget'
    nu=None
    calls=0
    for it in range(cap):
        if z['passed']:
            status='stationary';break
        branch=np.asarray(z['schedule'])
        w=np.asarray(z['multipliers'])
        f,J=model.gradient(x,branch)
        old=float(min(f))
        H=hessian(model,x,branch,w)
        energy=np.linalg.norm(H)/np.sqrt(model.size)
        eps=max(1.e-10,1.e-7*energy)
        if nu is None:nu=max(eps,1.e-4*energy)
        bound=2.
        settled=False
        # Penalize changes in active differences. This can reduce
        # negative curvature of -H normal to the equal-score manifold.
        active=np.flatnonzero(w>1.e-5)
        B=-H
        if len(active)>1:
            D=J[active]
            D=D-D.mean(axis=0)
            B+=4.*energy/(1.e-12+np.sum(D**2)/len(D))*(D.T@D)
        for attempt in range(5):
            d,a,target,reg,gap,neg=step(J,f,B,w,nu)
            size=float(np.linalg.norm(d))
            scales.append([it,attempt,reg,neg,gap,target,size])
            if target>1.e-15:
                t=min(1.,bound/max(1.e-16,size))
                for ls in range(16):
                    trial=x+t*d
                    y,k=model.choose(trial)
                    calls+=1
                    correction=False
                    if ls<4 and np.array_equal(k,branch):
                        alt=restore(model,trial,branch,a,.75*t*size)
                        y2,k2=model.choose(alt)
                        calls+=1
                        if min(y2)>min(y):
                            trial=alt;y=y2;k=k2;correction=True
                    if min(y)>old and min(y)>=old+1.e-3*t*target:
                        corrected+=int(correction)
                        change=not np.array_equal(k,branch)
                        resets+=int(change)
                        ratio=float((min(y)-old)/(t*target))
                        x=trial
                        z=stationarity(model,x)
                        nu=max(eps,reg*(.18 if ratio>.1 and ls==0 else 1.4))
                        if change:nu=None
                        steps.append([it,old,float(min(y)),z['gradient'],z['slack'],t,
                                      ratio,int(correction),int(change)])
                        settled=True
                        break
                    backtracks+=1;t*=.5
            if settled:break
            nu=max(20.*reg,energy*.01)
        if not settled:
            status='resolution'
            break
    if z['passed']:status='stationary'
    after=float(model.choose(x)[0].min())
    need(after>=before-1.e-10 and np.isfinite(after),'accepted minimum')
    return dict(initial=before,terminal=after,steps=len(steps),branch_changes=resets,
            calls=calls,backtracks=backtracks,restored=corrected,reason=status,parameters=scales,
            trace=steps,x=x.tolist(),certificate=z)


if __name__=='__main__':
    print('Maximum relative Hessian error',np.max(tests()))

