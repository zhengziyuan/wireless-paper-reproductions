"""Independent arrays move together only in implementation, never in objective.

Each array follows the same antenna order. Certify every accepted point
against the complete linearized spacing polygon of that coordinate.
"""
from pathlib import Path
import numpy as np

TAU=2*np.pi
LN2=np.log(2.)
OPT=dict(minimum_distance=.5,convex_solver=dict(name='certified_exact_2d',options=dict(
    objective_gap_absolute_tolerance=1e-10,objective_gap_relative_tolerance=1e-10,
    interior_newton_iteration_budget=100,interior_gradient_tolerance=1e-12)))


def check(value,label):
    if not value:
        raise ArithmeticError(label)


def herm(a):
    return a.conj().swapaxes(-1,-2)


def diag(a):
    return np.diagonal(a,axis1=-2,axis2=-1).real


def directions(v):
    return np.stack((v[...,0]**2,abs(v[...,0]*v[...,1]),v[...,1]**2),axis=-1)


def eigen(v):
    a,b,c=np.moveaxis(v,-1,0)
    return .5*(a+c+np.hypot(a-c,2*b))


def stats_mrt(t,k,d,gain,K=100.):
    n,m=t.shape[1],d.shape[1]
    diff=d[:,:,None]-d[:,None,:]
    f=gain[:,:,None]*gain[:,None,:]/(K+1)**2
    j=np.arange(m)
    f[:,j,j]=0.
    wave=np.exp(1j*TAU*(t@diff.reshape(len(t),m*m,2).transpose(0,2,1)))
    total=wave.sum(axis=1).reshape(-1,m,m)
    den=n*gain.sum(axis=1)[:,None]+(f*(K*K*abs(total)**2+n*(2*K+1))).sum(axis=2)
    target=gain**2*(n*n+n*(2*K+1)/(K+1)**2)
    value=np.log2(1+target/den).sum(axis=1)
    if k is None:
        return value
    one=wave[:,k].reshape(-1,m,m)
    coeff=f*(K*K)
    deriv=-2*TAU*(total.conj()*one).imag*coeff
    scales=target/(LN2*den*(den+target))
    g=-np.einsum('su,suv,suvd->sd',scales,deriv,diff)
    r=2*TAU**2*eigen(np.einsum('suv,suvd->sud',coeff*abs(total-one),directions(diff)))
    rho=(scales*r).sum(axis=1)
    check(np.min(rho)>0,'MRT curvature')
    return value,g,rho,None


def stats_zf(t,k,d,gain,K=100.):
    n,m=t.shape[1],d.shape[1]
    h=np.exp(1j*TAU*(t@d.swapaxes(1,2)))
    scale2=K/(1+K)
    eye=np.eye(m,dtype=float)
    eta=gain*(n-m)/m
    if k is None:
        inv=np.linalg.inv(eye/(K+1)+herm(h)@h*(scale2/n))
        return np.log2(1+eta/diag(inv)).sum(axis=1)
    u=h[:,k].copy()
    h[:,k]=0
    inv=np.linalg.inv(eye/(K+1)+(herm(h)@h)*(scale2/n))
    Y=n/m*eye+scale2*inv
    X=diag(inv)[:,:,None,None]*Y[:,None]-scale2*inv.conj()[:,:,:,None]*inv[:,:,None,:]
    xlarge=np.linalg.eigvalsh(X)[...,-1]
    v=(u[:,None]@Y)[:,0]
    w=np.einsum('si,suij->suj',u,X)
    a=(v*u.conj()).sum(axis=1).real
    b=(w*u.conj()[:,None]).sum(axis=-1).real
    check(b.min()>0,'ZF denominator')
    ratio=a[:,None]/b
    value=np.log2(1+ratio*eta).sum(axis=1)
    q=(2/b[:,:,None])*(v[:,None]-ratio[:,:,None]*(w-xlarge[:,:,None]*u[:,None]))
    gradient=-TAU*((q.conj()*u[:,None]).imag@d)
    rho=TAU**2*eigen(abs(q)@directions(d))
    return value,gradient,rho,ratio+1/eta


def faces(t,k,extent):
    current=t[:,k]
    v=t[:,np.arange(t.shape[1])!=k]-current[:,None]
    r=np.linalg.norm(v,axis=-1)
    check(r.min()>=.5-1e-6,'pairwise distance')
    box=np.broadcast_to(np.array([[-1.,0.],[0.,-1.],[1.,0.],[0.,1.]]),(len(t),4,2))
    A=np.concatenate((box,v/r[:,:,None]),axis=1)
    h=np.column_stack((extent+current,extent-current,(r*r-.25)/(2*r)))
    tol=2e-12*np.maximum(1.,abs(h).max(axis=1))
    return A,h,tol


def log_values(x,g,rho,a):
    delta=((g-.5*rho[:,:,None]*x[:,None])*x[:,None]).sum(axis=-1)
    positive=a+delta
    vec=g-rho[:,:,None]*x[:,None]
    return delta,positive,vec


def unconstrained(g,rho,a):
    # Solve the two-variable log-domain interior equations. Unresolved
    # candidates will be passed to the original exhaustive edge solver.
    x=np.zeros((len(a),2))
    for _ in range(12):
        change,v,w=log_values(x,g,rho,a)
        good=np.min(v,axis=1)>0
        if not good.all():
            x[~good]*=.5
            continue
        r=w/v[:,:,None]
        rhs=r.sum(axis=1)
        h=(rho/v).sum(axis=1)
        c00=h+(r[:,:,0]**2).sum(axis=1)
        c11=h+(r[:,:,1]**2).sum(axis=1)
        c01=(r[:,:,0]*r[:,:,1]).sum(axis=1)
        det=c00*c11-c01*c01
        check(det.min()>0,'Newton system')
        dx=np.column_stack((c11*rhs[:,0]-c01*rhs[:,1],c00*rhs[:,1]-c01*rhs[:,0]))/det[:,None]
        if np.max(abs(rhs)) < 1e-12:
            break
        val=np.log1p(change/a).sum(axis=1)
        trial=x+dx
        for _ in range(18):
            du,vu,_=log_values(trial,g,rho,a)
            with np.errstate(invalid='ignore',divide='ignore'):
                updated=np.log1p(du/a).sum(axis=1)
            bad=(np.min(vu,axis=1)<=0)|(~np.isfinite(updated))|(updated<val-1e-14)
            if not np.any(bad):
                break
            trial[bad]=(x[bad]+trial[bad])*.5
        else:
            trial[bad]=x[bad]
        x=trial
    return x


def on_line(x,u,b,g,rho,a):
    # At one tight face only the unit tangent is free.
    v=np.column_stack((-u[:,1],u[:,0]))
    p=b[:,None]*u
    q=(x*v).sum(axis=1)
    linear=(g*v[:,None]).sum(axis=-1)
    start=a+((g-.5*rho[:,:,None]*p[:,None])*p[:,None]).sum(axis=-1)
    for _ in range(10):
        f=start+q[:,None]*(linear-.5*rho*q[:,None])
        inv=np.where(f>0,f,1.)
        s=(linear-rho*q[:,None])/inv
        dy=s.sum(axis=1)
        if np.max(abs(dy))<1e-12:
            break
        dd=(rho/inv+s*s).sum(axis=1)
        after=q+dy/dd
        q=np.where(f.min(axis=1)>0,after,q*.5)
    return p+q[:,None]*v


def improvement(x,g,rho,a):
    if a is None:
        return ((g-.5*rho[:,None]*x)*x).sum(axis=1),g-rho[:,None]*x
    inc,den,v=log_values(x,g,rho,a)
    with np.errstate(invalid='ignore',divide='ignore'):
        value=np.log1p(inc/a).sum(axis=1)/LN2
        grad=(v/den[:,:,None]).sum(axis=1)/LN2
    value[den.min(axis=1)<=0]=-np.inf
    return value,grad


def solve_row(t,k,extent,stats,vertices=False):
    val,g,rho,a=stats
    A,h,tol=faces(t,k,extent)
    x=g/rho[:,None] if a is None else unconstrained(g,rho,a)
    violations=(A@x[:,:,None])[:,:,0]-h
    row=np.arange(len(t))
    active=violations.argmax(axis=1)
    normal=A[row,active]
    bound=h[row,active]
    exceeds=violations[row,active]
    take=exceeds>0
    if take.any():
        if a is None:
            x[take]-=normal[take]*exceeds[take,None]
        else:
            x[take]=on_line(x[take],normal[take],bound[take],g[take],rho[take],a[take])
    inc,grad=improvement(x,g,rho,a)
    # Any feasible y satisfies n.y <= b. Decompose the gradient into a
    # nonnegative normal multiple plus a residual. The box maximizes an
    # upper bound for the residual dot product.
    multiplier=np.maximum(0,(grad*normal).sum(axis=1))*take
    tail=grad-multiplier[:,None]*normal
    slack=bound-(x*normal).sum(axis=1)
    gap=multiplier*slack+(abs(tail)*(extent+abs(x+t[:,k]))).sum(axis=1)
    primal=((A@x[:,:,None])[:,:,0]-h).max(axis=1)
    limit=1e-10*np.maximum(1,abs(val))
    valid=np.isfinite(inc+gap+primal)&(primal<=tol)&(gap<=.15*limit)&(inc>=-1e-13)
    # A vertex can be certified by two nonnegative multipliers. Try only
    # the first face and the largest remaining violation, then fall back to
    # the complete scalar routine for anything still unresolved.
    corner=np.flatnonzero(~valid&take&(primal>tol))
    if vertices and len(corner):
        b=(A[corner]@x[corner,:,None])[:,:,0]-h[corner]
        other=b.argmax(axis=1)
        one=normal[corner]
        two=A[corner,other]
        cross=one[:,0]*two[:,1]-two[:,0]*one[:,1]
        eligible=abs(cross)>1e-8
        r=corner[eligible]
        if len(r):
            u=one[eligible];v=two[eligible];det=cross[eligible]
            first=bound[r];second=h[r,other[eligible]]
            point=np.column_stack(((first*v[:,1]-second*u[:,1])/det,
                                   (second*u[:,0]-first*v[:,0])/det))
            cert=(A[r]@point[:,:,None])[:,:,0]-h[r]
            viol=cert.max(axis=1)
            with np.errstate(invalid='ignore',divide='ignore'):
                value,w=improvement(point,g[r],rho[r],None if a is None else a[r])
                la=np.maximum(0.,(w[:,0]*v[:,1]-w[:,1]*v[:,0])/det)
                lb=np.maximum(0.,(w[:,1]*u[:,0]-w[:,0]*u[:,1])/det)
                res=w-la[:,None]*u-lb[:,None]*v
                room=la*abs(first-(u*point).sum(1))+lb*abs(second-(v*point).sum(1))
                rem=room+(abs(res)*(extent+abs(t[r,k]+point))).sum(axis=1)
            use=np.isfinite(value+rem+viol)&(viol<=tol[r])&(rem<=.15*limit[r])&(value>=-1e-13)
            winners=r[use]
            valid[winners]=True
            x[winners]=point[use]
            inc[winners]=value[use]
            gap[winners]=rem[use]
            primal[winners]=viol[use]
    misses=np.flatnonzero(~valid)
    if len(misses):
        from coordinate_exact import solve
        c=dict(OPT,region_lower=-extent,region_upper=extent)
        for r in misses:
            kw=(dict(gradient=g[r],curvature=rho[r]) if a is None
                else dict(base=a[r],minor_gradient=g[r],minor_curvature=rho[r]))
            x[r],cert=solve(t[r],c,k,'MRT' if a is None else 'ZF',objective_before=val[r],**kw)
            gap[r]=cert['global_objective_gap_upper_bound']
            primal[r]=cert['maximum_normalized_constraint_violation']
        inc,grad=improvement(x,g,rho,a)
    check(np.isfinite(x).all() and np.isfinite(inc).all() and (gap<=limit).all() and
          (primal<=tol).all(),'coordinate certificate')
    return x,inc,~valid,np.maximum(gap,0)/limit,np.maximum(primal,0)/tol



def run_group(scenes,n,mode,cap=10000,vertices=False):
    """Preserve sequential coordinates and compact only the finished rows."""
    from physics import STOP,fixed_positions
    check(cap==10000 and STOP==5e-5,'published search contract')
    check(len(scenes)>0 and mode in ('MRT','ZF'),'batch')
    m=len(scenes[0][0])
    factor=scenes[0][2]
    check((n,m) in ((4,3),(6,5),(8,7),(8,5)) and
          all(s[2]==factor and len(s[0])==m for s in scenes) and factor>0,
          'K and array dimensions')
    d=np.asarray([s[0] for s in scenes])
    gain=np.asarray([s[1] for s in scenes])
    extent=np.array([2.,n/2])
    from functools import partial
    update=partial(stats_mrt if mode=='MRT' else stats_zf,K=factor)
    t=np.tile(fixed_positions(n),(len(d),1,1))
    ids=np.arange(len(t))
    value=update(t,None,d,gain)
    history=[([float(value[i])],[t[i].copy()]) for i in ids]
    fallback=np.zeros(len(t),dtype=int)
    certificate=np.zeros((len(t),4))
    for step in range(cap):
        last=value
        for k in range(n):
            stage=update(t,k,d,gain)
            if k:
                increase=stage[0]-previous
                certificate[ids,2]=np.minimum(certificate[ids,2],increase)
                certificate[ids,3]=np.minimum(certificate[ids,3],increase-increment)
            else:
                check(np.max(abs(last-stage[0]))<=1e-8,'first update objective')
            previous=stage[0]
            delta,increment,rare,gap,primal=solve_row(t,k,extent,stage,vertices)
            fallback[ids]+=rare
            certificate[ids,0]=np.maximum(certificate[ids,0],gap)
            certificate[ids,1]=np.maximum(certificate[ids,1],primal)
            t[:,k]+=delta
        value=update(t,None,d,gain)
        increase=value-previous
        certificate[ids,2]=np.minimum(certificate[ids,2],increase)
        certificate[ids,3]=np.minimum(certificate[ids,3],increase-increment)
        check(certificate[ids,2:].min()>=-1e-6 and np.isfinite(value).all(),'minorant or monotonicity')
        for j,i in enumerate(ids):
            history[i][0].append(float(value[j]))
            history[i][1].append(t[j].copy())
        keep=(value-last)/abs(last)>=STOP
        if not keep.any():
            break
        t,d,gain,ids,value=t[keep],d[keep],gain[keep],ids[keep],value[keep]
    results=[]
    for i,(values,positions) in enumerate(history):
        inc=np.diff(values)/np.abs(values[:-1])
        check(np.all(inc[:-1]>=STOP),'missed first stop')
        results.append(dict(positions=np.array(positions),objective=np.array(values),converged=bool(inc[-1]<STOP),
               edge_solver_count=int(fallback[i]),certificate=certificate[i].tolist()))
    return results

