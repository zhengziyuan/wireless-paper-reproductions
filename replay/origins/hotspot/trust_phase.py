"""Trust-region method for the two-stage instantaneous phase problem."""
import numpy as np
from instant_solver import adj,mv,norm2,dot,scale
from phase_design import penalty,two_eval
from channel import need


def derivatives(C,G,T,metric):
    """C = direct + T G, T = R diag(exp(i theta))."""
    n,u,m=T.shape
    o=(C@adj(C))*(1.-np.eye(u))
    product=C@metric
    residual=product-o@C
    value=(product*C.conj()).real.sum(axis=(1,2))-.5*scale(o).sum(axis=(1,2))
    a=((G@adj(residual))*T.transpose(0,2,1)).sum(axis=2)
    g=-2*a.imag
    # Real symmetric second derivatives of the two quadratic terms for
    # fixed o, including the acceleration along each phase circle.
    Y=G@adj(G)
    h=2.*((adj(T)@T)*((G@metric)@adj(G)).conj()-(adj(T)@o@T)*Y.conj()).real
    h-=2.*a.real[:,:,None]*np.eye(m)
    # The other term is minus the Gram matrix of the derivatives of o.
    z=G@adj(C)
    ix,jx=np.triu_indices(u,1)
    if len(ix):
        r=T[:,ix,:]*z[:,:,jx].transpose(0,2,1)-(T[:,jx,:]*z[:,:,ix].transpose(0,2,1)).conj()
        h-=2.*(adj(r)@r).real
    return value,g,.5*(h+h.transpose(0,2,1))


def move(g,h,radius):
    """Maximize g.T d + d.T H d / 2 inside the trust region."""
    w,U=np.linalg.eigh(h)
    a=mv(U.transpose(0,2,1),g)
    top=w[:,-1]
    scale=np.maximum(1.,np.max(abs(w),axis=1))
    floor=np.maximum(0.,top)+1.e-13*scale
    r=a/(floor[:,None]-w)
    edge=norm2(r)>radius**2
    if np.any(edge):
        y=a[edge];e=w[edge];length=radius[edge]
        lo=floor[edge];hi=lo+np.sqrt(norm2(y))/length
        for _ in range(37):
            mid=(lo+hi)*.5
            large=norm2(y/(mid[:,None]-e))>length**2
            lo=np.where(large,mid,lo);hi=np.where(large,hi,mid)
        r[edge]=y/(hi[:,None]-e)
    # A leading eigenvector orthogonal to the gradient can be a useful
    # direction. Complete the step on the sphere in this hard case.
    ids=(~edge)&(top>0.)
    if np.any(ids):
        length=np.sqrt(np.maximum(0.,radius[ids]**2-norm2(r[ids,:-1])))
        r[ids,-1]=np.where(a[ids,-1]>=0.,length,-length)
    d=mv(U,r)
    pred=dot(r,a+.5*w*r)
    return d,pred,top


def solve(H,G,R,theta,cap=240,tol=1.e-6):
    n,m=theta.shape
    u=R.shape[1];d=H[:,-u:]
    metric=penalty(H,16-u)
    a=theta.copy()
    first,g,terms=two_eval(H,G,R,a,metric)
    divisor=np.maximum(1.,terms)
    calls=np.ones(n,int);steps=np.zeros(n,int)
    blocked=np.zeros(n,bool)
    radius=np.ones(n)
    ids=np.arange(n)
    for i in range(1,cap+1):
        T=R[ids]*np.exp(1j*a[ids,None,:])
        C=d[ids]+T@G[ids]
        val,g,h=derivatives(C,G[ids],T,metric[ids])
        dx,pred,top=move(g,h,radius[ids])
        left=(norm2(g)>tol**2)|(top>tol)
        ids=ids[left]
        if not len(ids):break
        dx=dx[left];pred=pred[left];val=val[left]
        trial=a[ids]+dx
        other,grad,_=two_eval(H[ids],G[ids],R[ids],trial,metric[ids])
        inc=other-val
        steps[ids]+=1;calls[ids]+=1
        rel=inc/np.maximum(1.e-25,pred)
        rounding=128*np.finfo(float).eps*np.maximum(1.,np.abs(val))
        # For indistinguishable function values use the gradient as an
        # additional test. Never treat a large objective decline as rounding.
        accept=(rel>=.01)|((inc>=-rounding)&(abs(inc)<=rounding)&
                           (norm2(grad)<.5*norm2(g[left])))
        a[ids[accept]]=trial[accept]
        r=radius[ids]
        grow=(rel>.75)&(norm2(dx)>.81*r*r)
        radius[ids]=np.where(grow,np.minimum(5.,2.*r),np.where((rel<.25)&~accept,.25*r,r))
        dead=radius[ids]<1.e-12
        blocked[ids[dead]]=True
        ids=ids[~dead]
        if not len(ids):break
    T=R*np.exp(1j*a[:,None,:])
    val,g,h=derivatives(d+T@G,G,T,metric)
    value,audit,_=two_eval(H,G,R,a,metric)
    need(np.max(abs(audit-g))<1.e-6 and np.allclose(val,value,atol=1.e-7),'terminal two-stage derivative')
    norm=np.linalg.norm(g,axis=1)
    eig=np.linalg.eigvalsh(h)[:,-1]
    need(np.all(val>=first-1.e-6),'phase lower bound')
    return a,dict(stopped=(norm<=tol)&(eig<=tol)&~blocked,blocked=blocked,steps=steps,
           evaluations=calls,error=norm/divisor,raw=norm,before=first,after=val,curvature=eig,divisor=divisor)


def test(H,G,R,t):
    k=16-R.shape[1]
    metric=penalty(H,k)
    def f(x):
        T=R*np.exp(1j*x[:,None,:])
        return derivatives(H[:,k:]+T@G,G,T,metric)
    z,g,h=f(t)
    d=np.cos(np.arange(t.shape[1]))[None,:]+np.zeros_like(t)
    eps=3.e-6
    a,ga,_=f(t-eps*d);b,gb,_=f(t+eps*d)
    w=dot(g,d);v=mv(h,d)
    err1=np.max(abs((b-a)/(2.*eps)-w)/np.maximum(1.,abs(w)))
    err2=np.max(np.linalg.norm((gb-ga)/(2.*eps)-v,axis=1)/np.maximum(1.,np.linalg.norm(v,axis=1)))
    need(max(err1,err2)<1.e-5,'derivatives')
    return float(err1),float(err2)
