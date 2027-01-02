"""Optimize minimum performance across targets in angular coordinates.

The best position can be found independently per target. A local lower
model keeps these positions during linearization, and reevaluates all
positions when testing a trial step.
"""
import numpy as np
from scipy.optimize import minimize
from aperture import need


def dual(Q,f,support=None):
    """Simplex quadratic program for a regularized max-min tangent step."""
    n=len(f)
    if n==1:return np.ones(1)
    w=np.zeros(n)
    if support is None:w[np.argmin(f)]=1.
    else:w[:]=support
    # A small diagonal stabilizes coincident or opposite steering responses.
    scale=max(1.,float(np.max(np.diag(Q))))
    H=Q+(1.e-13*scale)*np.eye(n)
    for _ in range(4*n+20):
        ids=np.flatnonzero(w>1.e-13)
        m=len(ids)
        B=np.ones((m+1,m+1))
        B[:m,:m]=H[np.ix_(ids,ids)]
        B[-1,-1]=0.
        c=np.empty(m+1);c[:m]=-f[ids];c[m]=1.
        v=np.linalg.solve(B,c)[:m]
        if v.min()<-1.e-11:
            d=v-w[ids]
            r=d<0
            z=np.min(-w[ids[r]]/d[r])
            w[ids]+=z*d
            w[w<1.e-13]=0.
            w/=w.sum()
            continue
        w.fill(0.)
        w[ids]=np.maximum(v,0.)
        w/=w.sum()
        g=H@w+f
        j=np.argmin(g)
        if w@g-g[j]<=1.e-11*scale:return w
        if w[j]>0:break
        # Enter with positive mass along a descent edge.
        den=H[j,j]+w@(H@w)-2*(H@w)[j]
        a=min(1.,(w@g-g[j])/max(den,1.e-15))
        w*=1.-a;w[j]+=a
    # The returned weights are used only if the original quadratic gap passes.
    fit=minimize(lambda v:(.5*v@(H@v)+v@f,H@v+f),w,jac=True,method='SLSQP',
       bounds=[(0.,1.)]*n,constraints=[dict(type='eq',fun=lambda v:v.sum()-1.,jac=lambda v:np.ones(n))],
       options=dict(ftol=1.e-13,maxiter=100))
    w=np.maximum(fit.x,0.)
    need(w.sum()>0,'simplex weights')
    return w/w.sum()


def stationarity(model,x):
    values,idx=model.choose(x)
    f,J=model.gradient(x,idx)
    need(max(abs(f-values))<1.e-8,'visible scheduling')
    scale=max(1.,np.max(abs(f)))
    a=dual(J@J.T,(f-min(f))/scale)
    grad=a@J
    gap=float(a@(f-min(f)))
    norm=float(np.linalg.norm(grad))
    return dict(gradient=norm,slack=gap,multipliers=a.tolist(),schedule=idx.tolist(),
                passed=bool(norm<=1.e-5 and gap<=1.e-6))


def improve(model,x,cap=180,tol=1.e-5):
    x=x.copy();trace=[]
    f,idx=model.choose(x)
    first=float(min(f))
    alpha=float(model.m)/max(1,model.k)
    alpha0=alpha
    w=None
    calls=1
    reasons='budget'
    for step in range(1,cap+1):
        f,J=model.gradient(x,idx)
        low=float(f.min())
        if step==1 or step%10==0:trace.append([step,low])
        w=dual(alpha*(J@J.T),f-low,w)
        grad=w@J
        d=alpha*grad
        increase=float(np.min(f+J@d)-low)
        if np.linalg.norm(grad)<=tol and w@(f-low)<=1.e-6:
            reasons='tolerance'
            break
        if increase<=0:
            reasons='unresolved_direction'
            break
        for backtrack in range(28):
            t=.5**backtrack
            trial=x+t*d
            val,other=model.choose(trial)
            calls+=1
            if np.min(val)>=low+1.e-3*t*increase:
                x=trial;idx=other
                alpha=float(np.clip(1.55*t*alpha,1.e-6*alpha0,1000.*alpha0))
                break
        else:
            reasons='line_search'
            break
    z=stationarity(model,x)
    last=float(np.min(model.choose(x)[0]))
    need(last>=first-1.e-10,'monotone lower model')
    return x,dict(first=first,last=last,steps=step,calls=calls,return_reason=reasons,trace=trace,**z)


def precondition(model,x,stages=(.12,.025,.005),cap=45):
    # Re-select by the true minimum after each temperature change.
    value=float(min(model.choose(x)[0]))
    rows=[];best=x
    for mu in stages:
        def fun(t):
            v,g=model.smooth(t,mu)
            return -v,-g
        r=minimize(fun,x,jac=True,method='L-BFGS-B',
            options=dict(maxiter=cap,ftol=1.e-12,gtol=1.e-6,maxls=32,maxcor=10))
        y=float(min(model.choose(r.x)[0]))
        rows.append(dict(mu=mu,value=y,gradient=float(np.linalg.norm(r.jac)),steps=int(r.nit),
                         status=int(r.status),calls=int(r.nfev)))
        x=r.x
        if y>value:
            value=y;best=r.x
    return best,rows
