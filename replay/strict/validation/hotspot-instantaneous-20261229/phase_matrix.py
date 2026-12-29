"""Phase-only projected RGD, using a batched Armijo search.

The signed objective is the original maximization. Every update projects
onto the torus and uses the first of the original fifty eligible step sizes.
"""
import numpy as np
import core
from rgd import score,metric
from instant import need
from rebuild import norm,c2,decode


def angle_gradient(d,c,a,x):
    h=core.effective_rows(d,c,x)
    gram=h@h.conj().T
    np.fill_diagonal(gram,0.)
    v=h@a@a.conj().T-gram@h
    return 2*np.real(1j*x*np.einsum('un,umn->m',v.conj(),c))


def scores(d,c,a,z):
    h=d[None]+np.einsum('rm,umn->run',z,c)
    energy=(abs(h@a)**2).sum(axis=(1,2))
    gram=h@h.conj().transpose(0,2,1)
    i=np.arange(d.shape[0])
    gram[:,i,i]=0.
    penalty=.5*(abs(gram)**2).sum(axis=(1,2))
    return energy-penalty,energy+penalty


def backtrack(d,c,a,x,value,g,n2):
    alpha=np.ldexp(np.full(50,1./np.sqrt(n2)),-np.arange(50))
    for first,last in ((0,20),(20,50)):
        z=x+alpha[first:last,None]*g
        z/=abs(z)
        v,size=scores(d,c,a,z)
        need(np.isfinite(v).all(),'finite proposals')
        cutoff=1.e-4*alpha[first:last]*n2
        # Re-evaluate close decisions in the original scalar order.
        near=v-value>=cutoff-1e-11*(1+size+abs(value))
        for r in np.flatnonzero(near):
            exact=score(d,c,a,z[r])
            need(abs(exact-v[r])<=1.e-11*(1+size[r]),'line search arithmetic')
            if exact-value>=cutoff[r]:
                return z[r].copy(),exact,int(first+r)
    raise ArithmeticError('RGD line search failed')


def optimize(f,limit=5000,previous=None):
    d,c,n,x=(f[k]for k in ('direct','cascade','nhu','phi0'))
    a=metric(n,d.shape[1])
    if previous is None:
        need(limit==5000,'primary cap')
        x=x.copy()
        trace=[score(d,c,a,x)]
        halved=[]
    else:
        need(limit==100000 and previous['cap']==5000 and not previous['converged'],'separate supplement')
        x=decode(previous['phi'])
        trace=previous['trace'].copy()
        halved=previous['halvings'].copy()
        need(len(trace)==len(halved)+1==5001 and score(d,c,a,x)==trace[-1],'5000-step boundary')
    error=0.
    point_errors=[]
    while True:
        theta=angle_gradient(d,c,a,x)
        g=1j*x*theta
        n2=float(np.vdot(g,g).real)
        k=len(trace)-1
        need(0<=n2<np.inf and norm(abs(x)-1)<1e-11,'phase manifold')
        last=n2<=1e-12 or k==limit
        if last or k%250==0:
            scalar,v=core.criterion_gradient(d,c,n,x)
            err=norm(v-g)
            error=max(error,err)
            point_errors.append([k,err])
            need(scalar==trace[-1] and err<1.e-10,'scalar criterion and derivative')
        if last:
            residual=float(np.linalg.norm(v))
            need((residual<=1e-6)==(n2<=1e-12),'same gradient decision')
            break
        x,value,j=backtrack(d,c,a,x,trace[-1],g,n2)
        trace.append(value)
        halved.append(j)
    return dict(phi=c2(x),trace=trace,halvings=halved,cap=limit,residual=residual,
                converged=residual<=1e-6,scalar_max_error=error,scalar_comparisons=point_errors)
