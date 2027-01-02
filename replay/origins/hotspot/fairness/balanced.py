"""Fixed statistical beams with a minimum service objective for the hotspot.

Ten protected terminals retain the original target in every slot. Solve
the fixed-phase common SINR problem and differentiate its optimum through
the power constraints. No Monte Carlo rate enters any design.
"""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from shared_model import config,model,fields,interval,P,HIGH,need
from uplink import slopes,targets,inverse_power,adj
from optimize import start_state

K=10
U=6
ALL=tuple(range(U))
SLOTS=tuple((i,)for i in ALL)
TOL=1.e-6
CAP=360
LABELS=('simultaneous','shared',*(f'user-{j+1}'for j in ALL))


def scenario(reflect=True):
    cfg=config(20,U)
    t=interval(20)[U-1]['profiles']['requested']
    need(t['feasible'] and abs(HIGH-t['target'])<1.e-12 and t['required']<P,'protected target')
    return model(cfg,reflect),np.asarray(t['powers'])


def equalize(G):
    """Binding protection equations reduce to a positive Perron problem."""
    signal=np.diag(G)
    noise=1./signal
    F=G*noise[:,None]-np.eye(len(G))
    np.fill_diagonal(F,0.)
    A=np.eye(K)-HIGH*F[:K,:K]
    rhs=np.column_stack((noise[:K],F[:K,K:]))
    affine=np.linalg.solve(A,HIGH*rhs)
    a,V=affine[:,0],affine[:,1:]
    left=P-a.sum()
    price=1.+V.sum(axis=0)
    need(left>0 and min(a)>0 and V.min()>0,'positive budget')
    B=F[K:,K:]+F[K:,:K]@V
    h=noise[K:]+F[K:,:K]@a
    H=B+np.outer(h,price)/left
    val,Q=np.linalg.eig(H)
    i=int(np.argmax(val.real))
    need(val[i].real>0 and abs(val[i].imag)<1.e-11*val[i].real,'dominant value')
    q=Q[:,i].real
    x=q*(left/(price@q))
    t=1./val[i].real
    need(min(x)>0 and np.max(abs(x-t*(B@x+h)))<1.e-8, 'Perron vector')
    return np.r_[a+V@x,x],float(t)


def bracket(C,p,t):
    """Raise only hotspot prices. Every protected matrix gains PSD slack."""
    eta=3.e-7
    for _ in range(6):
        y=p.copy()
        y[K:]*=(1.+eta)
        values=slopes(C,y)[2]
        hot=y[K:]*values[K:]
        u=float(max(hot)+1.e-10)
        need(u<1.,'finite upper limit')
        upper=u/(1.-u)
        goals=np.r_[np.full(K,HIGH),np.full(len(p)-K,upper)]
        S=np.eye(16)+np.einsum('k,kij->ij',y,C)
        R=S-((1.+1./goals)*y)[:,None,None]*C
        mind=float(np.min(np.linalg.eigvalsh(.5*(R+adj(R)))))
        if mind>1.e-10 and y.sum()>P+1.e-8:
            need(upper>t and upper-t<1.e-4*max(t,1.),'fixed-phase certificate width')
            return dict(prices=y.tolist(),minimum=mind,upper=upper,excess=float(y.sum()-P))
        eta*=3.
    raise ValueError('no separated bound')


def optimum(C,p0):
    """Iteration in receive directions. No phase or time update here."""
    p=np.r_[p0,np.zeros(len(C)-K)]
    V,G,_,_=slopes(C,p)
    last=0.
    for iteration in range(1,41):
        p,t=equalize(G)
        need(t>=last-1.e-10, 'nondecreasing common SINR')
        last=t
        V,G,e,gap=slopes(C,p)
        v=targets(G,p)
        goal=np.r_[np.full(K,HIGH),np.full(len(p)-K,t)]
        diff=float(max(abs(v-goal)))
        if diff<1.e-11:break
    else:raise ValueError('Perron iteration limit')
    power=inverse_power(G,p)
    W=V*np.sqrt(power)
    need(power.min()>0 and max(abs(targets(G.T,power)-goal))<1.e-8 and
         abs(power.sum()-P)<1.e-8 and gap.min()>1.e-12,'downlink and simple eigenvalues')
    return V,G,p,t,W,gap.min(),diff,iteration


def angular(z,phi,ids,V,G,p,t):
    """Total derivative at a simple optimum of the receiver quotients."""
    n=len(p)
    target=np.r_[np.full(K,HIGH),np.full(n-K,t)]
    coeff=np.diag(1.+target)-target[:,None]
    J=coeff*G
    q=np.linalg.solve(J.T,np.ones(n))
    need(min(q)>0,'positive marginal costs')
    I=1.+(G-np.diag(np.diag(G)))@p
    scale=q[K:]@I[K:]
    # At fixed receive directions, G[i,j] uses row j of the channel.
    # The angle-dependent term is |(direct + reflected) V[:,i]|^2.
    weights=(q[:,None]*coeff*p[None,:])[:,K:].T
    R=z['ground_mean'][list(ids)]*phi
    A=z['matrix_mean']@V
    Y=z['direct_mean'][list(ids)]@V+R@A
    g=-2.*np.imag(np.sum(R*((weights*Y.conj())@A.T),axis=0))
    return g/(scale*(1.+t)*np.log(2.))


def evaluate(z,p0,theta,groups,save=False):
    phi=np.exp(1j*theta)
    matrix=fields(z,phi)
    rr=[];gg=[];records=[]
    work=0
    for ids in groups:
        ix=np.r_[np.arange(K),K+np.asarray(ids,int)]
        C=matrix[ix]
        V,G,p,t,W,gap,d,it=optimum(C,p0)
        work+=it
        rr.append(float(np.log2(1.+t)))
        gg.append(angular(z,phi,ids,V,G,p,t))
        if save:
            # Expand the active downlink back to the common physical order.
            w=np.zeros((16,16),dtype=complex);w[:,ix]=W
            records.append(dict(ids=list(ids),common=t,price=p.tolist(),eigengap=float(gap),
                 residual=d,steps=it,proof=bracket(C,p,t),phase=theta.tolist(),
                 real=w.real.tolist(),imag=w.imag.tolist()))
    rates=np.array(rr)
    value=1./np.sum(1./rates)
    duty=value/rates
    grad=(duty**2)@np.array(gg)
    return float(value),grad,work,records


def objective(tag):
    need(tag in LABELS,'task')
    if tag=='simultaneous':return (ALL,)
    if tag=='shared':return SLOTS
    return (SLOTS[int(tag[-1])-1],)


def derivatives(tag,seed=0):
    groups=objective(tag)
    z,p=scenario()
    x=np.angle(start_state(U,seed)[0])
    y,g,_,_=evaluate(z,p,x,groups,True)
    rng=np.random.default_rng([149501,seed])
    e=[]
    for _ in range(6):
        a=rng.standard_normal(25);a/=np.linalg.norm(a)
        hi,lo=[evaluate(z,p,x+step*a,groups)[0]for step in (1.e-5,-1.e-5)]
        e.append(float(abs((hi-lo)/2.e-5-a@g)))
    need(max(e)<1.e-7,'phase derivative')
    return dict(seed=seed,error=max(e),initial=y,norm=float(np.linalg.norm(g)))


def solve(tag,seed):
    groups=objective(tag)
    z,p=scenario()
    x=np.angle(start_state(U,seed)[0])
    first=None
    saved=[]
    def call(a):
        nonlocal first
        v,g,work,_=evaluate(z,p,a,groups)
        if first is None:first=v
        saved.append((v,work))
        return -v,-g
    fit=minimize(call,x,method='BFGS',jac=True,
                 options=dict(gtol=1.e-8,maxiter=CAP))
    y,g,steps,_=evaluate(z,p,fit.x,groups)
    res=float(np.linalg.norm(g))
    need(y>=first-1.e-10,'monotone rate')
    return dict(tag=tag,seed=seed,first=first,value=y,gradient=res,passed=res<=TOL,
                steps=int(fit.nit),exit=int(fit.status),calls=len(saved),
                inner=sum(n for _,n in saved),angles=fit.x.tolist())
