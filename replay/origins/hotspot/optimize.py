"""Two-stage and alternating designs with actual statistical SINR constraints.

This is the corrected comparison on the recovered layouts. The historical
scripts and plot readings are deliberately absent from the optimization.
"""
from pathlib import Path
import math
import sys
import numpy as np
from scipy.optimize import minimize
from scipy.special import pdtr
from uplink import need,model,Active,covariances,squared,adj,targets,inverse_power

HERE=Path(__file__).resolve().parent
GRID=HERE.parents[1]/'strict/validation/hotspot-fig10-grid-20261229'
_search=sys.path.copy()
try:
    if GRID.is_dir():sys.path.insert(0,str(GRID))
    from grid_math import criterion,expanded_moments
finally:
    # The independent grid math imports its own satellite utilities.
    # Restore the caller's path so the local history reader keeps its name.
    sys.path[:]=_search

BUDGET=25.
ACTIVE_STOP=1.e-5
PHASE_STOP=1.e-6
REL_STOP=1.e-4
MAX_OUTER=200
MAX_POWER=200
MAX_PHASE=5000
LN2=math.log(2.)
NSTART=50


def data(x):
    k=x['k'];u=x['users']
    return dict(direct_mean=adj(x['direct'][:,k:]),matrix_mean=adj(x['A']),ground_mean=adj(x['B']),
       nhu_mean=adj(x['direct'][:,:k]),ground_variance=np.full((u,25),x['mg']/(1+x['ground'])),
       matrix_variance=np.full((25,16),x['m0']/(1+x['sat'])),
       direct_variance=np.broadcast_to((x['m'][k:]/(1+x['sat']))[:,None],(u,16)),
       nhu_variance=np.broadcast_to((x['m'][:k]/(1+x['sat']))[:,None],(k,16)))


def projection(x):
    # One normalized rank-one projection per protected direct path.
    # Conditioning on a Poisson count gives the exact perpendicular
    # coefficient E[1/(N+count)] for isotropic Rician scatter.
    mean=16*x['sat']
    last=math.ceil(mean+12*math.sqrt(mean)+80)
    need(1.-pdtr(last,mean)<1.e-14,'Poisson tail')
    logp=-mean
    terms=[]
    for j in range(last+1):
        terms.append(math.exp(logp)/(16+j))
        logp+=math.log(mean/(j+1))
    d=math.fsum(terms)
    P=np.eye(16,dtype=complex)
    extra=np.zeros_like(P)
    for h in x['H'][:,:x['k']].T:
        Pi=d*np.eye(16)+(1.-16*d)*np.outer(h,h.conj())/16
        P-=Pi
        extra+=Pi-Pi@Pi
    return P@P+extra


def first_stage(x):
    a=data(x)
    P=projection(x)
    def function(p):
        v,g=criterion(a,p,P)
        return float(v),(p.conj()*g).imag
    return function


def objective(x,W):
    k=x['k'];u=x['users']
    direct=adj(x['direct'][:,k:])@W
    Y=adj(x['A'])@W
    B=adj(x['B'])
    background=(x['white'][k:,None]*squared(W).sum(axis=0)
                +(W.conj()*(x['extra']@W)).sum(axis=0).real)
    idx=(np.arange(u),np.arange(k,16))
    def function(p):
        h=direct+(B*p)@Y
        v=background+squared(h)
        s=v[idx].copy()
        v[idx]=0.
        d=1.+v.sum(axis=1)
        value=np.log1p(s/d).sum()/LN2
        coeff=np.broadcast_to((-s/(d*(s+d)))[:,None],h.shape).copy()
        coeff[idx]=1./(s+d)
        tmp=B.T@(h.conj()*coeff)
        g=-2./LN2*(p*(tmp*Y).sum(axis=1)).imag
        return float(value),g
    return function


def phase_step(F,p,normalize=False):
    val,grad=F(p)
    scale=max(1.,abs(val)) if normalize else 1.
    def cost(y):
        v,g=F(np.exp(1j*y))
        return -v/scale,-g/scale
    theta=np.angle(p)
    steps=0
    for retry in range(4):
        rem=MAX_PHASE-steps
        if rem<=0 or np.linalg.norm(grad)/scale<=PHASE_STOP:break
        opt=minimize(cost,theta,method='L-BFGS-B',jac=True,
                     options=dict(maxiter=rem,gtol=1.e-8,maxls=40,ftol=1.e-15,maxcor=20))
        theta=opt.x
        steps+=opt.nit
        value,grad=F(np.exp(1j*theta))
        need(value>=val-1.e-10*scale,'monotone phase')
    p=np.exp(1j*theta)
    y,d=F(p)
    return p,dict(before=val,after=y,steps=int(steps),scale=scale,
                  residual=float(np.linalg.norm(d)/scale),absolute=float(np.linalg.norm(d)))


def simplex(a):
    # Euclidean projection by sorting the break points.
    z=np.sort(a)[::-1]
    h=(np.cumsum(z)-1.)/np.arange(1,len(z)+1)
    return np.maximum(a-h[np.flatnonzero(z>h)[-1]],0.)


def active_step(engine,start):
    share=start/start.sum()
    x=engine.solve(share)
    before=x['rate']
    n=0;calls=1
    def cost(z):
        nonlocal calls
        a=np.maximum(z,0.)
        norm=a.sum()
        need(norm>0,'active simplex')
        v=engine.solve(a/norm)
        calls+=1
        return -v['rate'],-v['gradient']/norm
    if len(share)>1 and x['stationarity']>ACTIVE_STOP:
        opt=minimize(cost,share,method='SLSQP',jac=True,bounds=[(0.,1.)]*len(share),
            constraints=[dict(type='eq',fun=lambda s:float(s.sum()-1.),jac=lambda s:np.ones_like(s))],
            options=dict(ftol=1.e-12,maxiter=MAX_POWER))
        n=int(opt.nit)
        test=engine.solve(simplex(opt.x));calls+=1
        if test['rate']>=x['rate']:x=test
    # If an optimizer returns on a tiny objective increment, explicitly
    # test the power gradient. Use remaining steps for projected ascent.
    alpha=1.
    while n<MAX_POWER and x['stationarity']>ACTIVE_STOP:
        g=x['gradient'];s=x['share']
        n+=1
        for _ in range(36):
            t=simplex(s+alpha*g)
            delta=t-s
            v=engine.solve(t);calls+=1
            if v['rate']>=x['rate']+1.e-4*(g@delta):
                alpha=min(10.,2.*alpha)
                x=v
                break
            alpha*=.5
        else:break
    need(x['rate']>=before-1.e-9,'active ascent')
    return x,dict(before=before,after=x['rate'],steps=n,evals=calls,residual=x['stationarity'])


def translate(C,W,k):
    # Rebuild an uplink with the SINRs of the current downlink after a
    # phase step. Subsequent receiver refinement cannot lower those ratios.
    power=squared(W).sum(axis=0)
    V=np.divide(W,np.sqrt(power)[None,:],where=power[None,:]>0,out=np.eye(*W.shape,dtype=complex))
    G=np.einsum('ij,aij->ja',V.conj(),C@V).real
    p=inverse_power(G.T,power)
    err=np.max(abs(targets(G,p)-targets(G.T,power)))
    need(p[k:].sum()>0 and err<1.e-7,f'remapped receive powers {err}')
    return p[k:]/p[k:].sum()


def start_state(u,index):
    rng=np.random.default_rng([3309957,u,index])
    p=np.exp(1j*math.tau*rng.random(25))
    if index==0:a=np.ones(u)/u
    elif index<=u:a=np.eye(u)[index-1]
    else:a=rng.dirichlet(np.ones(u))
    return p,a


def optimize(x,base,method,index):
    tau=base['target']
    k=x['k'];u=x['users']
    phase,a=start_state(u,index)
    need(method in ('AO','TwoStage','NoRIS') and base['feasible'],'admitted design')
    if method=='NoRIS':
        need(x['mg']==0,'direct control')
        phase=np.ones(25,dtype=complex)
    else:need(x['mg']>0,'surface')
    details=[]
    if method=='TwoStage':
        phase,step=phase_step(first_stage(x),phase,True)
    else:step=None
    previous=None;relative=None;converged=False
    for it in range(1,MAX_OUTER+1):
        C,_=covariances(x,phase)
        if previous is not None:a=translate(C,w,k)
        y,power=active_step(Active(C,k,tau,BUDGET,base),a)
        w=y['W'];rate=y['rate']
        if previous is not None:need(rate>=previous-1.e-8,'monotone outer')
        if method=='AO':
            phase,step=phase_step(objective(x,w),phase)
            need(abs(step['before']-rate)<1.e-8,'phase and power formula')
            rate=step['after']
        details.append((power,step))
        if previous is not None:
            relative=abs(rate-previous)/max(1.,abs(previous))
        converged=(power['residual']<=ACTIVE_STOP and (not step or step['residual']<=PHASE_STOP) and
                   (method!='AO'or relative is not None and relative<REL_STOP))
        if converged or method!='AO' or power['residual']>ACTIVE_STOP or step['residual']>PHASE_STOP:break
        previous=rate
    rx=np.einsum('ij,aij->aj',w.conj(),covariances(x,phase)[0]@w).real
    s=rx.diagonal().copy()
    np.fill_diagonal(rx,0.)
    ratios=s/(1.+rx.sum(axis=1))
    total=float(np.sum(abs(w)**2));margin=float(ratios[:k].min()-tau)
    mod=float(np.max(abs(abs(phase)-1.)))
    need(abs(total-BUDGET)<1.e-7 and margin>=-1.e-8 and mod<1.e-10 and
         abs(float(np.log2(1.+ratios[k:]).sum())-rate)<1.e-8,'actual endpoint')
    row=dict(index=index,rate=rate,stopped=bool(converged),power=total,margin=margin,phase_error=mod,
             first=details[0][0]['before'],outer=it,relative=relative,
             evals=sum(z['evals']for z,d in details),powers=sum(z['steps']for z,d in details),
             angles=sum(d['steps']for z,d in details if d),power_gap=float(max(z['residual']for z,d in details)),
             gradient=max([d['residual']for z,d in details if d] or [0.]),active_users=int(sum(ratios[k:]>1.e-8)))
    return row,dict(phase=phase,W=w,ratios=ratios,details=details,share=y['share'])
