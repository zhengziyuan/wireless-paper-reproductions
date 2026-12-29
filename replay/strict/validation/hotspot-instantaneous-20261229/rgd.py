"""Original phase-only RGD with lazy gradients for the line search.

A rejected proposal uses only the objective in the Armijo decision.
For an accepted proposal recompute the objective and gradient together
in the original implementation and require the same floating-point value.
The ascending direction follows the maximization form of Eq. 3-36.
"""
import time
import numpy as np
import core


def metric(nhu, n):
    a=np.eye(n,dtype=complex)
    for row in nhu:
        h=np.conj(row)
        a-=np.outer(h,np.conj(h))/np.vdot(h,h).real
    return a


def score(direct,cascade,a,phi):
    c=core.effective_rows(direct,cascade,phi)
    f2=np.sum(abs(c@a)**2)
    f3=0.
    for u in range(c.shape[0]):
        for v in range(u):
            f3+=abs(c[u]@np.conj(c[v]))**2
    return float(f2-f3)


def phase(direct,cascade,nhu,phi0,limit,tol=1.e-6,previous=None,seconds=None):
    if limit not in (5000,100000) or tol!=1e-6:
        raise ValueError('original cap or declared supplement required')
    start=time.monotonic()
    a=metric(nhu,direct.shape[1])
    if previous is None:
        phi=phi0.copy()
        decisions=[]
        y=[]
    else:
        if previous['reason']!='boundary' or previous['cap']!=limit or previous['tol']!=tol:
            raise ValueError('not a continuation')
        raw=np.asarray(previous['point'])
        phi=raw[:,0]+1j*raw[:,1]
        y=list(previous['trace'])
        decisions=list(previous['reductions'])
        if len(y)!=len(decisions)+1 or len(y)>=limit+1:
            raise ValueError('continuity')
    value,g=core.criterion_gradient(direct,cascade,nhu,phi)
    if value!=score(direct,cascade,a,phi) or (y and value!=y[-1]):
        raise ArithmeticError('line-search score or phase boundary')
    if not y:
        y.append(value)
    reason='cap'
    for _ in range(len(decisions),limit):
        norm2=np.vdot(g,g).real
        if np.sqrt(norm2)<=tol:
            reason='gradient'
            break
        if seconds is not None and time.monotonic()-start>=seconds:
            reason='boundary'
            break
        direction=g.copy()
        slope=np.vdot(g,direction).real
        if slope<=0:
            raise ArithmeticError('non-ascent direction')
        alpha=1./np.sqrt(norm2)
        for reduction in range(50):
            candidate=phi+alpha*direction
            candidate/=abs(candidate)
            trial=score(direct,cascade,a,candidate)
            if trial-value>=1e-4*alpha*slope:
                break
            alpha*=.5
        else:
            reason='line_search_failure'
            break
        value,g=core.criterion_gradient(direct,cascade,nhu,candidate)
        if value!=trial:
            raise ArithmeticError('accepted score')
        phi=candidate
        y.append(value)
        decisions.append(reduction)
    status=core.gradient_stop(np.linalg.norm(g),len(y)-1,limit,tol)
    status.update(phase_method='author_Algorithm_3-2_RGD_minimize_negative_F',
                  printed_sign_interpretation='argmax_F_equivalent_minimize_negative_F')
    if status['converged']:
        reason='gradient'
    return dict(point=np.column_stack((phi.real,phi.imag)).tolist(),cap=limit,tol=tol,trace=y,
                reductions=decisions,status=status,reason=reason)


def two_stage(direct,cascade,nhu,phi0,W0,noise,power,target,rgd_iterations,gradient_tolerance,
              qt_iterations,qt_tolerance,solver='CLARABEL',solver_options=None,previous=None,seconds=None):
    run=phase(direct,cascade,nhu,phi0,rgd_iterations,gradient_tolerance,previous,seconds)
    packed=np.asarray(run['point'])
    phi=packed[:,0]+1j*packed[:,1]
    if run['reason'] not in ('gradient','cap'):
        return phi,None,dict(phase=run)
    diag=[]
    qstatus={}
    w,path=core.qt_loop(core.effective_rows(direct,cascade,phi),nhu,W0,noise,power,target,
                         qt_iterations,qt_tolerance,solver,solver_options,diag,qstatus)
    return phi,w,dict(phase_criterion=run['trace'],qt_rate=path,solver_diagnostics=diag,
                   termination=dict(phase=run['status'],QT=qstatus),reductions=run['reductions'])
