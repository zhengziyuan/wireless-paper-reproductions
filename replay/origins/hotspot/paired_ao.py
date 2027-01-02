"""Paired diagnostic of scalar and column indexing in the legacy phase step.

Reimplement the mathematical subproblems with new solvers. Use the same
diagonal feasibility condition for both variants to isolate one effect.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from scipy.optimize import minimize
from read_moments import need,pairs,values
from single_beam import adj,covariance,physical
from diagonal_qt import initialization,Surrogate,finite_step,check,norm2

ROOT=Path(__file__).resolve().parent
CAPS=(30,30,40,40,50,50)


def moment(x,u,theta):
    phi=np.exp(1j*theta)
    return np.array([covariance(x,j,phi)for j in range(16-u,16)])


class Passive:
    """Compute angular derivatives after taking the expectation over fading."""
    def __init__(self,x,W,u,scalar):
        h,g,r,b,mu,m0,c,m=x
        k=16-u
        self.rows=np.arange(u)
        self.ids=k+self.rows
        self.W=W
        self.d=np.sqrt(mu[k:,None]*b/(1+b))*(adj(h[:,k:])@W)
        Y=np.sqrt(m0*b/(1+b))*(adj(g)@W)
        self.diffuse=(mu[k:,None]+m*m0*g.shape[1])/(1+b)*np.sum(abs(W)**2,axis=0)+m/(1+c)*np.sum(abs(Y)**2,axis=0)
        taps=r[:,k:].conj().T
        if scalar:
            # In column-major linear indexing r(u) for u <= M is
            # tap u of the first hotspot column. A scalar scales G^H W.
            taps=np.broadcast_to(taps[0,:u,None],taps.shape)
        self.taps=taps*np.sqrt(m*c/(1+c))
        self.Y=Y

    def fg(self,a):
        phases=self.taps*np.exp(1j*a)[None,:]
        z=self.d+phases@self.Y
        power=abs(z)**2+self.diffuse
        numerator=power.sum(axis=1)+1.
        power[self.rows,self.ids]=0.
        den=power.sum(axis=1)+1.
        t=np.ones_like(power)/den[:,None]
        t[self.rows,self.ids]=0.
        t-=1./numerator[:,None]
        gradient=-2.*np.imag((phases*((t*z.conj())@self.Y.T)).sum(axis=0))
        return -np.log2(numerator/den).sum(),gradient/np.log(2.)

    def solve(self,initial):
        z=minimize(self.fg,initial,jac=True,method='L-BFGS-B',
           options=dict(maxiter=250,ftol=1.e-14,gtol=1.e-8,maxls=32))
        norm=float(np.linalg.norm(z.jac))
        return z.x,dict(steps=int(z.nit),calls=int(z.nfev),gradient=norm,status=int(z.status),
                passed=norm<=1.e-5,phase_objective=float(-z.fun))


def point(x,W,u,phase):
    return values(pairs(W,moment(x,u,phase),16-u))


def protection(x,W,u):
    h,g,r,b,mu,*_=x
    k=16-u
    Z=(b*abs(adj(h[:,:k])@W)**2+np.sum(abs(W)**2,axis=0))*mu[:k,None]/(1.+b)
    s=np.diag(Z[:,:k]).copy()
    Z[np.arange(k),np.arange(k)]=0.
    return float(np.min(s/(1.+np.sum(Z,axis=1))))


def initial_angles(db,u,seed,steps):
    rng=np.random.default_rng([39106,db,u,seed])
    phase=2.*np.pi*rng.integers(0,10001,size=25)/10000.
    return phase,rng.uniform(-np.pi,np.pi,(steps,25))


def history(scene,db,seed,scalar,steps=None,phase_type=Passive):
    u=scene['U'];k=16-u
    x=physical(scene,db,reflected=.04)
    W=initialization(x,u)
    if steps is None:steps=CAPS[u-1]
    theta,angles=initial_angles(db,u,seed,steps)
    prev=None
    history=[]
    for j in range(steps):
        cov=moment(x,u,theta)
        problem=Surrogate(x,cov,W)
        W,q,prev=problem.step(prev)
        old=values(pairs(W,cov,k))
        need(old[1]+1.e-7>=q['after'],'quadratic minorant')
        phase=phase_type(x,W,u,scalar)
        proposed,p=phase.solve(angles[j])
        if proposed is None:
            # Only the mixed-cost ablation can hit an undefined real log.
            # Reject the whole proposal, retain this beam and prior phase.
            need(scalar and p['invalid_initial'] and p['wrong_start']<=0.,'unknown blocked state')
            trial=(None,None);error=None;accept=False
        else:
            trial=point(x,W,u,proposed)
            error=abs(trial[1]-p['phase_objective'])
            if not scalar:need(error<1.e-7,'column phase criterion')
            accept=bool(trial[0]>=old[0])
        history.append(dict(recorded=old[0],unit=old[1],proposal=trial[0],proposal_unit=trial[1],
          accept=accept,discrepancy=error,**p,active=q))
        entering=theta
        if accept:theta=proposed
    end=point(x,W,u,theta)
    return dict(seed=seed,scalar=scalar,terminal=old[0],rate=old[1],synchronized=end[0],
        noise_included=end[1],protected=protection(x,W,u),steps=steps,
        passive_pass=sum(v['passed']for v in history),accepted=sum(v['accept']for v in history),
        noise_declines=sum(v['accept']and v['proposal_unit']+1.e-9<v['unit']for v in history),
        max_objective_error=max((v['discrepancy']for v in history if v['discrepancy']is not None),default=None),
        max_gradient=max((v['gradient']for v in history if v['gradient']is not None),default=None),
        max_violation=max(v['active']['primal']for v in history),
        max_dual_gap=max(abs(v['active']['gap'])for v in history),
        max_power_inactive=max(v['active']['totals']for v in history),
        history=history,entering=entering.tolist(),angles=theta.tolist(),beam=dict(real=W.real.tolist(),imag=W.imag.tolist()))
