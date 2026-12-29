"""Second search for a feasible SDP certificate after a failed proposal."""
from lifted import certificate, value, GAP, LN
import numpy as np


def tangent_newton(c,B,x):
    """Backtrack in phase coordinates, checking the log domain at every trial."""
    theta=np.angle(np.r_[x.conjugate(),1.+0j])
    best=float('inf')
    for step in range(500):
        u=np.exp(1j*theta)
        V,cert,_=certificate(c,B,u[:,None])
        best=min(best,cert['gap'])
        if cert['gap']<=GAP:
            cert.update(search=[[1,step,cert['gap']]],refinement='tangent Newton')
            return V,cert
        G=B*u.conj()[None,:,None]*u[None,None,:]
        t=G.sum(axis=2)
        d=c+t.sum(axis=1).real
        grad=2*t.imag/d[:,None]
        hess=2*(G.real-np.eye(len(u))[None]*t.real[:,:,None])/d[:,None,None]
        g=(grad.sum(axis=0)/LN)[:-1]
        H=((hess.sum(axis=0)-grad.T@grad)/LN)[:-1,:-1]
        # A local search proposes matrices. The same full-cone bound is mandatory.
        H=(H+H.T)/2
        shift=max(0.,float(np.linalg.eigvalsh(H)[-1])+1e-9)
        delta=np.linalg.solve(shift*np.eye(len(g))-H,g)
        alpha=min(1.,.3/max(np.max(abs(delta)),1e-15))
        for _ in range(60):
            trial=theta+alpha*np.r_[delta,0.]
            z=np.exp(1j*trial)
            try:
                score,_=value(c,B,np.outer(z,z.conj()))
            except ValueError:
                alpha*=.5
                continue
            if score>=cert['objective']+1e-4*alpha*(g@delta)-1e-13:
                theta=trial
                break
            alpha*=.5
        else:
            raise ValueError('no feasible improving step')
    raise ValueError('no certified point, minimum gap '+str(best))
