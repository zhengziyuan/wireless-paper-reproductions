"""Local differential checks in arbitrary factor ranks."""
import numpy as np
from lifted import value,normalized,certificate
from sdp_factor import curvature,step_matrix,factor


def test_derivatives(c,B,phi):
    draws=np.random.default_rng(73)
    report=[]
    for rank in (1,2,4):
        z=draws.normal(size=(26,rank))+1j*draws.normal(size=(26,rank))
        X=normalized(.007*z+np.r_[phi.conj(),1.+0j][:,None]*np.eye(1,rank))
        g,H,Q,S=curvature(c,B,X)
        out=[]
        for _ in range(3):
            v=draws.normal(size=len(g))
            v/=np.linalg.norm(v)
            dx=step_matrix(Q,v)
            def sample(t):
                trial=normalized(X+t*dx)
                a,D=value(c,B,trial@trial.conj().T)
                den=np.linalg.norm(X+t*dx,axis=1,keepdims=True)
                diff=(dx-trial*(trial.conj()*dx).real.sum(axis=1,keepdims=True))/den
                return a,2*np.vdot(diff,D@trial).real
            step=2e-5
            hi=sample(step)
            lo=sample(-step)
            out.append([abs(float((hi[0]-lo[0])/(2*step)-v@g)),abs(float((hi[1]-lo[1])/(2*step)+v@H@v))])
        report.append(dict(rank=rank,slope=max(r[0]for r in out),second=max(r[1]for r in out)))
    return report
