"""Compare the two expectation sums and their array derivatives."""
from rate_gradient import Rate,projection_gradient
from rician import require
from projector import sum_rate
import numpy as np


def checks():
    rng=np.random.default_rng(3600158)
    value=[]
    derivatives=[]
    relative=[]
    gram=[]
    for n,m,k in ((6,5,.1),(6,5,100.),(6,5,6.),(4,3,0.),(4,1,1.),(4,2,9.)):
        u=rng.normal(size=(m,2))
        if k==6.:
            u[0]=u[1]
        t=rng.normal(size=(n,2))
        b=rng.uniform(5.,180.,m)
        fn=Rate(n,u,b,k,1.,32)
        f,g=fn(t)
        value.append(abs(f-sum_rate(t,u,b,k,1.,32)))
        for j in range(2):
            p=rng.normal(size=t.shape)
            p/=np.linalg.norm(p)
            step=8.e-6
            def at(r):
                return sum_rate(t+step*r*p,u,b,k,1.,32)
            slope=(8.*(at(1.)-at(-1.))-at(2.)+at(-2.))/(12.*step)
            err=abs(slope-g@p.ravel())
            derivatives.append(err)
            relative.append(err/max(1.,np.linalg.norm(g)))
    for n,m in [(3,3),(4,3),(6,5)]:
        Z=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m))
        W=Z+Z.conj().T
        Q=np.linalg.qr(Z)[0]
        for d in (np.ones(m),np.arange(1,m+1),np.array([1.]*(m-1)+[60.])):
            C=(Q*d)@Q.conj().T
            step=2.e-5
            G=np.stack([C+step*j*W for j in (-2,-1,0,1,2)])
            h,D=projection_gradient(n,G,0)
            measure=(8.*(h[3]-h[1])-h[4]+h[0])/(12.*step)
            gram.append(abs(measure-np.vdot(D[2],W).real))
    out=dict(absolute_value=float(max(value)),absolute_gradient=float(max(derivatives)),
             scaled_gradient=float(max(relative)),gram_gradient=float(max(gram)),
             cases=len(value),directions=len(derivatives),matrix_checks=len(gram))
    require(max(value)<1.e-9 and max(relative)<2.e-6 and max(gram)<1.e-7,str(out))
    return out


if __name__=='__main__':
    print(checks())
