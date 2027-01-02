"""Check inverse Laplace acceleration independently of the new controls."""
import numpy as np
from rate_gradient import Rate,projection_gradient
from contour import moments,FastRate
from projector import sum_rate
from rician import require


def compare():
    rng=np.random.default_rng(810926)
    err=[];coarse=[];examples=[]
    for n,m in ((2,1),(5,3),(5,5),(6,5),(8,4),(8,7)):
        Z=rng.normal(size=(m,m))+1j*rng.normal(size=(m,m))
        Q=np.linalg.qr(Z)[0]
        f=np.geomspace(1.e-8,1.e5,m)
        D=np.array([np.zeros(m),np.ones(m),np.arange(m),f,
                    np.r_[np.zeros(m-1),15000.],np.full(m,1.e-4),
                    np.r_[0.,np.full(m-1,40.)],np.full(m,250.),
                    np.r_[1.,np.full(m-1,1.+1.e-11)]])
        G=(Q[None]*D[:,None,:])@Q.conj().T
        for i in sorted({0,m-1}):
            a,M=projection_gradient(n,G,i)
            b,N=moments(n,G,i)
            q,R=moments(n,G,i,.051)
            s,T=moments(n,G,i,.10)
            coarse.append([np.max(abs(s-a)),np.max(abs(T-M))])
            examples.append([n,m,int(i),int(np.argmax(np.max(abs(T-M),axis=(1,2))))])
            e=moments(n,G,i,full=False)
            for j in range(len(D)):
                err.append([abs(a[j]-b[j]),np.max(abs(M[j]-N[j])),
                            abs(q[j]-b[j]),np.max(abs(R[j]-N[j])),abs(e[j]-b[j])])
    rates=[]
    for n,m,k in ((6,5,1.e-2),(6,5,100.),(6,5,1000.),(4,4,3.),(4,1,0.)):
        u=rng.normal(size=(m,2))
        t=rng.normal(size=(n,2))
        b=rng.uniform(10.,140.,m)
        fn=FastRate(n,u,b,k,1.,36)
        y,g=fn(t)
        x,v=Rate(n,u,b,k,1.,36)(t)
        d=rng.normal(size=t.shape)
        d/=np.linalg.norm(d)
        step=2.e-5
        def at(a):
            return sum_rate(t+step*a*d,u,b,k,1.,36)
        slope=(8.*(at(1.)-at(-1.))-at(2.)+at(-2.))/(12.*step)
        rates.append([abs(y-x),np.max(abs(g-v))/max(1.,np.linalg.norm(v)),
                      abs(slope-g@d.ravel())/max(1.,np.linalg.norm(g))])
    ans=dict(matrices=len(err),coarse=np.max(coarse,axis=0).tolist(),worst=examples[int(np.argmax(np.array(coarse)[:,1]))],errors=np.max(err,axis=0).tolist(),
             layouts=len(rates),rates=np.max(rates,axis=0).tolist())
    require(max(ans['errors'])<5.e-9 and max(ans['rates'][:2])<2.e-8 and
            ans['rates'][2]<1.e-6,str(ans))
    return ans


if __name__=='__main__':
    print(compare())
