"""Power-normalized prices remain bounded even without a finite-power solution."""
from downlink import Design,USERS,FEEDS,np,adj,need,hermitian


def stationary(problem,start=None,end=1.e-10):
    n=len(problem.user)
    if start is None:
        p=np.ones(n)/n
    else:
        need(np.all(start>0.),'initial prices')
        p=start/start.sum()
    eye=np.eye(FEEDS)
    def potential(p,t):
        L=np.linalg.cholesky((t-1.)*eye+problem.slack(p))
        return L,np.log(p).sum()+2.*np.log(L.diagonal(axis1=1,axis2=2).real).sum()
    t=1.-float(np.linalg.eigvalsh(problem.slack(p)).min())+.5
    L,h=potential(p,t)
    history=[]
    schedule=[.025]
    while schedule[-1]>end*1.000001:
        schedule.append(max(.2*schedule[-1],end))
    for mu in schedule:
        reason='budget'
        for iteration in range(56):
            # Use relative perturbations in p and an absolute one in t.
            S=np.empty((n+1,FEEDS,FEEDS),complex)
            H=np.eye(n+1)
            H[-1,-1]=0.
            g=np.ones(n+1)
            g[-1]=-1./mu
            for k,T in enumerate(np.linalg.inv(L)):
                S[:-1]=(problem.D[k]*p)[:,None,None]*(T@problem.C@adj(T))
                S[-1]=T@adj(T)
                g+=S.trace(axis1=1,axis2=2).real
                B=S.view(float).reshape(n+1,-1)
                H+=B@B.T
            H*=mu
            g*=mu
            scale=np.sqrt(H.diagonal())
            a=np.r_[p,0.]/scale
            B=np.zeros((n+2,n+2))
            B[:-1,:-1]=H/scale[:,None]/scale[None,:]
            B[-1,:-1]=B[:-1,-1]=a/np.linalg.norm(a)
            delta=np.linalg.solve(B,np.r_[g/scale,0.])[:-1]/scale
            gain=float(g@delta)
            if gain<max(2.e-16,mu*1.e-10):
                reason='small'
                break
            step=min(1.,.97/max(1.e-12,-float(delta[:-1].min())))
            for trial in range(36):
                q=p*(1.+step*delta[:-1])
                q/=q.sum()
                x=t+step*delta[-1]
                try:
                    R,new=potential(q,x)
                except np.linalg.LinAlgError:
                    pass
                else:
                    if t-x+mu*(new-h)>.02*step*gain:
                        p,t,L,h=q,x,R,new
                        break
                step*=.5
            else:
                reason='resolution'
                break
        history.append([mu,iteration+1,float(t),gain,reason])
    # Recompute the objective, ignoring the reported interior variable.
    # The eigenvalue upper is valid at any point on the price simplex.
    S=-np.einsum('kij,i->kj',problem.terms,p).reshape(USERS,FEEDS,FEEDS)
    e,U=np.linalg.eigh(hermitian(S))
    high=float(e[:,-1].max())+5.e-10
    return p,U[:,:,-1].T,high,e,history
