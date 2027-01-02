"""Exact ordered scheduling for hard and smoothed weakest-user scores.

The length budget is inclusive and counts both legs to the home stop.
A separate exhaustive test checks all paths, including ties, on small grids.
"""
from source import np,need
from route import geometry, length, recover, solve, LIMIT


def hard(values,budget):
    """Largest bottleneck at this budget, then a shortest visit sequence."""
    d=geometry(values)
    v,_=solve(values,[budget])
    choice=np.asarray(recover(values,v[0],d))
    need(length(choice,d)<=budget,'hard schedule')
    return float(v[0]),choice


def spread(cost):
    """Minimum previous penalty after moving any Manhattan distance.

    cost[b,i,j] stores the best penalty given AT MOST b moves to reach
    (i,j). One step can transfer the value at b-1 to an adjacent cell
    at b. Every shortest rectilinear path has a vertical-then-horizontal
    representative. Forward and backward scans suffice on each axis.
    """
    z=cost.copy()
    _,h,w=z.shape
    for i in range(1,h):
        np.minimum(z[1:,i],z[:-1,i-1],out=z[1:,i])
    for i in range(h-2,-1,-1):
        np.minimum(z[1:,i],z[:-1,i+1],out=z[1:,i])
    for i in range(1,w):
        np.minimum(z[1:,:,i],z[:-1,:,i-1],out=z[1:,:,i])
    for i in range(w-2,-1,-1):
        np.minimum(z[1:,:,i],z[:-1,:,i+1],out=z[1:,:,i])
    return z


def cheapest(penalty,budget):
    """Minimum additive cost with the same route constraint."""
    k,h,w=penalty.shape
    pos=np.arange(h*w)
    d=geometry(penalty)
    b=np.arange(budget+1)[:,None,None]
    trail=[np.where(d[0].reshape(h,w)<=b,penalty[0],np.inf)]
    for line in penalty[1:]:
        trail.append(spread(trail[-1])+line)
    end=0
    path=[]
    for i in range(k-1,-1,-1):
        left=budget-d[:,end]
        v=trail[i].reshape(-1,h*w)[np.maximum(left,0),pos]
        choice=int(np.argmin(np.where(left>=0,v,np.inf)))
        if i==k-1:
            target=float(v[choice])
        need(left[choice]>=0 and np.isfinite(v[choice]),'reachable')
        path.append(choice)
        budget=int(left[choice])
        end=choice
    path=np.array(path[::-1])
    cost=penalty.reshape(k,-1)[np.arange(k),path].sum()
    need(d[end,0]<=budget and abs(cost-target)<1.e-10*max(1.,abs(target)),
         'minimum cost traceback')
    return target,path


def soft(values,budget,tau,floor=None):
    """Largest log-sum-exp approximation over feasible paths.

    Centre the exponential at the true bottleneck. A best hard path
    costs at most K after centring. Entries strictly above K can never
    be needed. Use extra headroom to handle representational ties.
    """
    if floor is None:
        floor=hard(values,budget)[0]
    k=len(values)
    need(tau>0 and np.isfinite(values).all(),'positive temperature')
    cost=np.exp(np.minimum((floor-values)/tau,np.log(k+1.)))
    v,r=cheapest(cost,budget)
    need(1.-1.e-8<=v<=k+1.e-8,'centred cost')
    return float(floor-tau*np.log(v)),r


def support(allowed,dist,budget):
    """All user/stop pairs occurring in at least one feasible round trip."""
    k,m=allowed.shape
    pre=np.empty((k,m),int)
    post=np.empty_like(pre)
    pre[0]=np.where(allowed[0],dist[0],LIMIT)
    post[-1]=np.where(allowed[-1],dist[0],LIMIT)
    for i in range(1,k):
        pre[i]=np.where(allowed[i],(pre[i-1][:,None]+dist).min(0),LIMIT)
        post[-1-i]=np.where(allowed[-1-i],(post[-i][:,None]+dist).min(0),LIMIT)
    return pre+post<=budget


def tests(seed=742):
    import itertools
    rng=np.random.default_rng(seed)
    count=0
    for k,h,w in [(3,2,3),(4,2,2),(3,3,1),(3,1,4),(1,1,2)]:
        paths=np.array(list(itertools.product(range(h*w),repeat=k)),int)
        reference=np.zeros((k,h,w))
        d=geometry(reference)
        costs=np.array([length(p,d) for p in paths])
        for r in range(4):
            z=(rng.integers(0,6,size=k*h*w).astype(float) if r%2
               else rng.uniform(0.,12.,k*h*w)).reshape(k,h,w)
            exact=z.reshape(k,-1)[np.arange(k),paths]
            for budget in range(int(costs.max())+1):
                ok=costs<=budget
                q=exact[ok]
                m=q.min(axis=1).max()
                value,route=hard(z,budget)
                need(m==value and length(route,d)<=budget,'hard optimum')
                for tau in (.8,.03,.0001):
                    v,p=soft(z,budget,tau,value)
                    oracle=(-tau*np.logaddexp.reduce(-q/tau,axis=1)).max()
                    need(abs(v-oracle)<1.e-10 and length(p,d)<=budget,
                         'smoothing optimum')
                subset=np.zeros((k,h*w),bool)
                use=paths[ok][np.min(q,axis=1)>=m]
                subset[np.arange(k),use]=True
                need(np.array_equal(subset,support(z.reshape(k,-1)>=m,d,budget)),
                     'all accessible ties')
                count+=1
    return count


if __name__=='__main__':
    print(tests(),'exhaustive schedule tests')
