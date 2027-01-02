"""Local change bounds that consider all feasible routes, including ties.

F(x) = max_r min_i f_i(x,r_i). For a Euclidean angle ball of radius R
each smooth power is below its tangent plus 2 K R^2 / M. First eliminate
stops that cannot reach the nominal floor in this ball. Then take the
exact forward/backward path support on the surviving graph. Any user
whose stop is now forced contributes a common upper test to every
potentially improving schedule. Dual simplex weights on these users
keep cancellation between their gradients.
"""
from visit_model import np,need,length,dual
from schedule import support

RADIUS=1.e-4
TOL=1.e-6
BUFFER=2.e-10


def support_cost(v,x,budget,choice,radius=RADIUS):
    table=v.table(x).reshape(v.k,-1)
    m=float(table[v.target,choice].min())
    # ||grad|| <= 2*scale*|field|*sqrt(M+N)
    gradient=2*np.sqrt(np.maximum(table,0.)*(v.scale*v.size))
    error=2.*v.k/v.m*radius**2
    possible=table+radius*gradient+error
    allowed=support(possible+BUFFER>=m,v.dist,budget)
    need(length(choice,v.dist)<=budget and allowed[v.target,choice].all(),'original route')
    unique=allowed.sum(axis=1)==1
    # This independent-user bound is valid even if no pair is forced.
    relaxed=float(np.min(np.max(np.where(allowed,possible,-np.inf),axis=1)))-m+BUFFER
    return m,error,allowed,unique,relaxed


def check(v,x,budget,path,stats,radius=RADIUS):
    choice=np.asarray(path,int)
    m,error,allowed,unique,upper=support_cost(v,x,budget,choice,radius)
    f,J=v.gradient(x,choice)
    w=np.asarray(stats['multipliers'])*unique
    def evaluate(w):
        if w.sum()==0.:
            return np.inf
        w=w/w.sum()
        return float(w@(f-m)+radius*np.linalg.norm(w@J)+error+BUFFER)
    if np.any(unique):
        upper=min(upper,evaluate(w))
        if upper>TOL:
            A=J[unique]
            subset=np.zeros(v.k)
            subset[unique]=dual(A@A.T,(f[unique]-m)/max(1.,float(np.max(f))))
            if np.min(subset)>=0.:
                w=subset if evaluate(subset)<evaluate(w) else w
                upper=min(upper,evaluate(subset))
    if w.sum()>0:
        w/=w.sum()
    need(np.isfinite(upper) and upper>=-1.e-10 and w.min()>=0.,'local bound')
    return dict(radius=radius,viable=int(allowed.sum()),forced=int(unique.sum()),
                upper=max(0.,upper),passed=bool(upper<=TOL),weights=w.tolist())


def challenger(v,x,budget,path,stats):
    """Find a near-best alternative that can change a weighted user."""
    from schedule import recover
    choice=np.asarray(path,int)
    _,_,allowed,unique,_=support_cost(v,x,budget,choice)
    w=np.asarray(stats['multipliers'])
    for i in np.argsort(-w,kind='stable'):
        if w[i]<1.e-10:
            break
        if not unique[i]:
            options=allowed.copy()
            options[i,choice[i]]=False
            r=np.asarray(recover(options.reshape(v.k,v.h,v.w).astype(float),1.,v.dist))
            need(length(r,v.dist)<=budget and r[i]!=choice[i],'alternate route')
            return r
    return None
