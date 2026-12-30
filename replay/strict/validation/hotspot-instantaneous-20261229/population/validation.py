"""Finite quadrature and scalar checks of the power and phase inequalities."""
from directions import *
import itertools


def cubature(u,n):
    # One feed, five complex variables in each test. Each real component
    # matches all Gaussian moments through degree five exactly.
    need(u+u*n+n==5,'cubature size')
    vals=np.array([-math.sqrt(1.5),0.,math.sqrt(1.5)])
    prob=np.array([1,4,1])/6.
    idx=np.indices((3,)*10).reshape(10,-1).T
    weights=prob[idx].prod(axis=1)
    z=vals[idx[:,:5]]+1j*vals[idx[:,5:]]
    mu=np.array([.3-.7j,-.2+.1j,.8+.9j,-.4-.6j,.12+.45j])
    v=np.array([.03,1.4,.9,.026,.31])
    v0=mu+z*np.sqrt(v)
    q={};t={};p=0
    for k,rows,cols in [('direct',u,1),('ground',u,n),('matrix',n,1)]:
        stop=p+rows*cols
        q[k+'_mean']=mu[p:stop].reshape(rows,cols)
        q[k+'_variance']=v[p:stop].reshape(rows,cols)
        t[k]=v0[:,p:stop].reshape(-1,rows,cols)
        p=stop
    T=np.array([[.71,.3+.13j],[.3-.13j,.9]])[:u,:u]
    def energy(X):
        return np.einsum('ni,ij,nj->n',X.conj(),T,X).real
    s=stats(q)
    lin,quad=shape_terms(s,T)
    D=t['direct'][:,:,0]
    B=t['ground']*t['matrix'][:,None,:,0]
    rho=.37
    z0=energy(D)
    z1=z0+rho*rho*sum(energy(B[:,:,j])for j in range(n))
    a=np.stack([np.einsum('ni,ij,nj->n',D.conj(),T,B[:,:,j])for j in range(n)])
    w=z1+2*rho*np.sum(abs(a),axis=0)
    if n>1:w+=2*rho*rho*abs(np.einsum('ni,ij,nj->n',B[:,:,0].conj(),T,B[:,:,1]))
    moment=lambda x:np.array([weights@x,weights@(x*x)])
    random=np.zeros(2)
    peak=np.zeros_like(weights)
    count=3**n
    for k in itertools.product(range(3),repeat=n):
        x=np.exp(2j*np.pi*np.array(k)/3)
        y=energy(D+rho*(B@x))
        peak=np.maximum(peak,y)
        random+=moment(y)/count
    need((peak-w).max()<=1.e-10,'unit phase triangle')
    error=[]
    for mode,r in [('direct',moment(z0)),('random',random),('free',moment(w))]:
        m,sd=(v.item()for v in law(lin[None,:],quad[None,:],n,rho,mode))
        observed=math.sqrt(r[1]-r[0]**2)
        if mode=='free':
            need(m>=r[0]-1.e-10 and sd>=observed-1.e-10,'envelope')
        else:
            error.extend([abs(m-r[0]),abs(sd-observed)])
    need(max(error)<1.e-11 and abs(weights.sum()-1.)<1e-13,'finite cubature')
    return dict(users=u,paths=n,channel_nodes=len(z),phases=count,moment_error=max(error),
                triangle_margin=float(np.min(w-peak)),mean_slack=m-r[0],sd_slack=sd-observed)


def scalar_checks():
    x=np.r_[0.,np.geomspace(1.e-6,1.e6,241)]
    y=np.geomspace(5.,1.e6,100)
    g=np.zeros_like(x);t=x>1
    g[t]=np.log(x[t])-1.+1./x[t]
    margin=(np.log(y)-2.+2./y+(x[:,None]*(y-1.)/y**2))-g[:,None]
    need(margin.min()>=-1.e-12,'supporting lines')
    alloc=np.geomspace(1.e-7,5.,211)
    error=g[:,None]+alloc-np.log1p(x[:,None]*alloc)
    need(error.min()>=-1.e-12,'power relaxation')
    return dict(support_checks=int(margin.size),price_checks=int(error.size),support_min=float(margin.min()),
             price_min=float(error.min()),quadrature=[cubature(1,2),cubature(2,1)])
