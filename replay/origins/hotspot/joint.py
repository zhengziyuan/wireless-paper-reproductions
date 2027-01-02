"""Joint share/angle ascent with a separate inverse Hessian per channel."""
import numpy as np
from channel import need,combine
from instant_solver import evaluate,downlink,residuals,mv,dot,norm2,simplex

# Square-root shares remain nonnegative after squaring and normalization.
# The power gap is still measured on the original simplex.
SCALE=.14


def transform(x,u):
    z=x[:,:u]
    weights=z*z
    s=weights/weights.sum(axis=1)[:,None]
    return s,x[:,u:]


def gradient(x,s,y):
    z=x[:,:s.shape[1]]
    proj=y['gs']-dot(y['gs'],s)[:,None]
    return np.column_stack((2*z*proj/norm2(z)[:,None],y['gp']))


def update(A,dx,dy):
    # BFGS on the negative rate, restricted to steps of positive curvature.
    den=dot(dx,dy)
    good=den>np.maximum(1.e-17,1.e-9*np.sqrt(norm2(dx)*norm2(dy)))
    if np.any(good):
        d=dx[good]
        g=dy[good]
        h=A[good]
        b=mv(h,g)
        r=d/den[good,None]
        t=(.5*(den[good]+dot(g,b)))[:,None]*r-b
        change=r[:,:,None]*t[:,None,:]
        A[good]=h+change+change.transpose(0,2,1)
    return A


def joint(H,G,B,angles,base,iterations=120,tolerance=1.e-5,initial=None,evaluate=evaluate):
    n,u,m=B.shape
    # Coordinates put comparable angular and power motions on a similar scale.
    x=np.column_stack((np.full((n,u),1./np.sqrt(u)/SCALE),angles))
    if initial is not None:
        need(initial.shape==(n,u) and np.min(initial)>=0. and np.max(abs(initial.sum(axis=1)-1.))<1.e-9,
             'initial shares')
        x[:,:u]=np.sqrt(initial)/SCALE
    s,theta=transform(x,u)
    obs=evaluate(H,G,B,theta,s,base)
    g=gradient(x,s,obs)
    total=obs['rate']
    path=np.zeros((n,iterations+1))
    path[:,0]=total
    unit=np.eye(u+m)
    A=np.tile(unit,(n,1,1))
    work=np.ones(n,int);outer=np.zeros(n,int);blocked=np.zeros(n,bool)
    restarts=np.zeros(n,int)
    for it in range(1,iterations+1):
        gap,phase=residuals(obs,s,True)
        ids=np.flatnonzero(((gap>tolerance)|(phase>tolerance))&~blocked)
        path[:,it]=total
        if not len(ids):
            path[:,it:]=total[:,None]
            break
        outer[ids]+=1
        d=mv(A[ids],g[ids])
        # Avoid taking a long turn around a circle when curvature is small.
        dx_scale=np.maximum(1.,np.max(abs(d[:,u:]),axis=1)/np.pi)
        dx_scale=np.maximum(dx_scale,2*np.sqrt(norm2(d[:,:u])/norm2(x[ids,:u])))
        d/=dx_scale[:,None]
        gain=dot(g[ids],d)
        need(np.all(gain>=-1.e-10),'nonnegative directional derivative')
        # An almost-zero share can be stationary in square-root coordinates.
        # A direct projected step tests all such excluded streams again.
        rescue=(gap[ids]>tolerance)&(np.max(abs(g[ids]),axis=1)<1.e-5)
        if np.any(rescue):
            restarts[ids[rescue]]+=1
            A[ids[rescue]]=unit
        for line in range(26):
            trial=x[ids]+d
            if np.any(rescue):
                r=ids[rescue]
                current=s[r]
                proposal=simplex(current+(.5**line/u**2)*obs['gs'][r])
                sign=np.where(x[r,:u]<0.,-1.,1.)
                trial[rescue,:u]=sign*np.sqrt(proposal)/SCALE
                trial[rescue,u:]=x[r,u:]
                gain[rescue]=dot(obs['gs'][r],proposal-current)
            ns,na=transform(trial,u)
            other=evaluate(H[ids],G[ids],B[ids],na,ns,base[ids],True,obs['p'][ids])
            work[ids]+=1
            accepted=other['rate']>=total[ids]+1.e-4*np.maximum(0.,gain)
            if accepted.any():
                ok=ids[accepted]
                ng=gradient(trial,ns,other)
                dx=trial[accepted]-x[ok];dy=g[ok]-ng[accepted]
                A[ok]=update(A[ok],dx,dy)
                x[ok]=trial[accepted]
                s[ok]=ns[accepted];g[ok]=ng[accepted]
                for key,z in obs.items():
                    if key!='steps':z[ok]=other[key][accepted]
                path[ok,it]=total[ok]
            ids=ids[~accepted]
            if not len(ids):break
            d=d[~accepted]*.5;gain=gain[~accepted]*.5
            rescue=rescue[~accepted]
        blocked[ids]=True
    s,theta=transform(x,u)
    W,rates,margin,power=downlink(combine(H,G,B,theta),obs,16-u)
    gap,ang=residuals(obs,s,True)
    stopped=(ang<=tolerance)&(gap<=tolerance)&~blocked
    need(np.all(np.diff(path,axis=1)>=0)and max(abs(path[:,-1]-rates.sum(axis=1)))<1.e-7,'monotone return')
    return dict(rates=rates,power=power,margin=margin,angle=ang,gap=gap,W=W,theta=theta,weights=s,prices=obs['p'],
                stopped=stopped,path=path,evaluations=work,blocked=blocked,steps=outer,restarts=restarts)
