"""Resolve local maxima of each continuous rival pattern before a phase step.

A final, independent subdivision test bounds the supremum. The local search
is used to propose phases and angular witnesses, never as a sector bound.
"""
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.optimize import minimize
from peak_model import Grid,CUT,REG,N,SIZE,need,pull
from off_grid import LOC,OFFSETS,rectangles

RAD=np.pi/180.


def geometry(q):
    a,t=q.T
    e=np.column_stack((np.cos(a),np.sin(a)))
    u=e*np.sin(t)[:,None]; v=e*np.cos(t)[:,None]
    J=np.stack((np.column_stack((-u[:,1],u[:,0])),v),axis=1)
    mixed=np.column_stack((-v[:,1],v[:,0]))
    return u,J,mixed


def moments(q,v,order=True):
    """Return log echo and angular derivatives in radians."""
    u,J,mixed=geometry(q)
    X=np.exp(1j*u[:,:1]*OFFSETS)
    Y=np.exp(1j*u[:,1:]*OFFSETS)
    product=v@Y[:,:,None]
    row=X*product[:,:,0]
    F=row.sum(axis=1)
    signal=4.*np.log(np.maximum(abs(F),1.e-100))
    if not order:return signal
    need(np.min(abs(F))>1.e-8,'local angular field')
    col=Y*(X[:,None,:]@v)[:,0]
    means=np.column_stack((row@OFFSETS,col@OFFSETS))/F[:,None]
    m=np.einsum('nai,ni->na',J,means)
    g=-4.*m.imag
    second=np.empty((len(F),2,2),complex)
    second[:,0,0]=row@(OFFSETS**2)
    second[:,1,1]=col@(OFFSETS**2)
    xy=(X*OFFSETS)*(v@(Y*OFFSETS)[:,:,None])[:,:,0]
    second[:,0,1]=second[:,1,0]=xy.sum(axis=1)
    second/=F[:,None,None]
    H=4.*(m[:,:,None]*m[:,None,:]-J@second@J.swapaxes(1,2)).real
    # Second directional derivatives of the angular unit vector.
    curvature=4.*np.sum(u*means,axis=1).imag
    H[:,0,0]+=curvature;H[:,1,1]+=curvature
    cross=-4.*np.sum(mixed*means,axis=1).imag
    H[:,0,1]+=cross;H[:,1,0]+=cross
    return signal,g,H


def free_coordinates(q,g,lo,hi):
    return ~(((q<=lo+1.e-12)&(g<=0.))|((q>=hi-1.e-12)&(g>=0.)))


def restrict(B,available):
    mask=available.astype(float)
    return B*(mask[:,:,None]*mask[:,None,:])+np.eye(2)*(1.-mask)[:,:,None]


def recheck(q,g,H,lo,hi):
    free=free_coordinates(q,g,lo,hi)
    gp=np.max(abs(g*free),axis=1)
    least=np.linalg.eigvalsh(restrict(-H,free))[:,0]
    return gp,least,free


def optimize_angles(x,v,lo,hi):
    """Projected Newton updates with a small bounded fallback search."""
    q=x.copy()
    active=np.arange(len(x))
    for _ in range(14):
        if not len(active):break
        s=q[active];A=v[active];low=lo[active];high=hi[active]
        f,g,H=moments(s,A)
        error,least,free=recheck(s,g,H,low,high)
        mask=error>1.e-10
        if not np.any(mask):break
        active=active[mask]
        s,A,low,high,f,g,H,free,least=(z[mask]for z in (s,A,low,high,f,g,H,free,least))
        B=restrict(-H,free)+np.eye(2)*np.maximum(0.,.5-least)[:,None,None]
        delta=np.linalg.solve(B,(g*free)[:,:,None])[:,:,0]
        delta/=np.maximum(1.,np.max(abs(delta),axis=1,keepdims=True)/(.05))
        proposal=np.clip(s+delta,low,high)
        stalled=(g*(proposal-s)).sum(axis=1)<=0.
        if np.any(stalled):
            denom=np.maximum(1.,np.linalg.norm(H,axis=(1,2)))
            proposal[stalled]=np.clip(s+g/denom[:,None],low,high)[stalled]
        rest=np.arange(len(s))
        for _ in range(12):
            if not len(rest):break
            test=proposal[rest]
            inc=moments(test,A[rest],False)-f[rest]
            slope=(g[rest]*(test-s[rest])).sum(axis=1)
            success=inc>=1.e-4*slope-2.e-14
            q[active[rest[success]]]=test[success]
            rest=rest[~success]
            proposal[rest]=.5*(proposal[rest]+s[rest])
    f,g,H=moments(q,v)
    error,least,_=recheck(q,g,H,lo,hi)
    for k in np.flatnonzero((error>1.e-7)|(least<1.e-8)):
        def func(z):
            score,grad,_=moments(z[None,:],v[k:k+1])
            return -score[0],-grad[0]
        ans=minimize(func,x[k],method='L-BFGS-B',jac=True,bounds=list(zip(lo[k],hi[k])),
            options=dict(maxiter=80,gtol=1.e-11,ftol=1.e-15,maxls=36))
        if -ans.fun>=f[k]-1.e-12:q[k]=ans.x
    f,g,H=moments(q,v)
    error,least,free=recheck(q,g,H,lo,hi)
    return q,f,g,H,free,error,least


class Moving(Grid):
    def __init__(self,slots,az_count=61,polar_count=41):
        super().__init__(slots)
        self.mode='sector'
        self.shape=(polar_count,az_count)
        a=np.linspace(0.,90.,az_count);p=np.linspace(30.,70.,polar_count)
        need((az_count-1)%4==0 and (polar_count-1)%4==0,'guard boundaries on grid')
        self.q=np.array(np.meshgrid(a,p)).reshape(2,-1).T*RAD
        u=geometry(self.q)[0]
        self.probe=np.exp(1j*(u@LOC.T))
        self.rect=[]
        for k,target in enumerate(self.points):
            for box in rectangles(*target):
                lo,hi=box[:2],box[2:]
                mask=np.all((self.q>=lo-1.e-12)&(self.q<=hi+1.e-12),axis=1)
                ny=np.sum(np.any(mask.reshape(self.shape),axis=1))
                idx=np.flatnonzero(mask).reshape(ny,-1)
                self.rect.append((k,idx,box))

    def starts(self,w):
        strength=abs(self.probe@w.T).T
        all_id=[];all_k=[];bounds=[]
        # Every guard edge is explicitly in a box. Searching boxes separately
        # catches extrema on either side of a re-entrant corner.
        for k,idx,box in self.rect:
            data=strength[k,idx]
            local=data>=maximum_filter(data,size=3,mode='nearest')
            j=idx[local]
            all_id.extend(j.tolist())
            all_k.extend([k]*len(j))
            bounds.extend([box]*len(j))
        k=np.array(all_k,int);j=np.array(all_id,int)
        score=strength[k,j]
        peak=np.zeros(len(w));np.maximum.at(peak,k,score)
        use=score>=.74*peak[k]
        return k[use],self.q[j[use]],np.asarray(bounds)[use]

    def rivals(self,w,signal,mu,order):
        owner,start,box=self.starts(w)
        v=w[owner].reshape(-1,20,20)
        q,f,g,H,free,error,least=optimize_angles(start,v,box[:,:2],box[:,2:])
        level=np.log(signal[owner])-np.logaddexp(f,np.log(REG))
        # Internal edges between boxes are not physical sector limits.
        # A peak must be stationary from each incident allowed rectangle.
        for k,_,b in self.rect:
            ids=(owner==k)&np.all((q>=b[:2]-1.e-12)&(q<=b[2:]+1.e-12),axis=1)
            if np.any(ids):
                tangent=free_coordinates(q[ids],g[ids],b[:2],b[2:])
                error[ids]=np.maximum(error[ids],np.max(abs(g[ids]*tangent),axis=1))
        ok=(error<=1.e-5)&(least>0.)
        need(len(np.unique(owner[ok]))==len(signal),'at least one maximum per target')
        # Identical stationary angles can be reached from adjacent boxes.
        _,index=np.unique(np.column_stack((owner,np.round(q,8))),axis=0,return_index=True)
        index=index[ok[index]&(level[index]<=level[ok].min()+mu*CUT)]
        need(len(index)>0,'active continuous rival')
        error=error[index];least=least[index]
        owner=owner[index];q=q[index]
        info=dict(index=np.full(len(index),-1),angles=q/RAD,box=box[index],
                  angular_error=error,angular_curvature=least)
        if order:
            u,D,_=geometry(q)
            Z=np.exp(1j*(u@LOC.T))*w[owner]
            info['field']=Z
            info.update(q=q,D=D,g=g[index],H=H[index],free=free[index],owner=owner)
        return owner,level[index],info

    def motion(self,weights,info,H):
        # The rival angle is itself optimized. Eliminate its free tangent
        # coordinates using the Schur complement of the negative curvature.
        own=info['owner']
        g=info['g'];h=info['H'];avail=info['free']
        Z=info['field']
        f=Z.sum(axis=1)
        rho=abs(f)**4/(abs(f)**4+REG)
        z=Z/f[:,None]
        wave=info['D']@LOC.T
        mean=np.einsum('nij,nj->ni',wave,z)
        mixed=4.*(z[:,None,:]*(mean[:,:,None]-wave)).real
        mixed*=rho[:,None,None]
        mixed-=4.*(rho*(1.-rho))[:,None,None]*g[:,:,None]*z.imag[:,None,:]
        n=len(z)
        mixed=pull(mixed.reshape(2*n,N),np.repeat(self.cells[own],2,axis=0)).reshape(n,2,SIZE)
        mixed*=avail[:,:,None]
        inner=h*rho[:,None,None]+(rho*(1.-rho))[:,None,None]*g[:,:,None]*g[:,None,:]
        curv=restrict(-inner,avail)
        # Exact for strict angular maxima. Weak angular curvature is
        # regularized only in the step model and reported by the audit.
        low=np.linalg.eigvalsh(curv)[:,0]
        curv+=np.maximum(0.,1.e-5-low)[:,None,None]*np.eye(2)
        adj=np.linalg.solve(np.linalg.cholesky(curv),mixed)
        data=(np.sqrt(weights)[:,None,None]*adj).reshape(-1,SIZE)
        H+=data.T@data
