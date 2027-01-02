"""Supplement the local search by tracing every guard and physical boundary."""
import numpy as np
from scipy.ndimage import maximum_filter
from moving_peaks import Moving,RAD,optimize_angles,geometry,free_coordinates,LOC
from peak_model import CUT,REG,need


class EdgeSearch(Moving):
    def __init__(self,slots):
        super().__init__(slots,121,121)
        self.fallback=0
        self.screened=0

    def seed_candidates(self,w):
        height=abs(self.probe@w.T).T
        # Include all interior discrete peaks, all one-dimensional edge
        # peaks, and all corners. The extra line searches constrain only
        # the angular coordinate fixed at each edge.
        keys=[];who=[];where=[]
        for k,grid,box in self.rect:
            for side,edge in enumerate((grid,grid[0],grid[-1],grid[:,0],grid[:,-1])):
                b=box.copy()
                if side==1:b[3]=b[1]
                if side==2:b[1]=b[3]
                if side==3:b[2]=b[0]
                if side==4:b[0]=b[2]
                z=height[k,edge]
                j=edge[z>=maximum_filter(z,3,mode='nearest')]
                keys.extend(j.tolist());who.extend([k]*len(j));where.extend([b]*len(j))
        keys=np.array(keys,int);who=np.array(who,int)
        score=height[who,keys]
        top=np.zeros(len(w))
        np.maximum.at(top,who,score)
        use=score>=.78*top[who]
        return who[use],self.q[keys[use]],np.asarray(where)[use],top

    def rivals(self,w,signal,mu,order):
        owner,start,box,top=self.seed_candidates(w)
        q,f,g,H,free,error,least=optimize_angles(start,w[owner].reshape(-1,20,20),
                                                box[:,:2],box[:,2:])
        # Keep the true boundary KKT test separate from the artificial
        # coordinate restriction used to seed all edge searches.
        for k,_,b in self.rect:
            ids=(owner==k)&np.all((q>=b[:2]-1.e-11)&(q<=b[2:]+1.e-11),axis=1)
            if np.any(ids):
                useful=free_coordinates(q[ids],g[ids],b[:2],b[2:])
                error[ids]=np.maximum(error[ids],np.max(abs(g[ids]*useful),axis=1))
        ok=(error<=1.e-5)&(least>0.)
        # A coarse witness is used if a local solution cannot even account
        # for the stronger sample. The final bound uses subdivision instead.
        hi=np.zeros(len(w))
        np.maximum.at(hi,owner[ok],np.exp(.25*f[ok]))
        needed=hi<top-1.e-7
        self.screened+=len(w)
        if needed.any():
            self.fallback+=int(needed.sum())
            for k in np.flatnonzero(needed):
                ids=np.flatnonzero(owner==k)
                angles=start[ids]
                u=geometry(angles)[0]
                levels=abs(np.exp(1j*(u@LOC.T))@w[k])
                m=int(np.argmax(levels));i=ids[m]
                q[i]=angles[m];f[i]=4.*np.log(levels[m])
                ok[i]=True
                free[i]=False
                least[i]=0.;error[i]=1.e3
        # The same maximum can be approached from several box interiors.
        # Merge coincident directions before constructing the positive dual.
        candidate=np.flatnonzero(ok)
        _,order0=np.unique(np.column_stack((owner[candidate],np.round(q[candidate],7))),
                           axis=0,return_index=True)
        ii=candidate[order0]
        ratio=np.log(signal[owner])-np.logaddexp(f,np.log(REG))
        selected=ii[ratio[ii]<=ratio[ii].min()+mu*CUT]
        owner=owner[selected];q=q[selected]
        info=dict(index=np.full(len(q),-1),angles=q/RAD,
                  angular_error=error[selected],angular_curvature=least[selected])
        if order:
            u,D,_=geometry(q)
            info['field']=np.exp(1j*(u@LOC.T))*w[owner]
            info.update(q=q,D=D,g=g[selected],H=H[selected],free=free[selected],owner=owner)
        need(len(owner)>0,'edge-aware rival selection')
        return owner,ratio[selected],info
