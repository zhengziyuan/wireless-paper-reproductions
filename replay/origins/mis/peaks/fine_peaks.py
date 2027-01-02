"""Oversample complex fields to seed close interior and guard-edge rivals.

Interpolation proposes directions only. All active powers and derivatives
use the physical array. Continuous post-checks use independent subdivision.
"""
import numpy as np
from scipy.ndimage import maximum_filter,maximum_filter1d
from scipy.sparse import csr_matrix
from robust_angles import EdgeSearch
from moving_peaks import RAD,moments
from peak_model import need

AZ_FACTOR=4
POLAR_FACTOR=2
EDGE_FACTOR=16


def interpolate(factor,order=12):
    """Local polynomial interpolation from 121 points, including both ends."""
    u=np.arange(120*factor+1)/factor
    start=np.clip(np.floor(u).astype(int)-order//2+1,0,121-order)
    ids=start[:,None]+np.arange(order)
    weights=np.ones_like(ids,float)
    for j in range(order):
        others=np.arange(order)!=j
        weights[:,others]*=(u-ids[:,j])[:,None]/(ids[:,others]-ids[:,j,None])
    require=np.max(abs(weights.sum(axis=1)-1.))
    need(require<1.e-10,'angular interpolator')
    rows=np.broadcast_to(np.arange(len(u))[:,None],ids.shape)
    return csr_matrix((weights.ravel(),(rows.ravel(),ids.ravel())),shape=(len(u),121))


class FineSearch(EdgeSearch):
    def __init__(self,slots,anchors):
        super().__init__(slots)
        self.anchors=np.deg2rad(np.array(anchors))
        self.az=interpolate(AZ_FACTOR)
        self.polar=interpolate(POLAR_FACTOR)
        self.line=interpolate(EDGE_FACTOR)
        self.extra_starts=0
        need(self.anchors.shape==(9,2),'initial angular witnesses')

    def seed_candidates(self,w):
        raw=(self.probe@w.T).reshape(121,121,9)
        # A tensor product gives a dense search mesh from a compact probe.
        p=(self.polar@raw.reshape(121,-1)).reshape(-1,121,9)
        t=self.az@p.transpose(1,0,2).reshape(121,-1)
        height=abs(t).reshape(-1,len(p),9).transpose(2,1,0).copy()
        # Search the four possible azimuth and polar boundaries more finely.
        ykey,xkey=(0,30,90,120),(0,30,90,120)
        polar_edges=raw[np.array(ykey)].transpose(1,0,2)
        az_edges=raw[:,np.array(xkey)]
        fixed=np.concatenate((polar_edges,az_edges),axis=1)
        dense=abs(self.line@fixed.reshape(121,-1)).reshape(-1,8,9)
        top=np.zeros(9)
        for k,idx,_ in self.rect:top[k]=max(top[k],float(abs(raw[:,:,k].ravel()[idx]).max()))
        groups=[]
        for k,idx,box in self.rect:
            row0,col0=divmod(int(idx[0,0]),121)
            row1,col1=divmod(int(idx[-1,-1]),121)
            lo=row0*POLAR_FACTOR;left=col0*AZ_FACTOR
            z=height[k,lo:row1*POLAR_FACTOR+1,left:col1*AZ_FACTOR+1]
            y,x=np.nonzero((z>.85*top[k])&(z>=maximum_filter(z,3,mode='nearest')))
            if len(y):
                xy=RAD*np.column_stack((.75*(x+left)/AZ_FACTOR,30.+(y+lo)/(3.*POLAR_FACTOR)))
                groups.append((k,np.clip(xy,box[:2],box[2:]),box))
            if hasattr(self,'supplement'):
                self.supplement(z,k,box,top[k],lo,left,groups)
            for i,b in enumerate((row0,row1,col0,col1)):
                r=box.copy()
                if i<2:
                    fixed_index=ykey.index(b)
                    start,end=col0,col1
                    r[1]=r[3]=box[2*i+1]
                else:
                    fixed_index=4+xkey.index(b)
                    start,end=row0,row1
                    r[0]=r[2]=box[2*(i-2)]
                edge=dense[start*EDGE_FACTOR:end*EDGE_FACTOR+1,fixed_index,k]
                ids=np.flatnonzero((edge>.85*top[k])&(edge>=maximum_filter1d(edge,3,mode='nearest')))
                if not len(ids):continue
                xy=np.tile(r[:2],(len(ids),1))
                if i<2:xy[:,0]=RAD*.75*(start+ids/EDGE_FACTOR)
                else:xy[:,1]=RAD*(30.+(start+ids/EDGE_FACTOR)/3.)
                groups.append((k,np.clip(xy,r[:2],r[2:]),r))
                self.extra_starts+=len(ids)
            q=self.anchors[k]
            if np.all(q>=box[:2]-1.e-10)and np.all(q<=box[2:]+1.e-10):
                groups.append((k,np.clip(q,box[:2],box[2:])[None,:],box))
        ns=[len(xy)for _,xy,_ in groups]
        owner=np.repeat([k for k,_,_ in groups],ns)
        starts=np.vstack([xy for _,xy,_ in groups])
        boxes=np.repeat(np.array([b for _,_,b in groups]),ns,axis=0)
        f=moments(starts,w[owner].reshape(-1,20,20),False)
        np.maximum.at(top,owner,np.exp(f/4.))
        return owner,starts,boxes,top
