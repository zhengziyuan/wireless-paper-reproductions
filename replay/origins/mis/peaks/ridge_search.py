"""Find nearby angular maxima which can merge on a two-dimensional mesh."""
import numpy as np
from scipy.ndimage import maximum_filter,maximum_filter1d
from robust_angles import EdgeSearch
from moving_peaks import RAD
from peak_model import need


class RidgeSearch(EdgeSearch):
    def __init__(self,slots,anchors):
        super().__init__(slots)
        self.anchors=np.deg2rad(np.array(anchors))
        need(self.anchors.shape==(9,2),'one independently bounded rival per target')
        self.extra_starts=0
        self.probe_step=np.array([.75,1./3.])*RAD

    def seed_candidates(self,w):
        height=abs(self.probe@w.T).T
        top=np.zeros(len(w))
        for k,grid,_ in self.rect:
            top[k]=max(top[k],float(np.max(height[k,grid])))
        groups=[]
        for k,grid,box in self.rect:
            z=height[k,grid]
            peak=z>=maximum_filter(z,3,mode='nearest')
            for side,edge in enumerate((grid,grid[0],grid[-1],grid[:,0],grid[:,-1])):
                b=box.copy()
                if side==1:b[3]=b[1]
                if side==2:b[1]=b[3]
                if side==3:b[2]=b[0]
                if side==4:b[0]=b[2]
                values=height[k,edge]
                local=peak if side==0 else values>=maximum_filter(values,3,mode='nearest')
                ids=edge[local&(values>=.78*top[k])]
                if len(ids):groups.append((k,self.q[ids],b))
            # Resolve a peak that is strongest along one coordinate but
            # disappears behind a nearby peak in the two-dimensional scan.
            # Fit a parabola to three voltages, then release both angles.
            for axis in (0,1):
                own=z>=maximum_filter1d(z,3,axis=axis,mode='nearest')
                good=own&~peak&(z>=.986*top[k])
                if axis==0:good[[0,-1],:]=False
                else:good[:,[0,-1]]=False
                if not good.any():continue
                A=np.roll(z,1,axis=axis)[good]
                B=z[good]
                C=np.roll(z,-1,axis=axis)[good]
                d=np.clip(.5*(C-A)/np.maximum(2.*B-C-A,1.e-14),-.5,.5)
                estimate=B+.25*(C-A)*d
                ids=np.argsort(-estimate,kind='stable')[:14]
                xy=self.q[grid[good][ids]].copy()
                xy[:,1-axis]+=self.probe_step[1-axis]*d[ids]
                groups.append((k,xy,box))
                self.extra_starts+=len(ids)
            anchor=self.anchors[k]
            if np.all(anchor>=box[:2]-1.e-10)and np.all(anchor<=box[2:]+1.e-10):
                point=np.clip(anchor,box[:2],box[2:])
                groups.append((k,point[None],box))
        who=np.repeat([k for k,_,_ in groups],[len(xy)for _,xy,_ in groups])
        starts=np.vstack([xy for _,xy,_ in groups])
        boxes=np.repeat(np.array([b for _,_,b in groups]),[len(xy)for _,xy,_ in groups],axis=0)
        return who,starts,boxes,top
