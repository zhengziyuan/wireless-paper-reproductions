"""Maintain angular witnesses as the active pattern and close peaks move."""
import numpy as np
from scipy.ndimage import maximum_filter,maximum_filter1d
from fine_peaks import FineSearch,AZ_FACTOR,POLAR_FACTOR
from moving_peaks import RAD,moments
from peak_model import REG,values,need


class Tracked(FineSearch):
    def __init__(self,slots,anchors,persistent=()):
        super().__init__(slots,anchors)
        self.known=list(persistent)
        self.current=[]
        self.proposals=[]
        self.probing=False
        self.profiles=0

    def supplement(self,z,k,box,top,lo,left,groups):
        # Interpolate the position and amplitude of a one-dimensional
        # crest before comparing neighboring slices. This keeps tilted
        # maxima that lie next to a stronger boundary or a flat shoulder.
        for axis in (0,1):
            candidates=(z>=maximum_filter1d(z,3,axis=axis,mode='nearest'))&(z>=.988*top)
            if axis==0:candidates[[0,-1],:]=False
            else:candidates[:,[0,-1]]=False
            y,x=np.nonzero(candidates)
            if not len(x):continue
            A=z[y-(axis==0),x-(axis==1)]
            B=z[y,x]
            C=z[y+(axis==0),x+(axis==1)]
            d=np.clip(.5*(C-A)/np.maximum(2.*B-C-A,1.e-14),-.5,.5)
            estimate=B+.25*(C-A)*d
            heights=np.zeros_like(z)
            heights[y,x]=estimate
            best=estimate>=maximum_filter(heights,3,mode='nearest')[y,x]
            ids=np.flatnonzero(best)
            if not len(ids):continue
            row=y[ids]+(axis==0)*d[ids]
            col=x[ids]+(axis==1)*d[ids]
            xy=RAD*np.column_stack((.75*(col+left)/AZ_FACTOR,30.+(row+lo)/(3.*POLAR_FACTOR)))
            groups.append((k,np.clip(xy,box[:2],box[2:]),box))
            self.profiles+=len(ids)

    def seed_candidates(self,w):
        owner,q,bounds,top=super().seed_candidates(w)
        entries=self.current+self.known
        if not entries:return owner,q,bounds,top
        xy=np.array([v['angles']for v in entries])*RAD
        who=np.array([v['target']for v in entries])
        ids=[];extra=[]
        for k,_,b in self.rect:
            match=(who==k)&(xy>=b[:2]-1.e-9).all(axis=1)&(xy<=b[2:]+1.e-9).all(axis=1)
            index=np.flatnonzero(match)
            if len(index):
                ids.extend(index)
                extra.extend([b]*len(index))
        if not ids:return owner,q,bounds,top
        extra=np.asarray(extra)
        xy=np.clip(xy[ids],extra[:,:2],extra[:,2:])
        return np.r_[owner,who[ids]],np.vstack((q,xy)),np.vstack((bounds,extra)),top

    def begin(self):
        self.probing=True
        self.proposals=[]

    def rivals(self,w,signal,mu,order):
        owner,level,info=super().rivals(w,signal,mu,order)
        if self.probing:
            j=int(level.argmin())
            self.proposals.append((int(owner[j]),info['angles'][j].copy()))
        return owner,level,info

    def check_trials(self,x,y,a):
        """Promote a trial's rival if it also beats the unmodified step origin."""
        self.probing=False
        self.current=[dict(target=int(y['owner'][i]),angles=y['angle'][i].tolist())
                      for i in np.flatnonzero(a>1.e-8)]
        if not self.proposals:return None
        w=self.fields(x)
        signal=values((self.targets*w).sum(axis=1))
        k=np.array([v for v,_ in self.proposals])
        xy=np.array([pt for _,pt in self.proposals])
        v=moments(xy*RAD,w[k].reshape(-1,20,20),False)
        log=np.log(signal[k])-np.logaddexp(v,np.log(REG))
        j=int(log.argmin())
        delta=float(y['low']-log[j])
        if delta<=1.e-9:return None
        entry=dict(target=int(k[j]),angles=xy[j].tolist(),log_gap=delta)
        for r in self.known:
            if r['target']==entry['target']and np.linalg.norm(r['angles']-xy[j])<1.e-7:return None
        self.known.append(entry)
        need(len(self.known)<=80,'angular exchange budget')
        return entry
