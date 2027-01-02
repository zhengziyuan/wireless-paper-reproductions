"""Reference grids with fixed residual rows and schedule-specific pruning."""
from integer_screen import ceil_root
from echo_cells import WINDOW, MASK, np, need
from exact_geometry import D
from priced_screen import nearest, norm, cycles
from loop_screen import gather
from star_grid import blocks, retention


class Envelope:
    def __init__(self, raw, stops):
        self.k=k=len(stops)
        self.stops=stops
        self.sites=WINDOW[stops]
        self.raw=raw
        outside=MASK[stops]
        self.live=(outside.sum(axis=0)>0)&(~outside.all(axis=0))
        self.anchor=raw*outside[:,None,:,None]
        self.weights=norm(raw)
        self.n=self.weights*(~outside)[:,None]
        self.mix=[np.flatnonzero(self.live[t])for t in self.sites]
        self.cost=2*sum(len(t)for t in self.mix)
        maximum=self.weights.max(axis=1).sum(axis=0)
        need(np.max(abs(raw))<=8*D and np.max(maximum)<=24*D and np.min(maximum)>0,
             "priced-grid range")
        a,b=raw[:,0,:,0],raw[:,0,:,1]
        p,q,*rest=gather(k)
        x=a[p]*a[q]+b[p]*b[q]
        y=b[p]*a[q]-a[p]*b[q]
        g=np.stack((nearest(x,maximum),nearest(y,maximum)),axis=-1)
        ncc=((~outside[p])&(~outside[q])).sum()//2
        self.loss=max(0,int(cycles(g[None],stops)[0]-10*ncc))

    def __call__(self, b):
        k=self.k
        n=self.n[np.arange(k),b].sum(axis=1)
        A=self.anchor[np.arange(k),b].sum(axis=1)
        r=norm(A)
        q=n+r
        m=self.live
        peak=q.sum(axis=1)
        budget=q[:,m].sum(axis=1)
        low=np.maximum(0,r[:,m]-1)
        debit=(n[:,m]*low//np.maximum(1,n[:,m]+low)).sum(axis=1)
        real=np.zeros((len(b),64),np.int64)
        imag=np.zeros_like(real)
        for i,t in enumerate(self.mix):
            ix=self.sites[i,t]
            h=self.raw[i][b[:,i,None],ix]
            x,y=h[...,0],h[...,1]
            a,c=A[:,ix,0],A[:,ix,1]
            den=np.maximum(1,q[:,ix])
            real[:,t]+=nearest(x*a+y*c,den)
            imag[:,t]+=nearest(x*c-y*a,den)
        credit=ceil_root(real*real+imag*imag).sum(axis=1)+self.cost
        loss=np.maximum(0,debit-credit)
        tight=ceil_root(budget*(budget-2*loss))
        return peak+tight-budget-self.loss+2*100*k


def assignment(raw,stops,depth=0,target=100*D):
    from disk_step import finish
    from spectral_tail import upper
    k,order=raw.shape[:2]
    threshold=target*k*retention(k,order)//D
    env=Envelope(raw,stops)
    # A component of raw already has at most one unit of error. Halve
    # then round to the nearest integer. The new error stays at most
    # one unit. Restore the scale only after the upper enclosure.
    work=nearest(raw,2)
    stats=np.zeros(4,np.int64)
    peak=np.zeros(3,np.int64)
    for b in blocks(k,order,384):
        v=env(b)
        peak[0]=max(int(v.max()),peak[0])
        mask=v>=threshold
        stats[0]+=len(v)
        stats[1]+=int(mask.sum())
        if depth>=1 and mask.any():
            v[mask]=np.minimum(v[mask],2*finish(stops,work,b[mask]))
            mask=v>=threshold
        stats[2]+=int(mask.sum())
        peak[1]=max(int(v.max()),peak[1])
        if depth>=2 and mask.any():
            ids=np.flatnonzero(mask)
            for j in range(0,len(ids),32):
                use=ids[j:j+32]
                v[use]=np.minimum(v[use],2*upper(work,stops,b[use]))
        stats[3]+=int((v>=threshold).sum())
        peak[2]=max(int(v.max()),peak[2])
    return stats, -((-peak*D)//(k*retention(k,order)))
