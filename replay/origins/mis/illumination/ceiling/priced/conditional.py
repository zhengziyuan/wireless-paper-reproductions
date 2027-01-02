"""Batch upper bounds for reference angles and a fixed set of offsets."""
import numpy as np
from echo_cells import need, MASK, WINDOW
from integer_screen import ceil_root
from loop_screen import gather
from exact_geometry import D
from priced_screen import norm, nearest, cycles


class Group:
    """Schedules follow increasing offsets. Each entry chooses target and root."""

    def __init__(self, raw, stops, perms):
        k, order = raw.shape[:2]
        need(k==6 and len(stops)==k and np.max(abs(raw))<=8*D,
             "six nonuniform fields")
        self.perms = perms
        self.stops = stops
        self.order = order
        self.k = k
        cells = WINDOW[stops]
        outside = MASK[stops]
        exposed = outside.any(axis=0)
        mixed = exposed & ~outside.all(axis=0)
        remainder = exposed & ~mixed
        # Put all mixed cells first so the costlier ratios skip the rest.
        arrange = np.r_[np.flatnonzero(mixed),np.flatnonzero(remainder)]
        self.nmix = int(mixed.sum())
        bank = raw.reshape(k*order, 100, 2)
        self.reference = []
        self.desired = []
        self.arms = []
        weight = norm(raw).max(axis=1)
        peak = weight.sum(axis=0)
        need(peak.min()>0 and peak.max()<=24*D, "combined magnitude")
        pay = (weight[perms]*(~outside))
        self.cover = pay.sum(axis=(1,2))
        self.live = pay.sum(axis=1)[:,mixed]
        self.cost = 0
        for i,pos in enumerate(cells):
            b = bank[:,arrange] * outside[i,arrange,None]
            self.reference.append(np.ascontiguousarray(b.swapaxes(1,2)))
            t = np.flatnonzero(mixed[pos])
            ix = pos[t]
            self.desired.append(np.ascontiguousarray(bank[:,ix].swapaxes(1,2)))
            self.arms.append((t,np.searchsorted(np.flatnonzero(mixed),ix)))
            self.cost += 13*len(t)
        # Use the same maximum denominator at all reference angles.
        p,q,*_ = gather(k)
        a,b = raw[:,0,:,0],raw[:,0,:,1]
        x = a[:,None]*a + b[:,None]*b
        y = b[:,None]*a - a[:,None]*b
        g = np.stack((nearest(x,peak),nearest(y,peak)),axis=-1)
        ncc = ((~outside[p]) & (~outside[q])).sum()//2
        nominal = cycles(g[perms[:,p],perms[:,q]],stops)
        self.loss = np.maximum(0, nominal - 10*ncc)
        half = nearest(bank,2)
        self.work = np.broadcast_to(half[None],(k,)+half.shape)

    def entries(self, ids, phase):
        return self.perms[ids]*self.order+phase

    def cap(self, ids, entry):
        """An upper bound in units 1/D on the sum before grid retention."""
        r = self.reference[0][entry[:,0]]
        for i in range(1,self.k):
            r += self.reference[i][entry[:,i]]
        x,y = r[:,0,:],r[:,1,:]
        mag = ceil_root(x*x+y*y)
        total = self.cover[ids] + mag.sum(axis=1)
        m = self.nmix
        mag = mag[:,:m]
        n = self.live[ids]
        low = np.maximum(0,mag-1)
        spend = (n*low//np.maximum(1,n+low)).sum(axis=1)
        q = np.maximum(1,n+mag)
        # Approximate the ratio just once per mixed row. A covered
        # coefficient has magnitude <12. Each product needs <=13 units.
        ax = nearest(x[:,:m]*D,q)
        ay = nearest(y[:,:m]*D,q)
        real = np.zeros((len(ids),64), np.int64)
        imag = np.zeros_like(real)
        for i,(t,ix) in enumerate(self.arms):
            h = self.desired[i][entry[:,i]]
            a,b = ax[:,ix],ay[:,ix]
            real[:,t] += a*h[:,0]+b*h[:,1]
            imag[:,t] += b*h[:,0]-a*h[:,1]
        x,y = nearest(real,D),nearest(imag,D)
        credit = ceil_root(x*x+y*y).sum(axis=1)+self.cost+64
        loss = np.maximum(0,spend-credit)
        mass = (n+mag).sum(axis=1)
        tighter = ceil_root(mass*(mass-2*loss))
        return total+tighter-mass-self.loss[ids]+200*self.k
