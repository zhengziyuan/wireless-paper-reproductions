"""Evaluate only physical paths, including every direction in the loss grid."""
from decimal import Decimal,localcontext
import math
import numpy as np
from scipy.optimize import nnls

from records import require, METRICS, LIMIT, power, ordinary
from angle_inputs import precise
from field_check import panel, basis, receiver
import decimal_check

A_MIN = 1.e-14
B_MIN = 1.e-20
EDGE = 2.e-6
BAND = 1.e-9
PAD = 1.e-12
PROBE = 1.e-6
GAIN = 1.e-7


def check_cosine(packet,j,t):
    args = (packet['sample'],int(packet['cfg'][2]),j,t,packet['angles'][3*j:3*j+3])
    a,b = precise(*args,44),precise(*args,66)
    require(abs(a-b)<Decimal('1.e-39'),'agreement of two precision levels')
    return b


def cost(p):
    a = abs(np.vdot(p['w'],p['w']).real-power(p['cfg']))
    b = np.max(abs(abs(p['phase'])-1.))
    return a,b


def legal(q):
    return q['overlap']>A_MIN and q['square']>B_MIN and q['inv']>0.


def cartesian(r,limits,g):
    z = np.where(((r>=limits)&(g>0.))|((r<=-limits)&(g<0.)),0.,g)
    return np.linalg.norm(z)


def fitted(q):
    """Nonnegative fit to same-side normals using only the active panels."""
    error = charge = 0.
    maximal = 0.
    g = q['gradient'][-6:]
    e = q['edges']
    for j in range(2):
        k = 3*j
        if not q['limits'][k]:
            continue
        z = slice(k,k+3)
        r = q['angles'][z]
        edges = e[e[:,0]==j+1]
        walls = np.flatnonzero(abs(r)>=q['limits'][z])
        rays = (1.-2*edges[:,3:4])*edges[:,4:]
        faces = np.eye(3)[walls]*np.sign(r[walls,None])
        N = np.vstack((rays,faces))
        if len(N):
            try:
                price,norm = nnls(N.T,g[z],maxiter=max(40,20*len(N)))
            except (RuntimeError,np.linalg.LinAlgError):
                return math.inf,math.inf,math.inf
            charge += abs(edges[:,2])@price[:len(edges)]
            res = g[z]-N.T@price
            maximal = max(maximal,np.max(N@res)/max(1.,np.linalg.norm(g[z])))
        else:
            norm = np.linalg.norm(g[z])
        error += norm*norm
    return np.sqrt(error),charge,maximal


class Channel:
    """All path masks, signed clearances and normals use the physical columns."""
    def __init__(self,p):
        self.p = p
        c = p['cfg']
        self.band = 0. if c[3] else BAND
        self.panels = [panel(p,j) for j in range(1+int(c[7]>=0))]
        self.rays = [v[0] for v in self.panels]
        if c[7]<0:
            # receiver() already discards the bridge responses in the physical
            # contraction. They must not enter guards, projections or derivatives.
            self.rays[0] = self.rays[0][:-2]
        self.n = len(self.rays[0])
        require(self.n==2*int(c[2])+66+2*int(c[7]>=0),'active columns')
        self.limits = np.radians(np.repeat(np.maximum(c[6:8],0.),3))
        r = p['angles']
        self.shift = {}
        self.centers = {}
        self.precise_clear = True
        self.mask_changes = 0
        self.padded = 0
        for j,rays in enumerate(self.rays):
            uv = rays@basis(r[3*j:3*j+3])[2]
            for t in np.flatnonzero(abs(uv)<=self.band+PAD):
                d = check_cosine(p,j,int(t))
                require(abs(float(d)-uv[t])<4.e-15,'active cosine')
                self.shift[j+1,t+1] = d>0
                self.mask_changes += int((d>0)!=(uv[t]>0))
                with localcontext() as ctx:
                    ctx.prec = 65
                    gap = abs(d)-(Decimal('1e-9') if self.band else Decimal(0))
                self.centers[j,t] = float(gap)
                self.padded += int(gap<=0)
                self.precise_clear &= gap>0
        q = self.state(p,self.shift)
        self.base = q
        self.sigma = np.where(q['signs'],1.,-1.)
        self.A = q['overlap']
        if self.A<1.e-10:
            ratio,_ = decimal_check.check(p,r,self.A)
            self.A = A_MIN*ratio
        require(legal(q) and q['cosine']>self.band-2.e-15 and max(cost(p))<1.e-9
                and np.all(abs(r)<=self.limits),'archived feasibility')
        self.precise_clear &= self.A>A_MIN
        ref = p['ref']
        self.score_error = max(abs(float(ref[k])-q[k]) for k in METRICS)
        self.ord_error = abs(ordinary(ref)-q['ordinary'])
        require(self.score_error<1.e-8,'matched channel, objective and physical score')
        # The derivative can change when b=2 and an almost-zero cosine changes sign.
        if not self.mask_changes:
            require(self.ord_error<1.e-6,'ordinary residual check')

    def field(self,p,r,signs=None):
        q = receiver(p,self.panels,r,signs)
        if len(self.panels)==1:
            q['rays'] = q['rays'][:self.n]
            q['signs'] = q['signs'][:self.n]
            q['cosine'] = min(abs(q['rays']))
            if signs is not None:
                q['edges'] = q['edges'][q['edges'][:,1]<=self.n]
        return q

    def state(self,p,signs=None):
        x = p['angles']
        q = self.field(p,x,{} if signs is None else signs)
        rot = cartesian(x,self.limits,q['gradient'][-6:])
        q.update(angles=x,limits=self.limits,rotation=rot,
                 ordinary=max(q['w_residual'],q['phase_residual'],rot))
        branch,slack,dual = fitted(q)
        q.update(branch=branch,slack=slack,dual=dual,
                 side=max(q['w_residual'],q['phase_residual'],branch,slack))
        return q

    def gap(self,j,t,q=None):
        if q is None and (j,t) in self.centers:
            return self.centers[j,t]
        return abs((self.base if q is None else q)['rays'][j*self.n+t])-self.band

    def margin(self,q):
        return min(self.sigma*q['rays'])-self.band

    def admissible(self,p,q):
        return (max(cost(p))<1.e-10 and np.all(abs(p['angles'])<=self.limits)
                and legal(q) and self.margin(q)>.5*PAD)

    def probes(self,p,q):
        """The prior coordinate tests, with inactive columns removed."""
        r = p['angles']
        vals = []
        count = 0
        for step in (2.e-7,np.pi/18000.):
            peak = 0.
            for h in np.flatnonzero(self.limits):
                for sign in (1,-1):
                    x = r.copy()
                    x[h] = np.clip(x[h]+sign*step,-self.limits[h],self.limits[h])
                    if x[h]==r[h]:
                        continue
                    u = self.field(p,x)
                    if not legal(u) or self.band and u['cosine']<=self.band:
                        continue
                    count += 1
                    peak = max(peak,u['utility']-q['utility'])
            vals.append(peak)
        return vals[0],vals[1],count
