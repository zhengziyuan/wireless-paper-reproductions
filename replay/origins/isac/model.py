"""Power, communication and sensing, with analytic reverse derivatives.

No panel readings enter this module. Recompute the exact positive scale
whenever possible. A zero-overlap state can be traversed using the limiting
penalty, and cannot be exported as having a finite optimal scale.
"""
import math
import numpy as np
from channels import need, rotation, diff, power, herm, rectangular, aim, WAVE, NOISE, N

LN2 = math.log(2.)
K0 = 2*math.pi/WAVE
TINY = 1.e-20


def inner(x,y):
    return (x.conj()*y).reshape(len(x),-1).real.sum(1)


def apply(a,z):
    return a.reshape((len(a),)+(1,)*(z.ndim-1))*z


def choose(mask,x,y):
    return np.where(mask.reshape((len(mask),)+(1,)*(x.ndim-1)),x,y)


def norm(x):
    return np.sqrt(power(x).reshape(len(x),-1).sum(1))


def projected(x,g,limit):
    # Exact signs at the two faces, including a genuinely fixed coordinate.
    return np.where(((x>=limit)&(g>0.))|((x<=-limit)&(g<0.)),0.,g)


class Aperture:
    def __init__(self,users,alpha,bridge,targets,shape,centre,b,archive):
        self.k = k = users.shape[1]
        self.u = np.concatenate((users.reshape(len(users),2*k,3),
                np.broadcast_to(targets,(len(users),)+targets.shape),bridge),axis=1)
        self.taps = alpha.reshape(len(users),1,2*k)
        self.pos = rectangular(*shape)
        self.offset = self.u@np.asarray(centre)
        self.b = b
        self.peak = math.sqrt(2*(b+1))
        self.unmasked = b==0 and archive

    def response(self,angle):
        r = rotation(angle)
        local = self.u@r
        phase = (self.pos @ local.swapaxes(1,2) + self.offset[:,None,:])*K0
        z = local[:,None,:,2]
        # Explicit half-space mask avoids the rear-side 0^0 of the older code.
        if self.b:
            amplitude = self.peak*np.maximum(0.,z)
        elif self.unmasked:
            amplitude = self.peak
        else:
            amplitude = self.peak*(z>0.)
        a = (np.cos(phase)+1j*np.sin(phase))*amplitude
        merged = (a[:,:,:2*self.k]*self.taps).reshape(len(angle),len(self.pos),self.k,2).sum(3)
        taps = np.concatenate((merged,a[:,:,2*self.k:-2]),axis=2)
        return taps,a[:,:,-2:],(angle,r,z,a)

    def adjoint(self,cache,streams,bridge):
        angle,r,z,a = cache
        direct = streams[:,:,:self.k].repeat(2,axis=2)*self.taps.conj()
        grad = np.concatenate((direct,streams[:,:,self.k:],bridge),axis=2)
        h = grad*a.conj()
        local = (h.imag.swapaxes(1,2)@self.pos)*K0
        if self.b:
            # Near grazing, the numerator also vanishes linearly in z.
            local[:,:,2] = np.divide(h.real.sum(1),z[:,0,:],where=z[:,0,:]>0.,
                                      out=np.zeros_like(z[:,0,:]))
        ambient = self.u.swapaxes(1,2)@local
        return (ambient[:,None]*diff(angle,r)).sum((2,3))


class Scene:
    def __init__(self,values,shape,b,watts,rho,limits=(90,90),archive=False):
        self.k = k = values['bu'].shape[1]
        self.m = m = math.prod(shape)
        need(b in (0,2) and m>=k and watts>0 and rho>0,'physical parameters')
        self.b = b
        self.seed = values['seed']
        self.size = len(self.seed)
        self.Wc = values['Wc']
        self.watts = watts
        self.rho = rho
        self.limits = np.radians(np.repeat([limits[0],limits[1] or 0],3))
        self.enabled = limits[1] is not None
        need((self.limits>=0.).all() and (self.limits<=np.pi/2).all(),'angle bounds')
        self.archive = archive
        grid,self.desired = aim()
        self.energy = self.desired@self.desired
        self.bs = Aperture(values['bu'],values['bu_gain'],values['br'],grid,shape,[0.,0.,0.],b,archive)
        self.ris = Aperture(values['ru'],values['ru_gain'],values['rb'],grid,(6,6),[10.,0.,0.],b,archive)
        self.cross = values['br_gain'][:,None,:]

    def channels(self,angles):
        h,b,c1 = self.bs.response(angles[:,:3])
        if not self.enabled:
            return h,None,None,(b,None,c1,None)
        g,d,c2 = self.ris.response(angles[:,3:])
        cross = (b*self.cross)@herm(d)
        return h,cross,g,(b,d,c1,c2)

    def field(self,cache,phase):
        h,cross,g,_ = cache
        if not self.enabled:
            return h
        return h+(cross*phase[:,None,:])@g

    def metrics(self,w,f,with_grad=False,beta=None):
        k = self.k
        y = herm(f)@w
        powers = power(y)
        user = powers[:,:k]
        ii = np.arange(k)
        wanted = user[:,ii,ii]
        user[:,ii,ii] = 0.
        interference = user.sum(2)+NOISE
        sinr = wanted/interference
        rate = np.log1p(sinr).sum(1)/LN2
        p = powers[:,k:].sum(2)
        overlap = p@self.desired
        squared = (p*p).sum(1)
        if beta is None:
            # Work with 1/beta so the limiting penalty at zero overlap stays finite.
            inv = np.divide(overlap,squared,out=np.zeros_like(overlap),where=squared>TINY)
        else:
            inv = 1./beta
        error = p*inv[:,None]-self.desired
        nmse = (error*error).sum(1)/self.energy
        utility = rate-self.rho*nmse
        out = dict(utility=utility,rate=rate,nmse=nmse,overlap=overlap,inv=inv,
                   pattern=p,sinr=sinr,signal=wanted,interference=interference)
        if with_grad:
            z = 1./((wanted+interference)*LN2)
            weights = powers
            weights[:,:k] = (-sinr*z)[:,:,None]
            weights[:,ii,ii] = z
            weights[:,k:] = (-2.*self.rho/self.energy*error*inv[:,None])[:,:,None]
            dy = 2.*y*weights
            out.update(gw=f@dy, gf=w@herm(dy))
        return out

    def derivative(self,cache,theta,gf,rotate=True):
        _,link,g,(b,d,c1,c2) = cache
        r = np.zeros((len(gf),6))
        if self.enabled:
            refl = herm(link)@gf
            phase = (refl*g.conj()).sum(2)
            if rotate:
                glink = gf@herm(theta[:,:,None]*g)
                gb = (glink@d)*self.cross.conj()
                gd = herm(glink)@(b*self.cross)
                r[:,3:] = self.ris.adjoint(c2,refl*theta.conj()[:,:,None],gd)
        else:
            phase = np.zeros_like(theta)
            gb = np.zeros_like(b)
        if rotate:
            r[:,:3] = self.bs.adjoint(c1,gf,gb)
        return phase,r

    def evaluate(self,w,theta,angles):
        cache = self.channels(angles)
        f = self.field(cache,theta)
        info = self.metrics(w,f,True)
        phase,r = self.derivative(cache,theta,info['gf'])
        info.update(phase=phase,angle=np.imag(theta.conj()*phase),rotation=r,field=f)
        return info

    def diagnostics(self,w,theta,angles):
        o = self.evaluate(w,theta,angles)
        p = norm(w)**2
        mu = np.maximum(0.,inner(o['gw'],w)/p)
        fitted = o['gw']-apply(mu,w)
        return dict(power=p,power_error=abs(p-self.watts),
                    modulus=abs(abs(theta)-1).max(1),
                    box=np.maximum(abs(angles)-self.limits,0.).max(1),
                    rate=o['rate'],nmse=o['nmse'],utility=o['utility'],
                    inv=o['inv'],overlap=o['overlap'],
                    phases=norm(o['angle'])/math.sqrt(N),
                    rotation=norm(projected(angles,o['rotation'],self.limits)),
                    precoder=norm(fitted)*math.sqrt(self.watts))

    def subset(self,indices):
        """Drop inactive line-search rows without modifying their states."""
        from copy import copy
        y = copy(self)
        y.size = len(indices)
        for name in ('seed','Wc','cross'):
            setattr(y,name,getattr(self,name)[indices])
        for tag in ('bs','ris'):
            side = copy(getattr(self,tag))
            setattr(y,tag,side)
            for name in ('u','offset','taps'):
                setattr(side,name,getattr(side,name)[indices])
        return y
