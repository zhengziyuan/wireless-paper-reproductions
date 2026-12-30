"""Figure 4 starting states. No RALM step is counted here."""
import math
import numpy as np

MUS=tuple(10./(1<<k)for k in range(14))
EPSILON=1.e-12
BETA=10**(-73.88/10)
SEED=241219071
MOD=2147483647
STRIDE=9*25+400+256


def need(ok,why):
    if not ok:raise ValueError(why)


def state(i):
    need(0<=i<6000,'start index')
    value=SEED*pow(16807,i*STRIDE,MOD)%MOD
    v=np.empty(STRIDE)
    for j in range(STRIDE):
        value=16807*value%MOD
        v[j]=value/MOD
    x=v[:225].reshape(9,25)
    x/=x.sum(axis=1,keepdims=True)
    return dict(X=x,phi=np.exp(2j*np.pi*v[225:625]),theta=np.exp(2j*np.pi*v[625:]),eta=np.asarray(0.)),value


class Lattice:
    def __init__(self):
        az=np.r_[np.tile([0.,45.,90.],3),np.tile(np.linspace(0.,90.,60),60)]
        el=np.r_[np.repeat([30.,50.,70.],3),np.repeat(np.linspace(30.,70.,60),60)]
        self.masks=[]
        for k in range(9):
            outside=(abs(az-az[k])>22.5)|(abs(el-el[k])>10.)
            outside[:9]=np.arange(9)!=k
            self.masks.append(np.flatnonzero(outside))
        need(list(map(len,self.masks))==[3383,3158,3383,3158,2708,3158,3383,3158,3383],'guards')
        e=np.deg2rad(el);a=np.deg2rad(az)
        offsets=(20*np.arange(5)[:,None]+np.arange(5)).ravel()
        cells=(20*np.arange(16)[:,None]+np.arange(16)).ravel()
        self.indices=offsets[:,None]+cells
        phase=2j*np.pi*np.sin(e)[:,None]*np.arange(20)[None,:]/3
        self.c=(np.exp(phase*np.cos(a)[:,None])[:,:,None]*
                np.exp(phase*np.sin(a)[:,None])[:,None,:]).reshape(3609,400)

    def fields(self,z):
        phase=np.tile(z['phi'],(25,1))
        phase[np.arange(25)[:,None],self.indices]*=z['theta']
        return self.c@phase.T


    def metrics(self,z,derivatives=False):
        q=self.fields(z)
        S=BETA*(abs(q)**2)**2
        need(S.shape==(3609,25) and np.all(np.isfinite(S)),'field')
        gamma=np.empty((14,9,25))
        exact=np.empty((9,25))
        if derivatives:
            v=direction(z)
            grad=np.empty_like(gamma)
            be=np.tile(z['phi'],(25,1))
            phase=np.tile(v['p'],(25,1))
            ids=np.arange(25)[:,None],self.indices
            be[ids]*=z['theta']
            phase[ids]+=v['t']
            dq=self.c@(1j*be*phase).T
            ds=4.*BETA*abs(q)**2*(dq*q.conj()).real
        for k,ix in enumerate(self.masks):
            den=S[ix]+EPSILON
            ratios=S[k]/den
            if derivatives:dr=(ds[k]-ratios*ds[ix])/den
            base=ratios.min(axis=0)
            exact[k]=base
            w=np.exp((base-ratios)/MUS[0])
            for j,mu in enumerate(MUS):
                sums=w.sum(axis=0)
                gamma[j,k]=base-mu*np.log(sums)
                if derivatives:grad[j,k]=(dr*w).sum(axis=0)/sums
                if j+1<len(MUS):np.square(w,out=w)
        error=exact-gamma
        worst=np.asarray(MUS)[:,None,None]*np.log(list(map(len,self.masks)))[None,:,None]
        need(np.isfinite(gamma).all() and np.min(error)>=-1e-12 and np.max(error-worst)<1.e-10,'soft minimum')
        need(np.min(np.diff(gamma,axis=0))>=-1.e-10,'cooling')
        if not derivatives:return gamma,exact
        return gamma,exact,grad



def direction(z):
    x=z['X']
    h=np.sin(np.arange(225).reshape(9,25)+.2)
    h-=h.mean(axis=1,keepdims=True)
    h*=x.mean()
    return dict(p=np.sin(.37*np.arange(400)+.4),
                t=np.cos(.61*np.arange(256)+.3),X=h,eta=0.125)


def measures(z,gamma,exact):
    X=z['X']
    hardest=(gamma*X).sum(axis=2).min(axis=1)
    choices=X.argmax(axis=1)
    discrete=gamma[:,np.arange(9),choices].min(axis=1)
    optimistic=gamma.max(axis=2).min(axis=1)
    need(np.all(hardest<=optimistic+1e-10),'simplex bound')
    return np.r_[hardest,discrete,optimistic,(exact*X).sum(1).min(),
                 exact[np.arange(9),choices].min(),exact.max(1).min()]


def compute(lattice,i):
    z,key=state(i)
    gamma,exact=lattice.metrics(z)
    return [i,key,*measures(z,gamma,exact).tolist()]



def cross_objective(L,item):
    """Score an independently selected SINR phase pair on the PSLR grid."""
    def vector(key):
        return np.array(item[key]['real'])+1j*np.array(item[key]['imag'])
    z=dict(phi=vector('phi'),theta=vector('theta'),X=np.array(item['X']))
    need(z['X'].shape==(9,25) and np.max(abs(z['X'].sum(1)-1.))<1e-12,'schedule')
    need(max(np.max(abs(abs(z[k])-1))for k in ('phi','theta'))<1e-12,'phase circles')
    gamma,exact=L.metrics(z)
    selected=z['X'].argmax(axis=1)
    return dict(summary=measures(z,gamma,exact).tolist(),from_sinr=selected.tolist(),
                fixed_phase_best=exact.argmax(1).tolist(),
                scores_with_prior=exact[np.arange(9),selected].tolist(),
                best_scores=exact.max(1).tolist())

