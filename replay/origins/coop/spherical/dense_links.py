"""Three-dimensional phase model on both ends of every orbital link.

Only the deterministic phases change. The reference gains and the model
of independent diffuse matrix entries remain the same. U need not be
rank one. Every derivative is with respect to REAL command angles.
"""
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
CO=HERE.parent
sys.path[:0]=[str(CO/'propagation'),str(CO/'mount'),str(CO/'guarded')]
from propagate import fields,Channel,need
from wave_paths import finite
from moments import State,MR,outer,norm2,pairs,square,inner,diag
from power import Problem,Fixed,resources


def apply(C,V):
    """Column [j,i,:,k] is C[j,i] multiplying V[j,k]."""
    return C@V[:,None].swapaxes(2,3)


def contract(C,V,product=None):
    """One quadratic form for each [transmitter,receiver,beam]."""
    if product is None:product=apply(C,V)
    return np.einsum('jik,juki->jui',V.conj(),product).real


def energy(C):
    return np.trace(C,axis1=-2,axis2=-1).real


class Dense(Channel):
    def __init__(self,cfg,direct,physical,correction):
        super().__init__(cfg,direct,physical)
        self.d*=correction['d']
        self.t*=correction['t']
        self.gr*=correction['gr']
        self.g=self.gr*self.r
        self.psi=outer(self.t)+self.tv[:,None,None]*self.identity
        self.U=self.a[..., :,None]*self.b[...,None,:]*correction['incident']
        self.J=self.U*self.r[None,:,None,:]
        # R_U and the iid matrix scatter make this covariance independent
        # of the commands, even for a dense line-of-sight matrix.
        self.B=self.rv*(self.U@self.U.conj().swapaxes(-1,-2))
        self.cov=self.B+self.white[...,None,None]*self.identity
        self.trb=energy(self.B)
        self.trc=energy(self.cov)
        self.trace_const=np.einsum('jiab,jkab->jik',self.cov.conj(),self.cov).real
        self.leak_const=np.einsum('jn,junm,jm->ju',self.t.conj(),self.cov,self.t).real
        # Do not let old rank-one formulas silently use the tangent wave.
        del self.a,self.b,self.cascade,self.rank

    def moments(self,phase):
        need(phase.shape==(self.u,self.m) and np.max(abs(abs(phase)-1.))<1.e-9,'commands')
        return FullState(self,phase)

    def adjoint(self,phase,dm,dg):
        v=np.einsum('jun,junm->um',dm.conj(),self.J)+dg.conj()[:,None]*self.g
        return -2*(v*phase).imag


def channels(cfg,tangent=False):
    raw,rotation=fields(cfg,'sphere')
    correction,_=finite(cfg)
    if tangent:
        correction={k:np.ones_like(v)for k,v in correction.items()}
    active,direct=[Dense(cfg,b,raw,correction)for b in (False,True)]
    # Initial commands and random numbers match the main experiment.
    start=Channel(cfg,False,dict(raw,r=raw['r']*rotation))
    return active,direct,start,rotation


class FullState(State):
    def __init__(self,ch,phase):
        self.ch=ch
        self.phase=phase
        self.path=np.einsum('junm,um->jun',ch.J,phase)
        self.h=ch.d+self.path
        self.geo=ch.gd+(ch.g*phase).sum(axis=1)
        self.offset=1.+ch.gv+square(self.geo)

    def active(self,beam):
        ch=self.ch
        p=norm2(beam)
        H=square(pairs(self.h,beam))
        desired=diag(H).sum(axis=0)
        H[:,np.arange(ch.u),np.arange(ch.u)]=0.
        D=H+contract(ch.cov,beam)
        leak=(square(inner(ch.t[:,None],beam))+ch.tv[:,None]*p).sum()
        return desired,D.sum(axis=(0,2))+self.offset,p.sum(axis=1),leak

    def mr(self,tts):
        return Matched(self,tts)


class Matched(MR):
    def __init__(self,state,tts):
        self.state=state
        self.tts=tts
        ch,h=state.ch,state.h
        self.power=norm2(h)+ch.trc if tts else norm2(h)
        self.desired=self.power**2
        self.leak=square(inner(ch.t[:,None],h))+ch.tv[:,None]*self.power
        self.hh=pairs(h,h)
        self.CV=apply(ch.cov,h)
        scatter=contract(ch.cov,h,self.CV)
        cross=square(self.hh)+scatter
        same=diag(scatter).copy()
        if tts:
            self.leak+=ch.leak_const
            cross+=scatter.transpose(0,2,1)+ch.trace_const
            corr=ch.av*ch.rv*(ch.trb+2*inner(h,state.path).real)
            # tr(B^2) is generally smaller than tr(B)^2 here.
            same=2*same+diag(ch.trace_const)+2*(ch.n+1)*corr+ch.n*(ch.n+1)*ch.var_noise
        need(np.min(same)>0.,'positive self interference')
        i=np.arange(ch.u)
        cross[:,i,i]=same
        self.intf=cross

    def derivative(self,p,a,b,leak,power):
        s=self.state
        ch,h=s.ch,s.h
        weights=b[None,:,None]*p[:,None,:]
        i=np.arange(ch.u)
        weights[:,i,i]=0.
        sym=weights+weights.transpose(0,2,1)
        dm=np.einsum('jik,jik,jin->jkn',sym,self.hh,h)
        w=sym if self.tts else weights
        dm+=np.einsum('jik,jink->jkn',w,self.CV)
        same=np.einsum('jini->jin',self.CV)
        if self.tts:
            same=2*same+(2*(ch.n+1)*ch.rv*ch.av)[...,None]*(h+s.path)
        dm+=(p*b)[...,None]*same
        col=p*(2*a*self.power+power[:,None]+leak*ch.tv[:,None])
        dm+=col[...,None]*h
        dm+=(leak*p*inner(ch.t[:,None],h))[...,None]*ch.t[:,None]
        return ch.adjoint(s.phase,dm,b*s.geo)


class FullProblem(Problem):
    def matrix(self,t,rho):
        if self.mr is not None:return self.fixed
        c,h=self.c,self.x.h
        R=(np.einsum('u,juik->jik',t,self.cov)+rho[0]/c.cfg.limit*c.psi
           +rho[1:,None,None]/c.cfg.power*c.identity)
        v=np.linalg.solve(R,h.transpose(0,2,1)).transpose(0,2,1)
        v/=np.sqrt(norm2(v))[...,None]
        a=square(inner(h,v))/self.n
        b=(square(pairs(v,h))+contract(c.cov,v).transpose(0,2,1))/self.n
        leak=square(inner(v,c.t[:,None]))+c.tv[:,None]
        return Fixed((a[...,None]*self.eye).reshape(-1,c.u),b.reshape(-1,c.u),
                     resources(c,leak),v)


def phase_block(ch,beam,i):
    """Optimize only user i. Transmitted vectors and all other commands are fixed."""
    d=inner(beam,ch.d[:,i,None])
    coeff=beam.conj()@ch.J[:,i]
    const=1.+ch.gv[i]+contract(ch.cov[:,i:i+1],beam).sum()
    def evaluate(v):
        g=ch.gd[i]+ch.g[i]@v
        s=d+coeff@v
        amp=square(s)
        desired=amp[:,i].sum()
        amp[:,i]=0.
        cost=const+square(g)+amp.sum()
        ratio=desired/cost
        w=-ratio*s.conj()
        w[:,i]=s[:,i].conj()
        grad=np.einsum('ju,jum->m',w,coeff)-ratio*g.conj()*ch.g[i]
        return float(ratio),-2*(grad*v).imag/cost
    return evaluate
