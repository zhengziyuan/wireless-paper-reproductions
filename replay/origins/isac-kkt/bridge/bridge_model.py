"""Bridge-direction models on the original 4-antenna, 2-user channel bank.

H uses the published conjugate transpose. T uses a transpose on the
surface side of the bridge only. C uses T with the same centre reference
as H. A mirrored channel changes both surface-side bridge azimuths by pi.
"""
from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
KKT = HERE.parent
PRIMARY = KKT.parent/'isac'
sys.path[:0] = [str(PRIMARY),str(KKT)]
from channels import inputs, need, aim
from model import Aperture, Scene, K0
from plan import setting

NAMES = ('Rot+Rot','Rot+Fix','Fix+Rot','Fix+Fix','Rot+None','Fix+None')
DRAWS = tuple(range(1,101))
CENTER = np.array([10.,0.,0.])
HALF_TURN = np.array([-1.,-1.,1.])


@dataclass(frozen=True)
class Case:
    b: int
    scheme: str
    sign: str
    mirror: bool = False

    @property
    def point(self):
        return setting('power'+str(self.b),30,self.scheme)

    @property
    def number(self):
        return CASES.index(self)

    @property
    def file(self):
        return f'case-{self.number:02}.json'

    @property
    def title(self):
        return f'{self.b}/{self.scheme}/{self.sign}' + ('/mirror' if self.mirror else '')


def grid():
    for b in (2,0):
        for name in NAMES[:4]:
            for sign in 'HTC':
                yield Case(b,name,sign)
        for name in (NAMES[0],NAMES[2]):
            for sign in 'HT':
                yield Case(b,name,sign,True)
        for name in NAMES[4:]:
            yield Case(b,name,'off')


CASES = tuple(grid())


class Outward(Aperture):
    """Store conj(D) in the H-based solver. Keep the physical masks and G."""
    def response(self,angle):
        g,d,cache = super().response(angle)
        return g,d.conj(),cache

    def adjoint(self,cache,streams,bridge):
        # Conjugation is its own adjoint for a real Frobenius product.
        return super().adjoint(cache,streams,bridge.conj())


def scene(case,ids=DRAWS):
    need(case.b in (0,2) and case.scheme in NAMES,'aperture family')
    p = case.point
    need((p.shape,p.k,p.power,p.rho,p.rear)==((2,2),2,1.,10,False),'fixed physical setting')
    need(case.sign in ('H','T','C','off') and (case.sign=='off')==(p.ris is None),
         'bridge activation')
    v = inputs(4,2,ids)
    if case.mirror:
        v['rb'] = v['rb']*HALF_TURN
    if case.sign=='C':
        v['br_gain'] *= np.exp(-2j*K0*(v['rb']@CENTER))
    if case.sign=='off':
        # The base API carries two bridge slots through its visibility test
        # even in the absence of a surface. Repeat two active direct rays so
        # the set of tested inequalities contains no unused directions.
        v['br'] = v['bu'][:,0].copy()
    x = Scene(v,p.shape,p.b,p.power,p.rho,(p.bs,p.ris))
    if case.sign in ('T','C'):
        x.ris = Outward(v['ru'],v['ru_gain'],v['rb'],aim()[0],(6,6),CENTER,p.b,False)
    return x


def turn_pose(r):
    """S R S for the RIS angles only, S = diag(-1,-1,1)."""
    return r*np.array([1.,1.,1.,-1.,-1.,1.])


def closest(left,right,p):
    """Minimize ||left diag(p) - right diag(q)||_F, |q_i|=1."""
    z = (right.conj()*left).sum(1)
    phase = np.divide(z,abs(z),out=np.ones_like(z),where=abs(z)>0.)
    return p*phase


def controls(q):
    """Full-precision complex rows with beam columns on the last axis."""
    def complex_array(a):
        z = np.array(a,float)
        need(z.shape[-1]==2 and np.isfinite(z).all(),'complex encoding')
        return z[...,0]+1j*z[...,1]
    w,p,r = complex_array(q['w']),complex_array(q['phase']),np.array(q['euler'],float)
    n = len(r)
    need(w.shape==(n,4,6) and p.shape==(n,36) and r.shape==(n,6)
         and np.isfinite(r).all(),'physical command sizes')
    return w,p,r


def vector(z):
    return np.stack((z.real,z.imag),axis=-1).tolist()
