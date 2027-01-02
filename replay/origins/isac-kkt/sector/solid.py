"""Angular moments of four complex transmit ports at fixed mechanical settings."""
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT.parent / 'isac'))
from channels import aim, need, rotation, WAVE, NOISE
from plan import layout, STANDARD
from angular_grid import SPOTS, ORDERS, gauss

IDS = (42, 43, 44, 45, 46, 47)
LABELS = tuple(STANDARD)
ANGLE = 2*np.pi*np.sqrt(2.)
SUPPORT = sum(np.radians(b-a)*(np.sin(np.radians(t))-np.sin(np.radians(z)))
              for a,b,z,t in SPOTS)
I, J = np.triu_indices(4, 1)
SQ2 = np.sqrt(2.)


def vector(block):
    """Isometric real coordinates on 4 by 4 complex Hermitian matrices."""
    a = block[..., I, J] * SQ2
    return np.concatenate((np.diagonal(block, axis1=-2, axis2=-1).real, a.real, a.imag), axis=-1)


def hermitian(z):
    v = np.zeros(z.shape[:-1] + (4, 4), dtype=complex)
    v[..., np.arange(4), np.arange(4)] = z[..., :4]
    v[..., I, J] = (z[..., 4:10]+1j*z[..., 10:16])/SQ2
    v[..., J, I] = v[..., I, J].conj()
    return v


def port(f):
    """Each row maps covariance coordinates to power at one direction."""
    a = (f[:, I] * f[:, J].conj()) * SQ2
    return np.hstack((abs(f)**2, a.real, a.imag))


def complex_power(v):
    return np.cos(v) + 1j*np.sin(v)


def manifold(d, R, n):
    # Separable half-wave rectangular grid. The element order is j, then i.
    u = d @ R
    start = complex_power((1-n)*np.pi/2 * (u[:, 0] + u[:, 1]))
    amplitude = np.sqrt(6.) * np.maximum(u[:, 2], 0.) * start
    step = complex_power(np.pi * u[:, :2])
    x = np.ones((len(d), n), complex)
    y = np.ones_like(x)
    for i in range(1, n):
        x[:, i] = x[:, i-1] * step[:, 0]
        y[:, i] = y[:, i-1] * step[:, 1]
    return x, y * amplitude[:, None]


def state(d):
    w, p = [np.array(a[0]) + 1j*np.array(a[1]) for a in (d['w'], d['phase'])]
    return w.reshape(4, 6), p, np.array(d['angles'])


def pack(w):
    return [w.real.ravel().tolist(), w.imag.ravel().tolist()]


class Illumination:
    def __init__(self, mode, seed, ref):
        point = layout()[0][mode]
        need(mode in IDS and point.b == 2 and point.power == 1. and point.k == 2
             and point.shape == (2, 2) and point.rho == 10 and not point.rear, 'directional conditions')
        self.ref = ref
        self.original, self.p, a = state(ref)
        self.x = x = point.active([seed])
        need(max(abs(a) - x.limits) < 1.e-10 and max(abs(abs(self.p) - 1.)) < 1.e-10, 'rotations and phases')
        self.bs, self.ris = rotation(a.reshape(2,3))
        cache = x.channels(a[None])
        self.aperture = cache[1][0]*self.p[None] if x.enabled else None
        self.f = x.field(cache, self.p[None])
        self.link = self.f[0, :, :2].T.copy()
        self.spots = self.f[0, :, 2:].T[x.desired > 0]
        native = self.response(aim()[0])
        self.match = float(np.max(abs(native-self.f[0,:,2:].T)))
        need(self.match < 1.e-9, 'direct aperture assembly')
        self.marked = port(self.spots)
        self.entry = self.evaluate(self.original)

    def response(self, directions):
        x, y = manifold(directions, self.bs, 2)
        out = (y[:, :, None]*x[:, None, :]).reshape(-1,4)
        if self.aperture is not None:
            x, y = manifold(directions, self.ris, 6)
            y *= complex_power((2*np.pi*10./WAVE) * directions[:, :1])
            out += (y[:, :, None]*x[:, None, :]).reshape(-1,36) @ self.aperture.T
        return out

    def evaluate(self, w):
        v = self.x.metrics(w[None], self.f)
        cov = vector(w @ w.conj().T)
        a = self.marked @ cov
        need(abs(np.vdot(w, w).real-1.) < 1.e-8 and
             max(abs(v['pattern'][0, self.x.desired>0] - a)) < 1.e-8, 'power and target response')
        return dict(rate=float(v['rate'][0]), sinr=v['sinr'][0].tolist(), marks=a.tolist(),
                    nmse=float(v['nmse'][0]), overlap=float(v['overlap'][0]))

    def moments(self, orders):
        naz, nel, na, nz = orders
        r = np.sqrt(.5)
        az = (np.arange(naz)+.5)*(2*np.pi/naz)-np.pi
        wz = np.full(naz, 2*np.pi/naz)
        whole = self.integral(az, wz, *gauss(nel,-r,r), gram=True)
        first = np.zeros(16)
        for a,b,u,v in SPOTS:
            first += self.integral(*gauss(na,*np.radians([a,b])),
                                   *gauss(nz,*np.sin(np.radians([u,v]))), gram=False)[0]
        return Moments(whole[1], first, whole[0])

    def integral(self, az, wa, z, wt, gram):
        first = np.zeros(16)
        second = np.zeros((16,16))
        u = np.vstack((np.cos(az), np.sin(az)))
        stride = max(1,8192//len(az))
        for j in range(0, len(z), stride):
            v = z[j:j+stride]
            w = np.outer(wt[j:j+stride], wa).ravel()
            d = np.empty((len(v), len(az), 3))
            d[:, :, :2] = np.sqrt(1-v*v)[:,None,None]*u.T[None]
            d[:, :, 2] = v[:, None]
            f = port(self.response(d.reshape(-1, 3)))
            first += w @ f
            if gram:
                f *= np.sqrt(w)[:, None]
                second += f.T @ f
        return first, second


class Moments:
    """Sums use physical solid angles, with the two sectors as unit targets."""
    def __init__(self, gram, focus, total):
        self.gram, self.focus, self.total = [np.asarray(z,dtype=float) for z in (gram, focus, total)]
        need(self.gram.shape == (16,16) and self.focus.shape == (16,) and self.total.shape == (16,),
             'moments')
        need(np.max(abs(self.gram-self.gram.T)) < 1.e-9 and
             min(np.linalg.eigvalsh(self.gram)) > -1.e-9 * max(1., np.trace(self.gram)),
             'symmetric positive semidefinite quadratic form')
        self.minimum = float(min(np.linalg.eigvalsh(hermitian(self.total))))
        need(self.minimum > 1.e-7, 'observability')

    def evaluate(self, w):
        z = vector(w @ w.conj().T)
        cross = self.focus @ z
        energy = z @ self.gram @ z
        need(cross >= -1.e-10 and energy > 1.e-15, 'solid-angle amplitude')
        scale = max(0., float(cross / energy))
        error = 1. - scale*cross/SUPPORT
        need(-1.e-9 <= error <= 1.+1.e-12, 'solid-angle NMSE')
        return dict(error=float(error), scale=scale, cross=float(cross), energy=float(energy))

    def dump(self):
        return {k:getattr(self,k).tolist() for k in ('gram','focus','total')}
