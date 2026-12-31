"""Non-coherent streams, independent user channels, one shared RIS-user link per terminal."""
import numpy as np
from geometry import links, need


def outer(x):
    return x[..., :, None] * x[..., None, :].conj()


def inner(a, b):
    return (a.conj()*b).sum(axis=-1)


def pairs(a, b):
    return a.conj() @ np.swapaxes(b, -1, -2)


def mv(A, x):
    return (A @ x[..., None])[..., 0]


def square(z):
    return z.real*z.real + z.imag*z.imag


def norm2(x):
    return square(x).sum(axis=-1)


def diag(a):
    return a.diagonal(axis1=-2, axis2=-1)


class Channel:
    def __init__(self, cfg, direct_only=False, physical=None):
        self.cfg = cfg
        self.j, self.u, self.n = cfg.counts
        self.m = cfg.cells
        x = links(cfg) if physical is None else physical
        b, c, geo = 10.**(cfg.leo_db/10), 10.**(cfg.ground_db/10), 1000.
        gain = x['gain']
        ru = 0. if direct_only else .02**2 * 10
        self.dv = gain['nn']/(1+b)
        self.av = gain['nr']/(1+b)
        self.rv = ru/(1+c)
        self.tv = gain['ng']/(1+b)
        self.t = x['t'] * np.sqrt(b*self.tv[:, None])
        self.d = x['d'] * np.sqrt(b*self.dv[..., None])
        self.a = x['a'] * np.sqrt(b*self.av[..., None])
        self.b = x['b']
        self.r = x['r'] * np.sqrt(c*self.rv)
        self.cascade = self.b * self.r
        self.gd = x['gd'] * np.sqrt(gain['gn']*geo/(1+geo))
        self.gr = x['gr'] * np.sqrt(gain['gr'][:, None]*geo/(1+geo))
        self.g = self.gr*self.r
        self.gv = gain['gn']/(1+geo) + gain['gr']/(1+geo)*self.m*ru + self.rv*norm2(self.gr)
        self.identity = np.eye(self.n)
        self.psi = outer(self.t) + self.tv[:, None, None]*self.identity
        self.white = self.dv + self.av*self.m*ru
        self.rank = self.rv*self.m
        self.cov = self.white[..., None, None]*self.identity + self.rank*outer(self.a)
        self.trb = self.rank*norm2(self.a)
        self.trc = self.trb + self.n*self.white
        self.var_noise = self.av**2 * self.m*self.rv*(2*ru-self.rv)
        self.leak_const = self.white*norm2(self.t)[:, None] + self.rank*square(inner(self.a, self.t[:, None]))
        self.trace_const = (self.white[:, :, None]*self.trc[:, None, :]
                            + self.trb[:, :, None]*self.white[:, None, :]
                            + self.rank**2*square(pairs(self.a, self.a)))
        self.default = np.ones((self.u, self.m), complex)

    def moments(self, phase):
        need(phase.shape == (self.u, self.m) and np.max(abs(abs(phase)-1.)) < 1e-9,
             "RIS unit modulus")
        return State(self, phase)

    def adjoint(self, phase, dm, dg):
        # df = 2 Re <dm, dh> + 2 Re <dg, d(geo)> on the real tangent space
        v = (inner(dm, self.a)[..., None]*self.cascade).sum(axis=0) + dg.conj()[:, None]*self.g
        return -2*(v*phase).imag


class State:
    def __init__(self, ch, phase):
        self.ch = ch
        self.phase = phase
        self.path = ch.a * (ch.cascade*phase).sum(axis=-1)[..., None]
        self.h = ch.d + self.path
        self.geo = ch.gd + (ch.g*phase).sum(axis=1)
        self.offset = 1. + ch.gv + square(self.geo)

    def active(self, beam):
        """Independent streams use downlink vectors W[j, user, antenna]."""
        ch = self.ch
        p = norm2(beam)
        H = square(pairs(self.h, beam))
        desired = diag(H).sum(axis=0)
        H[:, np.arange(ch.u), np.arange(ch.u)] = 0.
        D = H + ch.white[..., None]*p[:, None] + ch.rank*square(pairs(ch.a, beam))
        leakage = (square(inner(ch.t[:, None], beam)) + ch.tv[:, None]*p).sum()
        return desired, D.sum(axis=(0, 2))+self.offset, p.sum(axis=1), leakage

    def mr(self, tts):
        return MR(self, tts)


class MR:
    """Positive denominator split for statistical and instantaneous matched beams."""
    def __init__(self, state, tts):
        self.state = state
        self.tts = tts
        ch, h = state.ch, state.h
        q = norm2(h)
        self.power = q + ch.trc if tts else q
        self.desired = self.power**2
        self.leak = square(inner(ch.t[:, None], h)) + ch.tv[:, None]*self.power
        self.hh, self.ah = pairs(h, h), pairs(ch.a, h)
        temp = ch.white[..., None]*q[:, None] + ch.rank*square(self.ah)
        cross = square(self.hh) + temp
        same = diag(temp).copy()
        if tts:
            self.leak += ch.leak_const
            cross += temp.transpose(0, 2, 1) + ch.trace_const
            # Condition on r. The remaining field is CN(m(r), f(r)*I).
            # The diagonal denominator term equals Var(||h||^2). This avoids
            # subtracting two comparable, potentially very large fourth powers.
            n = ch.n
            corr = ch.av*ch.rv*(ch.trb + 2*inner(h, state.path).real)
            same = (2*same + ch.trb**2 + 2*ch.white*ch.trb + n*ch.white**2
                    + 2*(n+1)*corr + n*(n+1)*ch.var_noise)
        need(np.all(same > 0), "self variance")
        cross[:, np.arange(ch.u), np.arange(ch.u)] = same
        self.intf = cross

    def metrics(self, p):
        return ((p*self.desired).sum(axis=0),
                self.state.offset + np.einsum("jiu,ju->i", self.intf, p),
                (p*self.power).sum(axis=1), (p*self.leak).sum())

    def derivative(self, p, a, b, leak, power):
        """Pull a scalar functional of signal, denominator, leakage and power back to angles."""
        s = self.state
        ch, h = s.ch, s.h
        weights = b[None, :, None]*p[:, None, :]
        weights[:, np.arange(ch.u), np.arange(ch.u)] = 0.
        sym = weights + weights.transpose(0, 2, 1)
        dm = np.einsum('jik,jik,jin->jkn', sym, self.hh, h)
        w = sym if self.tts else weights
        dm += np.einsum('jik,jik,jin->jkn', ch.rank*w, self.ah, ch.a)
        col = np.einsum('jik,ji->jk', w, ch.white)
        selfgrad = ch.white[..., None]*h + ch.rank*diag(self.ah)[..., None]*ch.a
        if self.tts:
            selfgrad = (2*selfgrad + (2*(ch.n+1)*ch.rv*ch.av)[..., None]*(h+s.path))
        dm += (p*b)[..., None]*selfgrad
        col += p*(2*a*self.power + power[:, None] + leak*ch.tv[:, None])
        dm += col[..., None]*h
        dm += (leak*p*inner(ch.t[:, None], h))[..., None]*ch.t[:, None]
        return ch.adjoint(s.phase, dm, b*s.geo)
