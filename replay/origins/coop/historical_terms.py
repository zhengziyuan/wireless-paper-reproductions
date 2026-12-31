"""Evaluate documented historical coefficients on a fixed design, for comparison only."""
import numpy as np
from moments import norm2, inner
from geometry import need


def trace_tts(state, pa=False):
    """Source variants of the TTS coefficients. 'pa' selects the AP-phase branch."""
    c = state.ch
    m, n = c.m, c.n
    h, x = state.h, state.path
    q = norm2(h)
    chi5 = c.av*norm2(c.r)[None, :]/m
    chi6 = c.av*c.rv
    same = (c.white*q + 2*c.rank*abs(inner(c.a, h))**2
            + 4*n*chi6*inner(h, x).real
            + (2*m*n**2 + m**2*n)*chi5*chi6 + m*n*(n+1)*chi6**2
            + c.trb**2 + n*c.white**2 + 2*c.white*c.trb)
    old = state.mr(True)
    if pa:
        old.intf += c.white[..., None]*norm2(x)[:, None, :]
        old.power = np.sqrt(same + old.desired)
    ii = np.arange(c.u)
    old.intf[:, ii, ii] = same
    # The archived TTS coefficient held the last direct steering column
    # fixed in this diffuse GT cross term. Use it only for attribution.
    wrong = c.d[:, -1:, :] * np.sqrt(norm2(c.d)/norm2(c.d[:, -1:]))[..., None]
    old.leak += 2*c.tv[:, None]*inner(wrong-c.d, x).real
    need(np.isfinite(old.intf).all(), 'finite historical coefficients')
    return old
