"""Author-layout and signed-angle satellite channels. All distances are in metres."""
from dataclasses import asdict, dataclass
import math

import numpy as np
from scipy.special import jv

EARTH = 6_378_000.
WAVE = .025
NOISE = 1.380649e-23 * 235.3 * 100e6
USERS = ((-2, 102), (-2, 100), (0, 100), (0, 102), (2, 102), (2, 100))


@dataclass(frozen=True)
class Setup:
    leo_db: float = 20.
    ground_db: float = 10.
    limit: float = .06
    power: float = 50.
    cells: int = 25
    single: float = 0.
    signed: bool = False

    def __post_init__(self):
        need(self.single in (0., 1.25, 2.5) and 0 < self.cells <= 45
             and self.cells % 5 == 0, "array layout")
        need(self.power > 0 and self.limit > 0, "positive budgets")

    @property
    def counts(self):
        return (1, 6, 48) if self.single else (3, 6, 16)

    @property
    def antenna_shape(self):
        return (6, 8) if self.single else (4, 4)

    def fields(self):
        return asdict(self)


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def unit(x):
    return x / np.linalg.norm(x)


def location(lat, lon=100., height=0.):
    a, b = np.array([lat, lon]) / 180 * np.pi
    return (EARTH + height) * np.array([np.cos(a)*np.cos(b), np.cos(a)*np.sin(b), np.sin(a)])


def planar(origin, target, axes, shape, pitch, signed):
    """Two transverse direction cosines. Absolute second cosine mimics acos(azimuth)."""
    d = unit(target - origin)
    a, b = d @ axes[0], d @ axes[1]
    if not signed:
        b = abs(b)
    r, c = np.indices(shape)
    return np.exp((-2j*np.pi*pitch/WAVE) * (r*a + c*b).ravel())


def coordinates(normal, initial):
    v = unit(initial - (normal @ initial)*normal)
    return v, np.cross(normal, v)


def phase(d):
    return np.exp(2j*np.pi*d/WAVE)


def geo_pattern(x):
    # J1(x)/(2x) + 36 J3(x)/x^3 tends to one at boresight.
    if abs(x) < 1e-5:
        return 1. - (5./64)*x*x
    y = jv(1, x)/(2*x) + 36*jv(3, x)/x**3
    need(y >= 0, "empirical GEO pattern outside the tested beam")
    return y


def gt_gain(angle):
    q = .5 / WAVE
    peak = 20*math.log10(q) + 8.4
    plateau = -1 + 15*math.log10(q)
    if angle < 20*math.sqrt(peak - plateau)/q:
        db = peak - .0025*(q*angle)**2
    elif angle < 95/q:
        db = plateau
    elif angle < 33.1:
        db = 29 - 25*math.log10(angle)
    elif angle < 80.:
        db = -9
    else:
        db = -5
    return 10.**(db/10)


def links(cfg):
    jn, un, n = cfg.counts
    m = cfg.cells
    array = cfg.antenna_shape
    need(array[0]*array[1] == n, "antenna count")
    surface = (5, m//5)
    sats = [location(lat, 100., 550_000.) for lat in
            ((cfg.single,) if cfg.single else (-2.5, 0., 2.5))]
    geo = location(0, 100., 36_000_000.)
    gt = location(0)
    gx = unit(gt - geo)
    d = np.empty((jn, un, n), complex)       # LEO to user
    a = np.empty_like(d)                    # LEO to RIS, transmit steering
    b = np.empty((jn, un, m), complex)       # LEO to RIS, receive row
    r = np.empty((un, m), complex)           # RIS to user
    gd = np.empty(un, complex)              # GEO to user
    gr = np.empty((un, m), complex)          # GEO to RIS
    t = np.empty((jn, n), complex)           # LEO to protected terminal
    gain = {k: np.empty(shape) for k, shape in (
        ('nn', (jn, un)), ('nr', (jn, un)), ('ng', (jn,)), ('gn', (un,)), ('gr', (un,)))}
    scale = (WAVE/(4*np.pi))**2 / NOISE
    users = [location(x, y) for x, y in USERS]
    ris = [location(x, y+.001) for x, y in USERS]
    ris_axes = [coordinates(unit(u-l), np.array([0., 0., 1.])) for u, l in zip(users, ris)]
    for j, sat in enumerate(sats):
        axes = coordinates(-unit(sat), np.array([1., 0., 0.]))

        def response(x):
            v = np.linalg.norm(x-sat)
            return phase(v) * planar(sat, x, axes, array, .25, cfg.signed)

        for i, (user, panel) in enumerate(zip(users, ris)):
            d[j, i] = response(user)
            a[j, i] = response(panel)
            b[j, i] = planar(panel, sat, ris_axes[i], surface, 1., cfg.signed).conj()
            gain['nn'][j, i] = 100*10*scale/np.linalg.norm(user-sat)**2
            gain['nr'][j, i] = 100*scale/np.linalg.norm(panel-sat)**2
        t[j] = response(gt)
        angle = np.rad2deg(np.arctan2(np.linalg.norm(np.cross(gx, sat-gt)), (-gx)@(sat-gt)))
        gain['ng'][j] = 100*gt_gain(angle)*scale/np.linalg.norm(gt-sat)**2

    for i, (user, panel) in enumerate(zip(users, ris)):
        r[i] = phase(np.linalg.norm(panel-user))
        for x, key, receive in ((user, 'gn', 10.), (panel, 'gr', 1.)):
            arg = (2*np.pi/WAVE) * np.linalg.norm(np.cross(gx, unit(x-geo)))
            length = np.linalg.norm(x-geo)
            gain[key][i] = 1.e6*geo_pattern(arg)*receive*scale/length**2
        gd[i] = phase(np.linalg.norm(user-geo)).conj()
        gr[i] = (phase(np.linalg.norm(panel-geo))
                 * planar(panel, geo, ris_axes[i], surface, 1., cfg.signed)).conj()
    return dict(d=d, a=a, b=b, r=r, gd=gd, gr=gr, t=t, gain=gain)
