"""Path-length checks and held-policy replay with nonseparable long links."""
import numpy as np

from propagate import WAVE, increments, layout, need, phase, unit
from geometry import EARTH
from moments import norm2, outer


def path_id(cfg):
    n, m = cfg.antenna_shape
    return f'{cfg.single:g}-{n}x{m}-{cfg.cells}'


def clearance(cfg, profile):
    """Smallest ray radius, assuming a smooth sphere for a clearance check only."""
    g = layout(cfg, profile)
    tx = np.vstack((g.geo[None, :], (g.leo[:, None, :]+g.tx).reshape(-1, 3)))

    def minimum(start, end):
        v = end-start
        t = np.clip(-np.sum(start*v, axis=-1)/np.sum(v*v, axis=-1), 0., 1.)
        return float(np.min(np.linalg.norm(start+t[..., None]*v, axis=-1)))

    low = minimum(g.gt, tx[1:])
    for p, q, dst in zip(g.ris, g.rx, g.user):
        panel = p+q
        low = min(low, minimum(dst, tx), minimum(dst, panel), minimum(panel[:, None, :], tx[None, :, :]))
    return max(0., EARTH-low)


def finite(cfg):
    """Return residual rotations from signed tangent waves to every finite ray.

    No optimizer is involved. The reference gain of each link is kept fixed.
    """
    g = layout(cfg, 'sphere')
    j, u, n = cfg.counts
    scalars = dict(layout=path_id(cfg), cells=cfg.cells, latitude=cfg.single,
                   rows=cfg.antenna_shape[0], columns=cfg.antenna_shape[1],
                   min_leg_m=np.inf, max_leg_m=0., longest_path_error_m=0., tangent_error=0.,
                   min_incident_cosine=1., max_ru_inverse_range_change=0.)
    corr = dict(d=np.empty((j, u, n), complex), t=np.empty((j, n), complex),
                incident=np.empty((j, u, n, cfg.cells), complex), gr=np.empty((u, cfg.cells), complex))

    def field(key, ray, delta, test, spherical=False):
        first, beyond = increments(ray, delta)
        D = np.linalg.norm(ray)
        exact = np.linalg.norm(ray+delta, axis=-1)
        approx = D+first
        err = np.max(abs((approx-exact)+beyond))
        scalars['longest_path_error_m'] = max(scalars['longest_path_error_m'], float(err))
        diff = max(abs((first-test).ravel()))
        scalars['tangent_error'] = max(scalars['tangent_error'], float(diff))
        peak = float(max(abs(beyond.ravel())) * (2*np.pi/WAVE))
        scalars[key+'_rad'] = max(scalars.get(key+'_rad', 0.), peak)
        if spherical:
            scalars['min_leg_m'] = min(scalars['min_leg_m'], float(D))
            scalars['max_leg_m'] = max(scalars['max_leg_m'], float(D))
            scalars['max_ru_inverse_range_change'] = max(scalars['max_ru_inverse_range_change'],
                                                         float(np.max(abs(D/exact-1.))))
        return phase(beyond)

    for a, (s, q) in enumerate(zip(g.leo, g.tx)):
        corr['t'][a] = field('lt', g.gt-s, -q, -q @ unit(g.gt-s))
    for i, (r, v, dst) in enumerate(zip(g.ris, g.rx, g.user)):
        field('ru', dst-r, -v, np.zeros(len(v)), True)
        corr['gr'][i] = field('gr', r-g.geo, v, -v @ unit(g.geo-r))
        normal = unit(dst-r)
        for source in (*g.leo, g.geo):
            scalars['min_incident_cosine'] = min(scalars['min_incident_cosine'],
                                                 float(normal @ unit(source-r)))
        for a, (s, q) in enumerate(zip(g.leo, g.tx)):
            corr['d'][a, i] = field('lu', dst-s, -q, -q @ unit(dst-s))
            shift = v[None, :, :]-q[:, None, :]
            test = (-q @ unit(r-s))[:, None] + (-v @ unit(s-r))[None, :]
            corr['incident'][a, i] = field('lr', r-s, shift, test)
    need(scalars['tangent_error'] < 1.e-12 and scalars['longest_path_error_m'] < 4.e-8,
         'path expansion vs literal element distances')
    for name in ('scalar', 'sphere', 'center'):
        scalars[name+'_clearance_needed_m'] = clearance(cfg, name)
    return corr, scalars


def scaled(state, desired, denominator, power, leakage, offset):
    """Hold controls, then contract ALL transmit powers by one common multiplier."""
    cfg = state.ch.cfg
    power_ratio, gt_ratio = float(max(power)/cfg.power), float(leakage/cfg.limit)
    scale = 1./max(1., power_ratio, gt_ratio)
    raw = desired/denominator
    feasible = desired/(denominator+(1./scale-1.)*offset)
    need(np.min(feasible) > 0 and np.all(np.isfinite(raw)) and scale > 0., 'held policies')
    return dict(raw=float(raw.min()), minimum=float(feasible.min()), scale=scale, gt_ratio=gt_ratio,
                power_ratio=power_ratio, sum_rate=float(np.log2(1.+feasible).sum()),
                **{f'sinr_{i+1}': float(x) for i, x in enumerate(feasible)})


def held(state, fast, coeff, vectors):
    # For deterministic AP and MR-S, hold the actual complex beam vectors.
    # MR-TTS continues to use the measured fast channel with the saved coefficients.
    values = state.mr(True).metrics(coeff) if fast else state.active(vectors)
    return scaled(state, *values, state.offset)


def full(state, fast, coeff, vectors, residual=None):
    """Direct dense contraction. U need not factor into transmit and receive axes."""
    ch = state.ch
    d, t, gr = ch.d, ch.t, ch.gr
    U = ch.a[..., :, None]*ch.b[..., None, :]
    if residual is not None:
        U = U * residual['incident']
        d = d * residual['d']
        t = t * residual['t']
        gr = gr * residual['gr']
    psi = outer(t)+ch.tv[:, None, None]*ch.identity
    r = state.phase*ch.r
    offset = 1.+ch.gv+abs(ch.gd+(gr*r).sum(axis=1))**2
    w = (U @ r[None, :, :, None])[..., 0]
    h = d+w
    B = ch.rv*(U @ U.conj().swapaxes(-1, -2))
    f = ch.dv+ch.av*(norm2(ch.r)+ch.m*ch.rv)
    Q = outer(h)+B+f[..., None, None]*ch.identity
    if fast:
        trace = np.trace(B, axis1=-1, axis2=-2).real
        q = norm2(h)+trace
        second = q*q+np.sum(abs(B)**2, axis=(-2, -1))
        second += 2*np.einsum('jun,junm,jum->ju', h.conj(), B, h).real
        mixed = q*f+ch.av*ch.rv*(trace+2*np.sum(h.conj()*w, axis=-1).real)
        f2 = f*f+ch.av**2*ch.rv*(ch.m*ch.rv+2*norm2(ch.r))
        fourth = second+2*(ch.n+1)*mixed+ch.n*(ch.n+1)*f2
        tx = np.trace(Q, axis1=-1, axis2=-2).real
        sig = (coeff*tx**2).sum(axis=0)
        C = coeff[..., None, None]*Q
    else:
        sig = (abs(np.sum(h.conj()*vectors, axis=-1))**2).sum(axis=0)
        C = outer(vectors)
    costs = np.einsum('jink,jukn->jiu', Q, C).real
    if fast:
        users = np.arange(ch.u)
        costs[:, users, users] = coeff*fourth
    watts = np.trace(C, axis1=-1, axis2=-2).real.sum(axis=1)
    gt = np.einsum('jnk,jukn->', psi, C).real
    return scaled(state, sig, offset+costs.sum(axis=(0, 2))-sig, watts, gt, offset)
