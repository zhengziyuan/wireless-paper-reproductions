"""A no-surface array whose only rays are user taps and the illumination grid.

The baseline Scene stays intact. A separate aperture shortens the array seen
by the field generator, visibility guard, masks, and adjoint before evaluation.
"""
from copy import copy
import math
import numpy as np

from positions import need
from channels import rotation, diff
from model import Aperture, K0, TINY
from scope import DIST, TOL, CHANGE, FLOOR, stable, boundary, mask
from horizon import CUT

GUARD = 1.e-9
MATERIAL = 1.e-7


class DirectAperture(Aperture):
    def __init__(self, original):
        self.__dict__ = vars(original).copy()
        n = 2*self.k + 66
        need(self.u.shape[1] == n+2 and not self.unmasked, 'front-side direct control')
        self.u = self.u[:, :n].copy()
        self.offset = self.offset[:, :n].copy()

    def response(self, angle):
        R = rotation(angle)
        local = self.u @ R
        c = local[:, None, :, 2]
        delay = self.pos @ local.swapaxes(1, 2) + self.offset[:, None, :]
        phase = delay * K0
        amplitude = self.peak * (np.maximum(c, 0.) if self.b else c > 0.)
        steering = (np.cos(phase) + 1j*np.sin(phase)) * amplitude
        user = steering[:, :, :2*self.k] * self.taps
        user = user.reshape(len(angle), len(self.pos), self.k, 2).sum(axis=3)
        field = np.concatenate((user, steering[:, :, 2*self.k:]), axis=2)
        # An empty last axis makes the inherited adjoint append no extra ray.
        return field, steering[:, :, :0], (angle, R, c, steering)


def direct(scene):
    need(not scene.enabled and (scene.limits[:3] > 0.).all() and not scene.archive,
         'rotating BS with the RIS disabled')
    x = copy(scene)
    x.bs = DirectAperture(scene.bs)
    return x


def status(x, states):
    w, t, a = states
    cache = x.channels(a)
    c = mask(cache)
    guard = np.min(np.abs(c), axis=1)
    d = x.diagnostics(w, t, a)
    scores = x.evaluate(w, t, a)
    r, slack = boundary(x, states, dict(rotation_residual=d['rotation']), guard)
    side = np.maximum.reduce([d['precoder'], d['phases'], r, slack])
    ordinary = np.maximum.reduce([d['precoder'], d['phases'], d['rotation']])
    square = np.sum(scores['pattern']**2, axis=1)
    targets = scores['pattern'][:, x.desired > 0.]
    need(targets.shape == (x.size, 2), 'two designated powers')
    need((stable(x, cache) & (d['overlap'] > FLOOR) & (d['inv'] > 0.)
          & (square > TINY)).all(), 'admissible state')
    need(max(float(np.max(d[k])) for k in ('box', 'modulus', 'power_error')) < 1.e-9,
         'physical constraints')
    need(np.all(d['phases'] == 0.), 'no phase variables')
    return dict(rate=d['rate'], nmse=d['nmse'], utility=d['utility'], A=d['overlap'],
                B=square, c=guard, T1=targets[:, 0], T2=targets[:, 1],
                ordinary=ordinary, w=d['precoder'], rotation=d['rotation'],
                branch=r, slack=slack, side=side, g=scores['rotation'][:, :3],
                power_error=d['power_error'], box=d['box'], rays=c, field=cache[0])


def audit_pair(raw, states):
    x = direct(raw)
    old, new = status(raw, states), status(x, states)
    delta = {}
    for k in ('rate', 'nmse', 'utility', 'w', 'g', 'field', 'A', 'B'):
        delta[k] = float(np.max(np.abs(old[k] - new[k])))
        need(delta[k] <= 1.e-8, ('physical invariance', k, delta[k]))
    need(np.array_equal(old['rays'][:, :-2] > 0., new['rays'] > 0.),
         'common physical sides')
    old['bridge'] = np.min(np.abs(old['rays'][:, -2:]), axis=1)
    return x, old, new, delta


def perturb(angles, limits, index):
    b = angles.copy()
    j = (index % 6) // 2
    step = DIST[index // 6][1] * (1 if index % 2 == 0 else -1)
    b[:, j] = np.clip(b[:, j] + step, -limits[j], limits[j])
    return b


def probes(raw, x, states, old, new):
    """Exactly the twelve prescribed trials. A 12-bit field retains every decision."""
    w, t, a = states
    flags = {k: np.zeros(x.size, dtype=np.int64)
             for k in ('moved', 'valid', 'old_valid', 'switch', 'old_switch',
                       'guard', 'weak', 'retired')}
    peak = {q+name: np.zeros(x.size) for name, _ in DIST for q in ('', 'old_')}
    best = np.zeros(x.size)
    best_axis = np.full(x.size, -1)
    guard_move = np.full(x.size, np.inf)
    bridge_move = np.full(x.size, np.inf)
    max_error = 0.
    for j in range(12):
        b = perturb(a, x.limits, j)
        moved = (a != b).any(axis=1)
        here = x.channels(b)
        prior = raw.channels(b)
        d = x.metrics(w, x.field(here, t))
        e = raw.metrics(w, raw.field(prior, t))
        max_error = max(max_error, float(np.max(abs(d['utility']-e['utility']))))
        positive = (d['overlap'] > FLOOR) & (d['inv'] > 0.)
        valid = moved & positive & stable(x, here)
        old_valid = moved & (e['overlap'] > FLOOR) & (e['inv'] > 0.) & stable(raw, prior)
        live = mask(here)
        full = mask(prior)
        bridge = np.min(np.abs(full[:, -2:]), axis=1)
        guard_move = np.minimum(guard_move,
                                np.where(moved, np.min(abs(live), axis=1), np.inf))
        bridge_move = np.minimum(bridge_move, np.where(moved, bridge, np.inf))
        need(np.array_equal(live > 0., full[:, :-2] > 0.), 'matched physical trial side')
        need(np.array_equal(old_valid, valid & ((raw.b == 2) | (bridge > GUARD))),
             'only the removed two-ray guard may reject a new candidate')
        switched = np.any((new['rays'] > 0.) != (live > 0.), axis=1)
        old_switched = np.any((old['rays'] > 0.) != (full > 0.), axis=1)
        tests = dict(moved=moved, valid=valid, old_valid=old_valid,
                     switch=valid & switched, old_switch=old_valid & old_switched,
                     guard=moved & ~stable(x, here), weak=moved & ~positive,
                     retired=valid & ~old_valid)
        for k, v in tests.items():
            flags[k] += v.astype(np.int64) << j
        name = DIST[j//6][0]
        gain = np.where(valid, d['utility']-new['utility'], 0.)
        old_gain = np.where(old_valid, e['utility']-old['utility'], 0.)
        peak[name] = np.maximum(peak[name], gain)
        peak['old_'+name] = np.maximum(peak['old_'+name], old_gain)
        best_axis[gain > best] = j
        best = np.maximum(best, gain)
    need(max_error < 1.e-8, 'trial utilities unchanged by removing disconnected paths')
    new_clear = (new['side'] <= TOL) & (best <= CHANGE)
    old_clear = ((old['side'] <= TOL)
                 & (np.maximum(peak['old_micro'], peak['old_tick']) <= CHANGE))
    return dict(**flags, **peak, best_axis=best_axis, c_move=guard_move,
                bridge_move=bridge_move, clear=new_clear, old_clear=old_clear), max_error


def xy_fit(N, g, offsets):
    """Enumerate sparse conic representations in R², independently of NNLS.

    A two-dimensional cone projection is zero, one ray, or the target
    represented by two independent generators. Skip unresolved near-parallel
    pairs and report the polar and complementarity checks afterwards.
    """
    best = (float(np.linalg.norm(g)), 0., ())
    lengths = np.linalg.norm(N, axis=1)
    for j, v in enumerate(N):
        if not lengths[j]:
            continue
        a = float(v @ g) / float(v @ v)
        if a > 0.:
            best = min(best, (float(np.linalg.norm(g-a*v)), a*offsets[j], ((j, a),)))
        for k in range(j):
            w = N[k]
            det = v[0]*w[1] - v[1]*w[0]
            if abs(det) <= 1.e-14 * lengths[j] * lengths[k]:
                continue
            a = float((w[1]*g[0] - w[0]*g[1]) / det)
            b = float((v[0]*g[1] - v[1]*g[0]) / det)
            if a >= 0. and b >= 0.:
                err = float(np.linalg.norm(g - (a*v+b*w)))
                best = min(best, (err, a*offsets[j]+b*offsets[k], ((j, a), (k, b))))
    price = np.zeros(len(N))
    for k, value in best[2]:
        price[k] = value
    return price


def normal_test(x, a, info):
    """Exact box contacts, two-dimensional cone, then independent roll."""
    J = diff(a[:, :3], rotation(a[:, :3]))[:, :, :, 2]
    out = []
    for j, (r, c, g) in enumerate(zip(a[:, :3], info['rays'], info['g'], strict=True)):
        near = np.flatnonzero(abs(c) <= CUT)
        contacts = np.flatnonzero(abs(r[:2]) >= x.limits[:2])
        U = x.bs.u[j, near]
        A = (U @ J[j].T) * np.where(c[near] > 0., -1., 1.)[:, None]
        need(np.all(A[:, 2] == 0.), 'roll does not alter the visibility normal')
        K = np.eye(2)[contacts] * np.sign(r[contacts, None])
        N = np.vstack((A[:, :2], K))
        slack = np.r_[abs(c[near]), np.zeros(len(contacts))]
        price = xy_fit(N, g[:2], slack)
        projection = price @ N
        residual = g[:2] - projection
        roll = (0. if abs(r[2]) >= x.limits[2] and r[2]*g[2] > 0. else g[2])
        lengths = np.linalg.norm(N, axis=1)
        live = lengths > 1.e-14
        denom = max(1., np.linalg.norm(g))
        polar = np.max((N[live] @ residual)/lengths[live], initial=0.) / denom
        orthogonal = abs(float(residual @ projection)) / (denom**2)
        err = math.hypot(float(np.linalg.norm(residual)), roll)
        bill = float(price @ slack)
        side = max(err, bill, info['w'][j])
        out.append(dict(fit=err, charge=bill, side=side, rays=int(len(near)),
                        polar=float(polar), perpendicular=float(orthogonal)))
    return {k: np.array([r[k] for r in out]) for k in out[0]}
