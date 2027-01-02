"""A common conjugate-field convention, with configurable RIS reference points."""
from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
COOP = HERE.parent
sys.path[:0] = [str(COOP), str(COOP/'updated')]

from geometry import USERS, WAVE, coordinates, links, location, need, phase, unit
from moments import Channel


@dataclass(frozen=True)
class Geometry:
    leo: np.ndarray
    tx: np.ndarray
    ris: np.ndarray
    rx: np.ndarray
    user: np.ndarray
    geo: np.ndarray
    gt: np.ndarray


def offsets(normal, initial, shape, pitch, centered=False):
    axes = np.asarray(coordinates(normal, np.array(initial, float)))
    indices = np.indices(shape, dtype=float).reshape(2, -1).T
    if centered:
        indices -= (np.array(shape)-1.)/2
    return pitch*(indices @ axes)


def layout(cfg, profile):
    need(cfg.signed and profile in ('signed', 'scalar', 'plane', 'sphere', 'center'), 'layout')
    latitudes = (cfg.single,) if cfg.single else (-2.5, 0., 2.5)
    leo = np.array([location(x, 100., 550_000.) for x in latitudes])
    tx = np.array([offsets(-unit(p), [1, 0, 0], cfg.antenna_shape, .25) for p in leo])
    user = np.array([location(x, y) for x, y in USERS])
    ris = np.array([location(x, y+.001) for x, y in USERS])
    rx = np.array([offsets(unit(u-p), [0, 0, 1], (5, cfg.cells//5), 1., profile == 'center')
                   for u, p in zip(user, ris)])
    if profile in ('signed', 'scalar'):
        rx = -rx
    return Geometry(leo, tx, ris, rx, user, location(0, 100., 36_000_000.), location(0))


def increments(ray, shift):
    """Stable D' - D for ray = destination - origin, shift = q_destination - q_origin."""
    d = np.linalg.norm(ray)
    tangent = shift @ (ray/d)
    across = shift - tangent[..., None]*(ray/d)
    excess = np.sum(across**2, axis=-1) / (np.linalg.norm(ray+shift, axis=-1) + d + tangent)
    return tangent, excess


def fields(cfg, profile):
    """Return link columns and the phase rotation from plane to physical commands.

    The beam enters h^H w. A path of length D contributes exp(+i k D) to h.
    The stored command is the conjugate of the physical reflection coefficient.
    """
    g = layout(cfg, profile)
    raw = links(cfg)
    rotation = np.ones_like(raw['r'])
    if profile == 'signed':
        return raw, rotation
    # Keep the same d, a, t, gains and scattering statistics. The scalar-only
    # control also preserves both old incoming RIS steering factors exactly.
    raw['gd'] = raw['gd'].conj()
    for u, (p, q) in enumerate(zip(g.ris, g.rx)):
        v = g.geo-p
        if profile == 'scalar':
            raw['gr'][u] *= phase(np.linalg.norm(v))**2
            continue
        for j, s in enumerate(g.leo):
            raw['b'][j, u] = phase(-q @ unit(s-p))
        raw['gr'][u] = phase(np.linalg.norm(v))*phase(-q @ unit(v))
        if profile in ('sphere', 'center'):
            first, extra = increments(g.user[u]-p, -q)
            # The RIS normal points at this terminal. First order gives zero.
            need(np.max(abs(first)) < 1.e-12, 'transverse panel')
            step = phase(first+extra)
            raw['r'][u] *= step
            rotation[u] = step.conj()
    return raw, rotation


def channels(cfg, profile):
    raw, rotation = fields(cfg, profile)
    return [Channel(cfg, direct, raw) for direct in (False, True)], rotation
