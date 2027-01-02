"""Raised sites, front-lobe certificates and a rebuilt propagation model.

Distances are in metres. Element 0 on each RIS stays at the prescribed
reference corner. The feed and subsurface conventions are in ../propagation.
"""

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
COOP = HERE.parent
sys.path.insert(0, str(COOP/'mount'))
from pointing import LAT, SITES, mixtures
from propagate import offsets, increments
from geometry import (EARTH, WAVE, NOISE, USERS, location, geo_pattern, gt_gain,
                      coordinates, unit, phase, need)

HEIGHTS = {'A': (6., 6.), 'B': (1.5, 6.)}      # receiver, RIS corner
GT = location(0.)
GEO = location(0., 100., 36_000_000.)
NORTH = np.array([0., 0., 1.])
AXIS = np.array([1., 0., 0.])
SHAPE = (5, 5)
PITCH = 1.
SCALE = (WAVE/(4.*np.pi))**2/NOISE
LAYOUTS = ((-2.5, 4, 4), (0., 4, 4), (2.5, 4, 4),
           (1.25, 6, 8), (1.25, 4, 12), (2.5, 6, 8), (2.5, 4, 12))


def directions(points):
    return points/np.linalg.norm(points, axis=-1, keepdims=True)


def certified_normal(u, rays, zenith):
    """Support-function upper bound plus a feasible, strictly front-facing axis.

    In B some u dot s_j are negative. The common positive zenith component
    keeps mixtures away from zero. A positive product alone would not be
    sufficient because both cosines could be negative.
    """
    need(abs(np.linalg.norm(u)-1.) < 1.e-12 and
         np.max(abs(np.linalg.norm(rays, axis=1)-1.)) < 1.e-12 and
         min(rays@zenith) > 0., 'unit rays in an open hemisphere')

    def bound(w):
        d = w@rays
        return .5*(d@u+np.linalg.norm(d))

    w = min(mixtures(u, rays), key=bound)
    need(min(w) >= 0. and abs(w.sum()-1.) < 1.e-12, 'mixing weights')
    h = u+unit(w@rays)
    need(np.linalg.norm(h) > 1.e-10, 'nonzero supporting direction')
    n = unit(h)
    incidence = rays@n
    outgoing = n@u
    need(min(incidence) > 0. and outgoing > 0., 'strict front-lobe solution')
    lower = min(incidence)*outgoing
    upper = bound(w)
    need(abs(upper-lower) < 1.e-11, 'angular primal and dual disagree')
    return n, w, float(lower), float(upper)


def angular(n, out, source):
    """The q=1 joint *power* multiplier for this incoming ray."""
    a, b = n@unit(source), n@unit(out)
    need(min(a, b) > 0. and max(a, b) <= 1.+1.e-12, 'physical front-lobe ray')
    return a*b


@dataclass(frozen=True)
class Site:
    index: int
    user: np.ndarray
    corner: np.ndarray
    normal: np.ndarray
    weights: np.ndarray
    lower: float
    upper: float
    shifts: np.ndarray


@lru_cache(maxsize=2)
def sites(tag):
    hu, hp = HEIGHTS[tag]
    result = []
    for i, (lat, lon) in enumerate(USERS):
        u = location(lat, lon, hu)
        p = location(lat, lon+.001, hp)
        n, w, a, b = certified_normal(unit(u-p), directions(SITES-p), unit(p))
        q = offsets(n, NORTH, SHAPE, PITCH)
        need(q.shape == (25, 3) and np.max(abs(q@n)) < 1.e-12 and not q[0].any(),
             'RIS corner and plane')
        result.append(Site(i, u, p, n, w, a, b, q))
    return tuple(result)


def geo_link(x):
    """New GEO range, boresight separation, power gain and phase at x."""
    ray = x-GEO
    d = np.linalg.norm(ray)
    cross = np.linalg.norm(np.cross(unit(GT-GEO), unit(ray)))
    pattern = geo_pattern((2.*np.pi/WAVE)*cross)
    return 1.e6*SCALE*pattern/d**2, phase(d), pattern


def links(cfg, tag):
    """Build all link columns and reference gains from the raised coordinates."""
    need(tag in HEIGHTS and cfg.signed and cfg.cells == 25, 'elevation or array')
    count, users, n = cfg.counts
    leo = (cfg.single,) if cfg.single else (-2.5, 0., 2.5)
    need(len(leo) == count and users == 6, 'link dimensions')
    d = np.empty((count, users, n), complex)
    a = np.empty_like(d)
    b = np.empty((count, users, cfg.cells), complex)
    r = np.empty((users, cfg.cells), complex)
    gd = np.empty(users, complex)
    gr = np.empty_like(r)
    t = np.empty((count, n), complex)
    rotation = np.empty_like(r)
    nn = np.empty((count, users))
    nr = np.empty_like(nn)
    ng = np.empty(count)
    gn = np.empty(users)
    gp = np.empty_like(gn)
    for site in sites(tag):
        i, x, p = site.index, site.user, site.corner
        n0, q, out = site.normal, site.shifts, x-p
        linear, extra = increments(out, -q)
        step = phase(linear+extra)
        r[i] = phase(np.linalg.norm(out))*step
        rotation[i] = step.conj()
        value, gd[i], _ = geo_link(x)
        gn[i] = 10.*value
        value, delay, _ = geo_link(p)
        gp[i] = value*angular(n0, out, GEO-p)
        gr[i] = delay*phase(-q@unit(GEO-p))
    for j, lat in enumerate(leo):
        sat = location(lat, 100., 550_000.)
        qtx = offsets(-unit(sat), AXIS, cfg.antenna_shape, .25)

        def column(x):
            ray = x-sat
            return phase(np.linalg.norm(ray))*phase(-qtx@unit(ray))

        for site in sites(tag):
            i, x, p = site.index, site.user, site.corner
            d[j, i], a[j, i] = column(x), column(p)
            b[j, i] = phase(-site.shifts@unit(sat-p))
            nn[j, i] = 1000.*SCALE/np.linalg.norm(x-sat)**2
            nr[j, i] = (100.*SCALE/np.linalg.norm(p-sat)**2 *
                        angular(site.normal, x-p, sat-p))
        v = sat-GT
        zenith = unit(GEO-GT)
        theta = np.rad2deg(np.arctan2(np.linalg.norm(np.cross(zenith, v)), zenith@v))
        t[j] = column(GT)
        ng[j] = 100.*gt_gain(theta)*SCALE/np.linalg.norm(v)**2
    gain = dict(nn=nn, nr=nr, ng=ng, gn=gn, gr=gp)
    all_fields = dict(d=d, a=a, b=b, r=r, gd=gd, gr=gr, t=t)
    need(all(np.isfinite(z).all() and np.min(z) > 0. for z in gain.values()), 'power gains')
    need(max(np.max(abs(abs(z)-1.)) for z in all_fields.values()) < 1.e-12, 'propagation phases')
    return dict(**all_fields, gain=gain), rotation


def segment_minimum(origin, endpoint):
    """Minimum signed radial clearance among a broadcast collection of segments."""
    v = endpoint-origin
    t = np.clip(-np.sum(origin*v, axis=-1)/np.sum(v*v, axis=-1), 0., 1.)
    return float(np.min(np.linalg.norm(origin+t[..., None]*v, axis=-1))-EARTH)


def rectangle(ref, normal, axis, shape, pitch):
    """Flat surrogate outer frame, extending half a pitch past the edge centres."""
    axes = np.asarray(coordinates(normal, axis))
    lo, hi = np.full(2, -.5*pitch), (np.asarray(shape)-.5)*pitch
    corners = np.asarray(list(product(*zip(lo, hi))))@axes+ref
    nearest = np.clip(-axes@ref, lo, hi)@axes+ref
    return corners, float(np.linalg.norm(nearest)-EARTH)


def transmitter_geometry():
    feeds, edge = [], []
    for lat, rows, cols in LAYOUTS:
        center = location(lat, 100., 550_000.)
        normal = -unit(center)
        feeds.append(center+offsets(normal, AXIS, (rows, cols), .25))
        corners, closest = rectangle(center, normal, AXIS, (rows, cols), .25)
        need(closest > 549_999., 'orbital aperture')
        edge.append(corners)
    return np.vstack(feeds), np.vstack(edge)


def site_evidence(site, tag, emitters, frames):
    i, x, p, q = site.index, site.user, site.corner, site.shifts
    out, n = unit(x-p), site.normal
    blocks = p+q
    rays = directions(SITES-p)
    f = (rays@n)*(out@n)
    fg = angular(n, x-p, GEO-p)
    corners, close = rectangle(p, n, NORTH, SHAPE, PITCH)
    # Every point between the planar frames and the terminal is contained
    # in this convex hull. A single affine functional certifies the hull.
    zenith = unit(p)
    all_vertices = np.vstack((corners, x, frames, GEO))
    support = float(np.min(all_vertices@zenith)-EARTH)
    low_direct = segment_minimum(x, emitters)
    low_feed = segment_minimum(blocks[:, None], emitters[None])
    low_last = segment_minimum(blocks, x)
    need(min(low_direct, low_feed, low_last, close, support) > 0.,
         'a terminal ray or ideal frame intersects the sphere')
    need(support <= min(low_direct, low_feed, low_last, close)+1.e-8,
         'support check on all endpoints')
    aimed = np.vstack((SITES, GEO))
    centers = directions(aimed-p)@n
    local_in = directions(aimed[None]-blocks[:, None])@n
    local_out = directions(x-blocks)@n
    # Test both individual signs even for the displaced transmit elements.
    all_in = directions(emitters[None]-blocks[:, None])@n
    need(min(all_in.min(), local_out.min()) > 0., 'partial back-face incidence')
    rel = local_in*local_out[:, None]/(centers*(out@n))-1.
    incidence = rays@out
    a, b = increments(x-p, -q)
    error = max(abs(np.linalg.norm(x-p-q, axis=1)-np.linalg.norm(x-p)-(a+b)))
    need(error < 1.e-10, 'stable path differences')
    # Cauchy-Schwarz and the ball support direction give both sides.
    d = site.weights@rays
    bound = .5*(out@d+np.linalg.norm(d))
    need(abs(min(f)-bound) < 1.e-11 and abs(bound-site.upper) < 1.e-11, 'angular certificate')
    return dict(profile=tag, user=i+1, normal=n.tolist(), weights=site.weights.tolist(),
                lower=site.lower, upper=site.upper, leo_factor=f.tolist(), geo_factor=float(fg),
                ray_dot=incidence.tolist(), outgoing=float(n@out), smallest_incoming=float(all_in.min()),
                smallest_outgoing=float(local_out.min()), max_factor_shift=float(abs(rel).max()),
                user_geo_pattern=float(geo_link(x)[2]), panel_geo_pattern=float(geo_link(p)[2]),
                range_m=float(np.linalg.norm(x-p)), direct_m=low_direct, incident_m=low_feed,
                terminal_m=low_last, frame_m=close, support_m=support, increment_error_m=float(error))



def aperture_checks(tag):
    """Bound the long-path linearization and verify its sign on physical rays."""
    from geometry import Setup
    from clean_model import Wide

    maxima = dict(direct=0., protected=0., incident=0., geo=0., final=0.)
    counts = Counter()

    def ray(label, reference, displacement, generated):
        # Exact three-dimensional lengths, including both moving endpoints.
        length = np.linalg.norm(reference+displacement, axis=-1)
        delta = np.angle(generated*phase(length).conj())
        norm = np.linalg.norm(displacement, axis=-1)
        d = np.linalg.norm(reference)
        if label == 'final':
            bound = 0.
        else:
            bound = (2*np.pi/WAVE)*norm**2/(2*(d-norm))
        # The carrier argument for GEO can exceed nine billion radians.
        need(np.max(abs(delta)-bound) < 1.e-5, 'array phase or orientation: '+label)
        maxima[label] = max(maxima[label], float(np.max(abs(delta))))
        counts[label] += int(np.size(delta))

    layouts = [Setup(signed=True)]
    for lat in (1.25, 2.5):
        layouts.extend([Setup(signed=True, single=lat), Wide(signed=True, single=lat)])
    for cfg in layouts:
        raw, _ = links(cfg, tag)
        orbits = (cfg.single,) if cfg.single else (-2.5, 0., 2.5)
        for j, lat in enumerate(orbits):
            sat = location(lat, 100., 550_000.)
            q = offsets(-unit(sat), AXIS, cfg.antenna_shape, .25)
            ray('protected', GT-sat, -q, raw['t'][j])
            for s in sites(tag):
                i = s.index
                ray('direct', s.user-sat, -q, raw['d'][j, i])
                step = s.shifts[:, None]-q[None, :]
                cascade = raw['b'][j, i, :, None]*raw['a'][j, i, None, :]
                ray('incident', s.corner-sat, step, cascade)
        if not cfg.single:
            for s in sites(tag):
                ray('geo', s.corner-GEO, s.shifts, raw['gr'][s.index])
                ray('final', s.user-s.corner, -s.shifts, raw['r'][s.index])
    need(counts == dict(direct=1440, protected=240, incident=36000, geo=150, final=150),
         'finite-length checks')
    return dict(rays=dict(counts), max_abs_phase_rad=maxima)


def relative_phase():
    """A change of height cannot always be undone by changing RIS commands.

    Take element zero of each LEO transmit array. For each RIS cell compare
    the via/direct field ratio to the corresponding GEO ratio. Common final
    path, command and receiver phase cancel. Only unit phasors enter here.
    """
    from geometry import Setup

    def ratios(tag):
        base, _ = links(Setup(signed=True), tag)
        extra, _ = links(Setup(signed=True, single=1.25), tag)
        out = np.empty((6, 4, 25), complex)
        for j, (raw, k) in enumerate(((base, 0), (base, 1), (extra, 0), (base, 2))):
            via = raw['a'][k, :, 0, None]*raw['b'][k]*raw['r']
            leo = via*raw['d'][k, :, 0, None].conj()
            geo = raw['gr']*raw['r']*raw['gd'][:, None].conj()
            out[:, j] = leo*geo.conj()
        return out

    observed = ratios('B')*ratios('A').conj()
    sources = np.vstack((SITES, GEO))
    rows, worst = [], 0.
    for a, b, measured in zip(sites('A'), sites('B'), observed, strict=True):
        need(a.index == b.index and np.array_equal(a.corner, b.corner), 'fixed corner')
        # Difference of squared direct ranges, divided by their sum.
        x, y = a.user-sources, b.user-sources
        shift = (x+y)@(a.user-b.user)/(np.linalg.norm(x, axis=1)+np.linalg.norm(y, axis=1))
        rays = directions(sources-a.corner)
        turn = -(rays[:-1]-rays[-1])@(b.shifts-a.shifts).T
        predicted = phase((shift[:-1]-shift[-1])[:, None]+turn)
        worst = max(worst, float(np.max(abs(np.angle(measured*predicted.conj())))))
        rows.append(dict(user=a.index+1, corner_rad=np.angle(predicted[:, 0]).tolist(),
                         max_abs_rad=float(abs(np.angle(predicted)).max()),
                         max_mount_rad=float(abs(np.angle(phase(turn))).max())))
    need(worst < 1.e-5 and abs(rows[2]['corner_rad'][1]) < 1.e-8,
         'via/direct phase invariant and common radial control')
    return dict(comparisons=observed.size, max_residual_rad=worst, rows=rows)


def geometry():
    """Check the exact centre rays, protected rays and a supporting half-space."""
    # Obtuse, repeated ray: the bisector solution is still strictly front-facing.
    a = np.array([0., 0., 1.])
    u = np.array([np.sqrt(.96), 0., -.2])
    _, _, low, high = certified_normal(u, np.tile(a, (4, 1)), a)
    need(abs(low-.4) < 1.e-12 and abs(high-.4) < 1.e-12, 'obtuse-ray control')
    tx, frames = transmitter_geometry()
    emitters = np.vstack((tx, GEO))
    gt_min = segment_minimum(GT, emitters)
    gt_rise = float(np.min((np.vstack((emitters, frames))-GT)@unit(GT)))
    need(abs(gt_min) < 1.e-8 and gt_rise > 0., 'GT is a surface endpoint only')
    rows = [site_evidence(s, t, emitters, frames) for t in HEIGHTS for s in sites(t)]
    need(len(rows) == 12 and min(min(v['ray_dot']) for v in rows if v['profile'] == 'B') < 0.,
         'both user heights and the obtuse view')
    return dict(heights_m=HEIGHTS, leo_latitudes=LAT, leo_slots=len(tx), other_sources=1,
                phase_controls={tag: aperture_checks(tag) for tag in HEIGHTS},
                B_vs_A=relative_phase(),
                segments_per_site=len(emitters)*26+25, gt_segments=len(emitters),
                gt_clearance_m=gt_min, gt_min_projection_m=gt_rise, sites=rows)
