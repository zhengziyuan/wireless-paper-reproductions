"""Two-dimensional fallback when a batched minorant hits several faces."""
from __future__ import annotations
from itertools import combinations

import numpy as np
from scipy.optimize import brentq

from channels import require


def solve(t, c, antenna, mode, *, gradient=None, curvature=None, base=None,
          minor_gradient=None, minor_curvature=None, objective_before=0.):
    from block_moves import faces, unconstrained, improvement
    normals, bounds, tol = faces(t[None], antenna, c["region_upper"])
    a, b, eps = normals[0], bounds[0], tol[0]
    require(np.allclose(c["region_lower"], -c["region_upper"]) and
            c["minimum_distance"] == .5, "symmetric original region")
    if mode == "ZF":
        g = minor_gradient[None]
        q = minor_curvature[None]
        s = base[None]
        x0 = unconstrained(g, q, s)[0]
    else:
        require(mode == "MRT" and curvature > 0, "MRT subproblem")
        g = gradient[None]
        q = np.atleast_1d(curvature)
        s = None
        x0 = gradient/curvature

    def value(x):
        with np.errstate(invalid="ignore", divide="ignore"):
            obj, d = improvement(x[None], g, q, s)
        return obj[0], d[0]

    v = []
    for i, j in combinations(range(len(b)), 2):
        line = a[[i, j]]
        if abs(np.linalg.det(line)) > 1e-13:
            vertex = np.linalg.solve(line, b[[i, j]])
            if (a@vertex - b).max() <= eps:
                v.append(vertex)
    require(v, "bounded spacing polygon")
    v = np.asarray(v)
    candidates = [x0, np.zeros(2), *v]
    for normal, bound in zip(a, b):
        edge = v[np.abs(v@normal - bound) <= 3*eps]
        if len(edge) < 2:
            continue
        direction = np.array([-normal[1], normal[0]])
        end = edge@direction
        left, right = end.min(), end.max()
        p = normal*bound
        if s is not None:
            # Intersection of the edge with every positive-log interval.
            intercept = base + minor_gradient@p - minor_curvature*(p@p)/2
            slope = minor_gradient@direction
            discr = slope**2 + 2*minor_curvature*intercept
            if np.any(discr <= 0):
                continue
            root = np.sqrt(discr)
            left = max(left, np.max((slope - root)/minor_curvature))
            right = min(right, np.min((slope + root)/minor_curvature))
        if right - left <= 1e-14:
            continue

        def derivative(x):
            val, d = value(p + x*direction)
            return d@direction if np.isfinite(val) else np.nan

        for fraction in (0., 1e-13, 1e-10, 1e-7, 1e-4):
            d = (right - left)*fraction
            x, y = left + d, right - d
            dx, dy = derivative(x), derivative(y)
            if np.isfinite(dx + dy):
                if dx > 0 > dy:
                    peak = brentq(derivative, x, y, xtol=1e-16, rtol=1e-15)
                    candidates.append(p + peak*direction)
                break
    certified = []
    scale = max(1., abs(objective_before))*1e-10
    for x in candidates:
        if not np.all(np.isfinite(x)):
            continue
        violation = max(0., (a@x - b).max())
        if violation > eps:
            continue
        val, d = value(x)
        if not np.isfinite(val) or not np.isfinite(d).all():
            continue
        gap = max(0., ((v - x)@d).max())
        if gap <= scale and val >= -1e-12:
            certified.append((gap, violation, x))
    require(certified, "unresolved minorant support")
    gap, violation, step = min(certified, key=lambda row: row[0])
    return step, dict(global_objective_gap_upper_bound=gap,
                      maximum_normalized_constraint_violation=violation)
