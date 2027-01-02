"""Reprice actual commands on both sides of two real angular directions."""
import numpy as np
from freeze_sign import direction, fixed, FACE_EPS, need, maxabs

H = 2.e-4


def signature(fields, theta, coeff, price):
    ref = fields.at(theta)
    p = np.asarray(coeff).ravel()
    return tuple(np.r_[ref.q.ravel() * p > FACE_EPS,
                       ref.R @ p >= 1. - FACE_EPS, np.asarray(price) > FACE_EPS])


def priced(fields, x, ray):
    value, g, coeff, price, upper = fixed(fields.ch, x)
    status = signature(fields, x, coeff, price)
    return float(value), float(upper), float(g @ ray), status


def probes(fields, cmd):
    x = np.asarray(cmd['angles']).ravel()
    base = signature(fields, x, cmd['coeff'], cmd['price'])
    axis = np.zeros(len(x))
    axis[cmd['axis']] = 1.
    for key, ray, slope in [('axis', axis, cmd['component']),
                            ('sine', direction(len(x)), cmd['slope'])]:
        changed = False
        results = []
        for h in (H, .5 * H):
            f, u, d, face = priced(fields, x + h * ray, ray)
            r, v, e, other = priced(fields, x - h * ray, ray)
            changed |= (face != base or other != base)
            # Width of the central slope bracket due to inner pricing alone.
            width = (abs(u - f) + abs(v - r)) / (2 * h)
            results.append(((f - r) / (2 * h), width, (d - e) / (2 * h),
                            max(f, r) - cmd['beta']))
        c, width_c, _, rise_c = results[0]
        s, width_s, curvature, rise_s = results[1]
        rich = (4 * s - c) / 3
        need(np.isfinite([c, s, rich, curvature]).all(), 'directional check')
        yield dict(ray=key, analytic=slope, h_error=abs(slope-c),
                   half_error=abs(slope-s), rich_error=abs(slope-rich),
                   inner_width=max(width_c, width_s), switched=int(changed),
                   curvature=curvature, probe_delta=max(rise_c, rise_s))


def physical_check(fields, cmd):
    """Rebuild power and gradient without calling the original power solver."""
    raw = fields.at(cmd['angles'])
    physical = raw.physical(cmd['coeff'])
    beta = cmd['beta']
    gradient, face = raw.branch(cmd['coeff'], beta, cmd['price'])
    diff = [abs(physical['nominal'] - beta), abs(face['dual'] - cmd['dual']),
            abs(gradient[cmd['axis']] - cmd['component']),
            abs(gradient @ direction(gradient.size) - cmd['slope'])]
    for k in ('sinr', 'watts', 'gt', 'rate', 'nominal', 'lower', 'near', 'spread',
              'margin_W', 'margin_GT', 'load'):
        diff.append(maxabs(np.asarray(physical[k]) - cmd[k]))
    for k in ('price', 'grad', 'a', 'b', 'face_error'):
        diff.append(maxabs(np.asarray(face[k]) - cmd[k]))
    need(max(diff) < 5.e-8 and
         physical['sinr'][cmd['weakest']-1] <= physical['lower'] + 1.e-10 and
         min(cmd['dual'], cmd['bound']) >= physical['near'] - 1.e-8,
         'frozen physical data and price verification')
    return max(diff)
