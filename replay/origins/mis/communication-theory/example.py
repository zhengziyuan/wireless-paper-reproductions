"""Figure 7 and a Figure 11 point, using only geometry and the Python standard library."""
from cmath import phase, rect
from itertools import product
from math import cos, exp, log, pi, radians, remainder, sin, sqrt, tau
import argparse
import json

ANGLES = (-60, -20, 20, 60)
GAIN = 10**(-20/10)


def check(ok, label):
    if not ok:
        raise ValueError(label)


def slope(az, row_axis=True):
    return pi/sqrt(2) * (sin if row_axis else cos)(radians(az))


def received(b, fixed, moving):
    """Direct physical sum for every legal stop. Angles in radians."""
    n = len(moving)
    slots = len(fixed)-n+1 if n else 1
    out = []
    for s in range(slots):
        w = list(fixed)
        for j, angle in enumerate(moving):
            w[s+j] += angle
        out.append(GAIN*abs(sum(rect(1, a+i*b) for i, a in enumerate(w)))**2)
    return out


def distance(rows, floor):
    """Shortest 1-D trip preserving the given SNR, including the return."""
    last = {0: 0}
    for g in rows:
        last = {s: min(h+abs(s-r) for r, h in last.items())
                for s, v in enumerate(g) if v >= floor}
        if not last:
            return None
    return min(h+s for s, h in last.items())


def figure7():
    a, b = slope(20), slope(60)
    gaps = [b-a, 2*a, b-a, tau-2*b]
    check(min(gaps) == b-a and max(gaps) == gaps[-1], 'covering arcs')
    bounds = [4*GAIN*cos(r/2)**2 for r in (b, (b-a)/2)]
    fixed = [0., 0.]
    # Start with coincident beams. Equalize the two positive user gains.
    left, right = 0., b
    for _ in range(55):
        t = (left+right)/2
        if received(a, fixed, [t])[0] > received(b, fixed, [t])[0]:
            left = t
        else:
            right = t
    t = (left+right)/2
    check(abs(t-(a+b)/2) < 1.e-12, 'balanced pair')
    rows = [received(slope(az), fixed, [t]) for az in ANGLES]
    start = min(received(slope(az), fixed, [0.])[0] for az in ANGLES)
    score, schedule = max((min(g[s] for g, s in zip(rows, path)), path)
                          for path in product(range(2), repeat=len(ANGLES)))
    check(abs(start-bounds[0]) < 1.e-12 and abs(score-bounds[1]) < 1.e-12, 'attained bounds')
    # Deliberately give the weaker stop 51% probability at these same phases.
    mixed = min(.51*min(g)+.49*max(g) for g in rows)
    rounded = min(map(min, rows))
    profile = []
    for j in range(-360, 361):
        x = j/4
        f, g = received(slope(x), fixed, [t])
        u = received(slope(x), fixed, [])[0]
        profile.append([x, f, g, u])
    return dict(a=a, b=b, slider=t, fixed=start, mobile=score, upper=bounds,
                by_user=rows, zero_based_stops=schedule, trip=distance(rows, score-1.e-12),
                deliberately_biased=dict(mixed=mixed, rounded=rounded, reselected=score)), profile


def smooth(x):
    """Raw soft minimum for the two-cell example. Probability row (cos² t, sin² t)."""
    alpha, beta, theta, *angles = x
    mu = .4
    scores, partials = [], []
    for az, t in zip(ANGLES, angles):
        g, h = (v/GAIN for v in received(slope(az), [alpha, beta], [theta]))
        q = cos(t)**2
        scores.append(q*g+(1-q)*h)
        d = slope(az)+beta-alpha
        r, s = -2*q*sin(d-theta), -2*(1-q)*sin(d+theta)
        partials.append((r+s, s-r, sin(2*t)*(h-g)))
    low = min(scores)
    w = [exp((low-v)/mu) for v in scores]
    grad = [0.]*len(x)
    for k, (r, s, z) in enumerate(partials):
        p = w[k]/sum(w)
        grad[0] -= p*r
        grad[1] += p*r
        grad[2] += p*s
        grad[k+3] = p*z
    return low-mu*log(sum(w)), grad


def difference(step=1.e-5):
    point = [.2, -.45, .87, .52, .84, .12, 1.31]
    value, grad = smooth(point)
    errors = []
    for j, g in enumerate(grad):
        a, b = point.copy(), point.copy()
        a[j] += step
        b[j] -= step
        errors.append(abs(g-(smooth(a)[0]-smooth(b)[0])/(2*step)))
    check(max(errors) < 1.e-8, 'angle derivatives')
    return dict(raw_smooth=value, max_error=max(errors), dimension=len(grad))


def chains(a, b, n):
    """Cell indices linked by the same slider element under stops a and b."""
    if a == b:
        return [[i] for i in range(64)]
    out = []
    for i in range(64):
        if b <= i < b+n:
            continue
        chain = [i]
        while a <= chain[-1] < a+n:
            chain.append(chain[-1]+b-a)
        out.append(chain)
    check(sorted(i for c in out for i in c) == list(range(64)), 'partition')
    return out


def envelope(parts, delta):
    """Exact finite maximization of the common amplitude for two rays."""
    terms = [(len(c), delta*sum(c)) for c in parts]
    cuts = {0., tau}
    for length, d in terms:
        origin = (pi-d) % tau
        cuts.update((origin+j*tau)/length for j in range(length))
    best = (-1., 0.)
    events = sorted(cuts)
    for lo, hi in zip(events, events[1:]):
        mid = (lo+hi)/2
        z = sum(rect(length, remainder(d+length*mid, tau)/(2*length))
                for length, d in terms)
        # On this interval the objective is Re(z exp(i(t-mid)/2)).
        peak = mid-2*phase(z)
        for t in (lo, hi, max(lo, min(hi, peak))):
            best = max(best, ((z*rect(1, (t-mid)/2)).real, t))
    return best


def figure11(n):
    """Four users, one row of 64 fixed elements. n=0 is the stationary control."""
    u, v = slope(60, False), slope(20, False)
    delta = v-u
    slots = 65-n if n else 1
    best = -1.
    for a, b in product(range(slots), repeat=2):
        paths = chains(a, b, n)
        peak, t = envelope(paths, delta)
        if peak > best+1.e-11:
            best, choice = peak, (a, b, t, paths)
    a, b, t, paths = choice
    fixed, moving = [0.]*64, [0.]*n
    for path in paths:
        r = remainder(delta*sum(path)+len(path)*t, tau)/len(path)
        incoming = 0.
        for i in path:
            ratio = remainder(r-delta*i-t, tau)
            outgoing = 0.
            if a != b and a <= i < a+n:
                outgoing = remainder(incoming-ratio, tau)
                moving[i-a] = outgoing
            else:
                check(abs(remainder(incoming-ratio, tau)) < 1.e-10, 'chain closure')
            fixed[i] = remainder(-r/2-u*i-outgoing, tau)
            incoming = outgoing
    rows = [received(slope(az, False), fixed, moving) for az in ANGLES]
    upper = GAIN*best**2
    actual = min(map(max, rows))
    stops = [a, b, b, a]
    error = max(abs(g[s]-upper) for g, s in zip(rows, stops))
    check(error < 1.e-9 and abs(upper-actual) < 1.e-9, 'physical attainment')
    return dict(second=n, slots=slots, pairs=slots**2, amplitude=best, upper=upper,
                score=actual, zero_based_stops=stops, maximum_error=error,
                trip=distance(rows, actual-1.e-8), at_home=min(g[0] for g in rows))


def calculate():
    data, profile = figure7()
    fixed, mobile = figure11(0), figure11(36)
    return dict(figure7=data, gradient=difference(), figure11=[fixed, mobile]), profile


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', action='store_true', help='export Figure 7 directions and powers to stdout')
    options = parser.parse_args()
    if options.profile:
        print('azimuth_deg,position_1,position_2,static')
        for row in figure7()[1]:
            print(*row, sep=',')
    else:
        print(json.dumps(calculate()[0], indent=2, allow_nan=False))
