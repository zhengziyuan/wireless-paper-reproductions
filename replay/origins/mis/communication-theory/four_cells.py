"""Independent Figure 8 construction and numerical checks of the analytic bounds."""
from cmath import rect
from math import acos, atan, cos, pi, radians, sin, sqrt, tau
import argparse
import json

GAIN = 10**(-20/10)
CELLS = ((0, 0), (0, 1), (1, 0), (1, 1))
TARGETS = (-60, -20, 20, 60)


def verify(condition, text):
    if not condition:
        raise ValueError(text)


def slopes(alpha):
    angle = radians(alpha)
    return (pi/sqrt(2)*sin(angle), pi/sqrt(2)*cos(angle))


def powers(alpha, fixed, slider=None):
    """Sum four physical contributions separately for every placement."""
    b, c = slopes(alpha)
    out = []
    for stop in range(1 if slider is None else 4):
        field = 0j
        for j, (r, l) in enumerate(CELLS):
            z = slider if slider is not None and j == stop else 1
            field += z*fixed[j]*rect(1, r*b+l*c)
        out.append(GAIN*abs(field)**2)
    return out


def certificate():
    b, c = slopes(20)
    B, C = slopes(60)
    gap = c-C
    ratio = sqrt((1+sin(b))/(1+sin(B)))
    delta = 2*atan((ratio-cos(gap/2))/sin(gap/2))
    t = c-delta
    a = (1+sin(b))*sin(delta)
    d = (1+sin(B))*sin(t-C)
    nu = d/(a+d)
    lam = (1+sin(b))*(1+cos(delta))
    other = (1+sin(B))*(1+cos(t-C))
    verify(C < t < c and abs(lam-other) < 2.e-14, 'common gain')
    amp = 2*sqrt(lam)
    arc = 2*acos((amp-2)/2)
    required = 2*lam-4
    h = (B-b)/2
    cross = max(2*abs(u+rect(cos(h), gap)) for u in (-1, sin(h)))
    verify(2*arc < 2.41 < min(tau-2*B, b+B), 'unchanged cell pair')
    verify(cos(2*B) < -.5 and cross < 2.5 < 2.66 < required,
           'excluded assignments')

    # Uniform Schur-complement margins for all slider phases.
    rho = nu*delta+(1-nu)*(t-C)
    norm_c = 2*max(nu*cos(b), -((1-nu)*cos(B)))
    mu = lam-2
    lower = lam-rho-rho**2/mu
    mixed = 4*max(abs(cos(b)), abs(cos(B)))/mu
    verify(.78 < nu < .80 and rho < .4 and norm_c < 1.17 < 1.33 < mu,
           'diagonal block')
    verify(lower > 2.8 > 2.2 > mixed, 'mixed determinant coefficient')

    # Common fixed-only optimum. A sign change forces a weak row at both rays.
    fixed = 8+8*cos(B)
    inner = 16*cos(b/2)**2*cos(gap/2)**2
    need = (.37, .61)
    limit = max(x*x+4+4*x*abs(cos(y)) for x, y in zip(need, (b, B)))
    verify(4 < limit < fixed < inner and B-b < tau-2*B and b+B < pi,
           'fixed aperture endpoint bounds')
    verify(4*sin(gap/4) < .97 < sum(need), 'fixed aperture cannot switch sign')
    numbers = dict(b=[b, B], c=[c, C], t=t, delta=delta, nu=nu, lam=lam,
                   max_phase_gap=2*arc, required_correlation=required,
                   rejected_correlation=cross, rho=rho, norm_upper=norm_c,
                   schur_lower=lower, mixed_upper=mixed, flip_limit=4*sin(gap/4),
                   fixed_endpoint=limit)
    return numbers, GAIN*4*lam, GAIN*fixed


def calculate():
    constants, upper, control = certificate()
    x = rect(1, -constants['t'])
    y = rect(1, -constants['c'][1])
    moving = (1, x, -1j, 1j*x)
    idle = (1, y, 1, y)
    profile, users, ref = [], [], []
    for j in range(-360, 361):
        angle = j/4
        row = powers(angle, moving, -1)
        baseline = powers(angle, idle)[0]
        profile.append([angle, *row, baseline])
        if angle in TARGETS:
            users.append(row)
            ref.append(baseline)
    error = max(abs(sum(row[1:5])-16*GAIN) for row in profile)
    schedule = [g.index(max(g)) for g in users]
    score = min(map(max, users))
    verify(schedule == [2, 2, 3, 3] and error < 1.e-12, 'positions and energy')
    verify(abs(score-upper) < 1.e-12 and abs(min(ref)-control) < 1.e-12,
           'attainment by physical phases')
    return dict(constants=constants, upper=upper, mobile=score,
                fixed_upper=control, fixed=min(ref), energy_error=error,
                by_user=users, zero_based_stops=schedule), profile


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', action='store_true', help='print angular SNR as CSV')
    options = parser.parse_args()
    result, profile = calculate()
    if options.profile:
        print('azimuth_deg,position_1,position_2,position_3,position_4,static')
        for row in profile:
            print(*row, sep=',')
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
