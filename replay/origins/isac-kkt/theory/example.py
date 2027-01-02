"""One independently reconstructed ISAC channel and a local derivative test.

Run from this directory with python -B example.py. This reads six public
solver records and a public draw, runs no optimization, and writes no files.
"""
import csv
import io
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
KKT = HERE.parent
BASE = KKT.parent/'isac'
RHO = 10.
NOISE = .001
WAVE = .1
LN2 = np.log(2.)
CASES = {42:(90,90), 43:(90,0), 44:(90,None),
         45:(0,90), 46:(0,0), 47:(0,None)}


def require(value, message):
    if not value:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def close(x, y, eps=1.e-8):
    np.testing.assert_allclose(x, y, atol=eps, rtol=0.)


def unpack(z):
    def complex_pair(name):
        real, imag = np.asarray(z[name])
        return real + 1j*imag
    return complex_pair('w').reshape(4,6), complex_pair('phase'), np.array(z['angles'])


def vector(az, el):
    return np.stack((np.cos(az)*np.cos(el), np.sin(az)*np.cos(el), np.sin(el)), axis=-1)


def direction(data):
    az, el = (data.reshape(-1,2)-.5).T
    return vector(2.*np.pi*az, 2.*np.pi*el/3.)


def channel():
    row = np.loadtxt(BASE/'draws'/'m4k2.csv', delimiter=',', max_rows=1)
    require(row.shape == (61,) and row[0] == 1., 'two-user channel, first draw')
    # Omit the 16 real entries for the original communication initializer.
    users = row[17:49].reshape(2,2,8)
    angles = [direction(v[:, :4]) for v in users]
    taps = [scale*(a[:, 4:6]+1j*a[:, 6:8]) for a, scale in zip(users, (.05,.005), strict=True)]
    bridge = row[49:]
    rays = direction(bridge[:8]).reshape(2,2,3)
    weights = .05*(bridge[8:10]+1j*bridge[10:])
    return angles, taps, rays, weights


def target_grid():
    az = np.repeat(np.arange(-180,181,36), 6)
    el = np.tile(np.arange(-45,46,18), 11)
    d = ((az == 36) & (el == 27)) | ((az == 144) & (el == 9))
    require(len(d) == 66 and d.sum() == 2, 'two illuminated grid directions')
    return vector(np.deg2rad(az), np.deg2rad(el)), d.astype(float)


def rotation(r):
    x,y,z = r
    c,s = np.cos,np.sin
    rx = [[1.,0.,0.], [0.,c(x),-s(x)], [0.,s(x),c(x)]]
    ry = [[c(y),0.,s(y)], [0.,1.,0.], [-s(y),0.,c(y)]]
    rz = [[c(z),-s(z),0.], [s(z),c(z),0.], [0.,0.,1.]]
    return np.asarray(rx) @ ry @ rz


def aperture(side, centre_x, r, users, weights, bridge, grid):
    pos = np.array([(x,y,0.) for y in range(side) for x in range(side)])
    pos = (pos - [(side-1)/2., (side-1)/2., 0.])*(WAVE/2.)
    R = rotation(r)
    close(R.T @ R, np.eye(3), 1.e-13)
    close(np.linalg.det(R), 1., 1.e-13)
    global_pos = pos @ R.T + np.array([centre_x, 0., 0.])
    def response(u):
        z = u @ R[:,2]
        amp = np.sqrt(6.)*np.maximum(z, 0.)
        return np.exp((2j*np.pi/WAVE)*(global_pos @ u.T))*amp
    user = response(users).reshape(side*side, 2, 2)
    h = (user*weights).sum(2)
    return np.column_stack((h, response(grid))), response(bridge)


def field(case, phase, angles, data):
    u, a, b, c = data
    grid, d = target_grid()
    direct, bs = aperture(2, 0., angles[:3], u[0], a[0], b[:, 0], grid)
    if CASES[case][1] is None:
        return direct, d, 0., 0., []
    reflected, ris = aperture(6, 10., angles[3:], u[1], a[1], b[:, 1], grid)
    link = bs @ np.diag(c) @ ris.conj().T
    extra = link @ (phase[:, None]*reflected)
    visible = [(np.linalg.norm(x) > 0.) and (np.linalg.norm(y) > 0.)
               for x,y in zip(bs.T, ris.T, strict=True)]
    return (direct + extra, d, float(np.linalg.norm(link)),
            float(np.linalg.norm(extra)), [bool(v) for v in visible])


def measure(W, F, d):
    Y = F.conj().T @ W
    powers = abs(Y)**2
    signal = np.diag(powers[:2]).copy()
    other = powers[:2].copy()
    np.fill_diagonal(other, 0.)
    interference = other.sum(1) + NOISE
    rates = np.log2(1.+signal/interference)
    p = powers[2:].sum(1)
    A, B, D = d@p, p@p, d@d
    require(A > 1.e-14 and B > 1.e-20, 'finite positive pattern scale')
    inv = A/B
    e = inv*p-d
    error = e@e/D
    close(error, 1.-A**2/(B*D), 1.e-13)
    rate = rates.sum()
    return dict(rate=float(rate), nmse=float(error), utility=float(rate-RHO*error),
                inv=float(inv), overlap=float(A), squared=float(B), signal=signal.tolist(),
                interference=interference.tolist(), per_user=rates.tolist(), spots=p[d>0].tolist())


def gradient_test(W, F, d):
    """Differentiate the fully profiled utility and test the two beam corrections."""
    obs = measure(W, F, d)
    H, S = F[:, :2], F[:, 2:]
    Z = H.conj().T @ W
    s = np.diag(Z)
    I = np.array(obs['interference'])
    T = I + abs(s)**2
    Q = H @ np.diag(abs(s)**2/(LN2*T*I)) @ H.conj().T
    B = np.zeros_like(W)
    B[:, :2] = H*(s/(LN2*I))
    wrong = np.zeros_like(W)
    wrong[:, :2] = H*(s.conj()/(LN2*I))
    Y = S.conj().T @ W
    inv = obs['inv']
    e = inv*(abs(Y)**2).sum(1)-d
    g = (2.*RHO*inv/(d@d))*S @ (e[:, None]*Y)
    analytical = 2.*(B-Q@W-g)
    def score(x):
        return measure(x, F, d)['utility']
    # 48 real partial derivatives. No power retraction for this Euclidean test.
    def derivative(j, scale):
        v = np.zeros_like(W)
        v.flat[j] = scale
        def central(h):
            return (score(W+h*v)-score(W-h*v))/(2.*h)
        return (4.*central(1.e-5)-central(2.e-5))/3.
    g_fd = np.array([derivative(j,1.)+1j*derivative(j,1j)
                     for j in range(W.size)]).reshape(W.shape)
    error = lambda a:float(np.linalg.norm(a-g_fd))
    close(analytical, g_fd, 2.e-6)
    c = np.sum(abs(S)**2, axis=0)
    cap = 2.*RHO*inv/(d@d)*np.sum((3.*inv*c+d)*c)  # P = 1 W
    # With the same -L||Z||² term, flipping L W - g adds a radial error too.
    reversed_rhs = 2.*(B-Q@W+g-2.*cap*W)
    tangent = lambda z:z-W*np.vdot(W,z).real
    close(tangent(reversed_rhs), tangent(2.*(B-Q@W+g)), 1.e-8)
    return dict(corrected=error(analytical), extra_conjugate=error(2.*(wrong-Q@W-g)),
                global_coefficient=float(cap), reversed_rhs=error(reversed_rhs),
                reversed_tangent=float(np.linalg.norm(tangent(reversed_rhs-g_fd))),
                both=error(2.*(wrong-Q@W+g-2.*cap*W)))


def curvature_test(state, data):
    """Compare a coupled tangent model with new evaluations of the independent field."""
    from second_order import local, encode
    from plan import layout
    case = 45
    W, phase, r = state
    point = layout()[0][case]
    require(point.vector() == [2,2,2,2,30,10,0,90,0], 'point 45')
    # Move slightly off the terminal point to make the first derivative informative.
    k = np.arange(W.size).reshape(W.shape)
    v = np.cos(.71*k)+1j*np.sin(.43*k)
    W = W + .01*v
    W = W/np.linalg.norm(W)
    # Some JSON writers round pi/2 outward by a few units in the last place.
    r = np.clip(r, -np.pi/2., np.pi/2.)
    x = point.active([1])
    model = local(x, 0, W, phase, r)
    free = model['free']
    require(np.array_equal(free, [False]*3+[True]*3), 'fixed BS and rotating RIS')
    v -= W*np.vdot(W,v).real
    v *= .35/np.linalg.norm(v)
    a = .20*np.sin(.8*np.arange(36))
    b = .10*np.array([.4,-.7,.2])
    b[np.pi/2.-abs(r[free]) < .001] = 0.
    require(np.linalg.norm(b)>0., 'an interior RIS angle for the perturbation')
    step = np.r_[encode(v), a, b]
    require(len(step) == 87, 'two-user ambient coordinate dimension')
    def score(t):
        beam = W+t*v
        beam = beam/np.linalg.norm(beam)
        angles = r.copy()
        angles[free] += t*b
        require(np.max(abs(angles)) <= np.pi/2., 'angular box')
        field_t, d, *_ = field(case, phase*np.exp(1j*t*a), angles, data)
        return measure(beam, field_t, d)['utility']
    def central(t):
        lo, mid, hi = score(-t), score(0.), score(t)
        return np.array([(hi-lo)/(2.*t), (hi-2.*mid+lo)/t**2])
    predicted = np.array([model['tangent']@step, step@model['H']@step])
    empirical = (4.*central(.0005)-central(.001))/3.
    close(score(0.), model['value'], 1.e-9)
    close(predicted[0], empirical[0], 2.e-6)
    close(predicted[1], empirical[1], 5.e-5)
    return dict(first=predicted[0].item(), second=predicted[1].item(),
                numerical=empirical.tolist(), absolute_errors=abs(predicted-empirical).tolist())


def main():
    data = channel()
    sys.path[:0] = [str(BASE), str(KKT)]
    from plan import layout
    settings = layout()[0]
    results = []
    local = {}
    details = {}
    for case, (bs,ris) in CASES.items():
        require(settings[case].vector() == [2,2,2,2,30,10,bs,ris if ris is not None else -1,0],
                'shape, users, gain, power, weight, angles, visibility')
        obj = read(KKT/'results'/f'run-{case:03d}.json')
        item = obj['example']
        rows = list(csv.DictReader(io.StringIO(obj['csv'])))
        require(item['id'] == case and item['seed'] == 1 and
                [int(row['seed']) for row in rows] == list(range(1,101)) and
                all(int(row['id']) == case for row in rows), 'local draw sequence')
        arrays = {key:np.array([float(row[key]) for row in rows]) for key in ('rate','nmse','utility')}
        local[case] = arrays
        close(arrays['utility'], arrays['rate']-RHO*arrays['nmse'])
        channel_scores = {}
        for stage in ('previous', 'solution'):
            W, phase, r = unpack(item[stage])
            close(np.linalg.norm(W)**2, 1.)
            close(abs(phase), np.ones(36))
            require(np.all(abs(r) <= np.deg2rad(np.repeat([bs, ris or 0], 3))+1.e-13),
                    'angles in radians')
            F, d, strength, contribution, common_rays = field(case, phase, r, data)
            obs = measure(W, F, d)
            channel_scores[stage] = obs['utility']
        close(channel_scores['previous'], float(rows[0]['start_utility']))
        for key in ('rate', 'nmse', 'utility', 'overlap', 'inv'):
            close(obs[key], float(rows[0][key]))
        results.append(dict(id=case, link_norm=strength, reflected_norm=contribution,
                            common_rays=common_rays, first=obs,
                            local_mean={k:float(y.mean()) for k,y in arrays.items()},
                            local_se={k:float(y.std(ddof=1)/10.) for k,y in arrays.items()}))
        if case == 45:
            details['angles_deg'] = np.rad2deg(r).tolist()
            details['gradient_errors'] = gradient_test(W, F, d)
            details['curvature'] = curvature_test((W, phase, r), data)
            # A power-budget change scales the signal and all unwanted streams.
            ratio = 10.**.2
            scaled = measure(np.sqrt(ratio)*W, F, d)
            close(scaled['signal'], ratio*np.asarray(obs['signal']))
            close(scaled['interference'], NOISE+ratio*(np.asarray(obs['interference'])-NOISE))
            close(scaled['nmse'], obs['nmse'])
            close(scaled['inv'], obs['inv']/ratio)
            details['hypothetical_rate_at_32_dBm'] = scaled['rate']
    # These compare local designs before selecting across source settings.
    paired = {}
    for left,right in ((42,45), (45,46), (42,44)):
        differences = {}
        for key in ('rate','nmse','utility'):
            dx = local[left][key] - local[right][key]
            differences[key] = dict(mean=float(dx.mean()), se=float(dx.std(ddof=1)/10.),
                                    up=int((dx>1.e-8).sum()), down=int((dx < -1.e-8).sum()))
        paired[f'{left}-{right}'] = differences
    return dict(local=results, details_for_45=details, paired=paired)


if __name__ == '__main__':
    print(json.dumps(main(), indent=2, allow_nan=False))
