"""Separate channel and received-power checks. Does not import a solver."""
import json
import math
import os

for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.special import j1, jv

from audit_rates import ACTIVE, FIXED, settings
from cold_data import REPLICA, need


def cpx(x):
    return np.asarray(x['real']) + 1j*np.asarray(x['imag'])


def magnitude(x):
    return np.square(np.abs(x))


def wave(distance, wavelength):
    a = (math.tau/wavelength)*distance
    return np.cos(a) - 1j*np.sin(a)


def normal(label, rows, columns):
    """Read both polar coordinates of the same complex draw before slicing."""
    bank = np.random.RandomState(3309957+100*label)
    radius, angle = bank.random_sample((2, 1000, columns, rows)).swapaxes(-2, -1)
    t = math.tau*angle
    return np.sqrt(-np.log(radius))*(np.cos(t)+1j*np.sin(t))


def channel(model, u, db, elements):
    """Build deterministic fields and scatter scales from physical coordinates."""
    item = model['records'][u-1]
    p = item['parameters']
    base = model['layouts'][item['layout']]
    f = np.asarray(base['pos_array'])
    d = np.asarray(base['pos_user']).copy()
    need(p['K'] == 16-u and p['U'] == u and (p['P_T'], p['ground']) == (25., 1.), 'layout')
    need(np.array_equal(np.ravel(base['bore_sight']), [0., 0., -1.]), 'vertical boresight')
    for j in range(u):
        theta = math.tau*j/u
        r = 10. if u > 1 else 0.
        d[16-u+j] = 8000.+r*math.cos(theta), r*math.sin(theta), -5.
    east = elements/200*.01
    tile = np.array([(i*math.sqrt(2.), j*east, i*math.sqrt(2.))
                     for i in range(-2, 3) for j in range(-2, 3)]) + np.ravel(base['pos_RIS'])
    wavelength = p['lambda_c']
    xyz = np.concatenate([d, tile])[:, None, :] - f
    dist = np.linalg.norm(xyz, axis=-1)
    # For vertical boresight, sin(angle) follows directly from transverse distance.
    arg = math.pi*p['D']/wavelength*np.hypot(xyz[:, :, 0], xyz[:, :, 1])/dist
    voltage = .5*j1(arg)/arg + 36*jv(3, arg)/arg**3
    noise = p['k_b']*p['T_cs']*200.e6
    scale = voltage*wavelength/(4*math.pi*dist)*math.sqrt(1.e5/noise)
    factor = 10.**(db/10.)
    sigma = scale/math.sqrt(1.+factor)
    direct = math.sqrt(factor)*sigma*wave(dist, wavelength)
    ground_dist = np.linalg.norm(d[-u:, None]-tile, axis=-1)
    level = elements*.01**2/(400.*wavelength*math.sqrt(2.))
    return direct, sigma, level*wave(ground_dist, wavelength), level


def draws(law, scatter, ids):
    los, sigma, b, level = law
    z, y, x = scatter
    return (los[:16]+z[ids]*sigma[:16], los[16:]+y[ids]*sigma[16:],
            b+level*x[ids, :len(b)])


def ratios(power, noise=1.):
    own = np.diagonal(power, axis1=-2, axis2=-1)
    cross = power*(1.-np.eye(power.shape[-1]))
    return own/(noise+cross.sum(axis=-1))


def sample_link(channels, beam, phase):
    """Combine user amplitudes after multiplying each hop by the transmitted beams."""
    h, g, b = channels
    a = h@beam
    if phase is not None:
        a[..., -b.shape[-2]:, :] += b@(phase[:, None]*(g@beam))
    return ratios(magnitude(a))


def fixed_link(law, beam, phase):
    """Expand E|y|² per beam, without constructing the users' receive covariances."""
    all_means, sigma, b, level = law
    field = all_means@beam
    variance = sigma**2 @ magnitude(beam)
    mean = field[:16].copy()
    diffuse = variance[:16].copy()
    if phase is not None:
        u = len(b)
        mean[-u:] += (b*phase)@field[16:]
        # Average over the random satellite hop with a fixed ground mean. Then
        # include ground scatter acting on the mean and diffuse incident fields.
        diffuse[-u:] += magnitude(b*phase)@variance[16:]
        diffuse[-u:] += level**2*(variance[16:]+magnitude(field[16:])).sum(axis=0)
    return ratios(magnitude(mean)+diffuse)


def intervals(law, bounds):
    means, sigma, b, _ = law
    k = 16-len(b)
    mu = means[:k]
    var = sigma[:k]**2
    cov = mu[:, :, None].conj()*mu[:, None, :] + np.eye(16)*var[:, None, :]
    out = []
    for item in bounds:
        p = np.array(item['prices'])
        v = cpx(item['V'])
        q = np.array(item['shares'])
        need(min(p) >= 0 and min(q) >= 0 and abs(q.sum()-1.) < 1.e-10
             and abs(p.sum()-1.) < 1.e-10 and np.max(abs(magnitude(v).sum(axis=0)-1.)) < 1.e-10,
             'interval vectors')
        n = 0. if item['watts'] is None else 1./item['watts']
        gain = (magnitude(mu@v)+var@magnitude(v))*q
        lower = float(min(ratios(gain, n)))
        weight = cov*p[:, None, None]
        rhs = n*np.eye(16)+weight.sum(axis=0)
        fraction = item['upper']/(1.+item['upper'])
        minimum = float(np.linalg.eigvalsh(fraction*rhs-weight).min())
        out.append((lower-item['lower'], minimum))
    return out


def replay(bank):
    model = json.loads((REPLICA/'instant-inputs.json').read_bytes())
    scatter = (normal(1, 16, 16), normal(2, 25, 16), normal(3, 6, 25))
    inst, stat, tests = [], [], []
    seen = set()
    for _, _, _, i, u, db, elements in settings():
        if i in seen:
            continue
        seen.add(i)
        case = json.loads(bank[f'transferred/case-{i:02}.json'])
        law = channel(model, u, db, elements)
        h, g, b = draws(law, scatter, [0, 17])
        for key in ACTIVE:
            for j, sample in enumerate(case['methods'][key]['samples']):
                need(sample['draw'] == (0, 17)[j], 'snapshot')
                phase = None if key == 'Direct' else np.exp(1j*np.asarray(sample['angles']))
                measured = sample_link((h[j], g[j], b[j]), cpx(sample['beam']), phase)
                rates = np.log2(1.+measured[-u:])
                inst.append((np.max(abs(rates-sample['rates'])),
                             min(measured[:-u])-10**.3))
    for i in range(19):
        s = json.loads(bank[f'common-fields/field-{i:02}.json'])
        u, db = s['U'], s['db']
        law = channel(model, u, db, 28000)
        if i < 18:
            bound = json.loads(bank[f'common-limit-{db}.json'])[u-1]
            tests.extend(intervals(law, bound['bounds']))
        batch = draws(law, scatter, slice(None))
        for key in FIXED:
            d = s['designs'][key]
            beam = cpx(d['W'])
            phase = None if key == 'NoRIS' else cpx(d['phase'])
            if phase is not None:
                need(np.max(abs(magnitude(phase)-1.)) < 1.e-10, 'unit phasors')
            moment = fixed_link(law, beam, phase)
            simulated = sample_link(batch, beam, phase)
            rates = np.log2(1.+simulated)
            y = rates[:, -u:].sum(axis=1)
            outages = (simulated[:, :-u] < s['target']).mean(axis=0)
            stat.append((np.max(abs(moment-d['sinr'])), min(moment[:-u])-s['target'],
                         np.max(abs(y-d['mc']['samples'])), np.max(abs(rates.mean(axis=0)-d['mc']['users'])),
                         np.max(abs(outages-d['mc']['outage']))))
    need((len(inst), len(stat), len(tests)) == (420, 57, 54), 'independent beam counts')
    e, m = np.array(inst).T
    ratio, margin, score, user, outage = np.array(stat).T
    gap, slack = np.array(tests).T
    need(np.isfinite(np.asarray(inst)).all() and np.isfinite(np.asarray(stat)).all()
         and np.isfinite(np.asarray(tests)).all(), 'finite channel checks')
    need(max(e.max(), ratio.max(), score.max(), user.max()) < 1.e-6 and outage.max() == 0.,
         f'independent rate or outage disagreement {e.max()}, {ratio.max()}, {score.max()}, '
         f'{user.max()}, {outage.max()}')
    need(min(m.min(), margin.min()) > -1.e-7, f'protected link mismatch {m.min()}, {margin.min()}')
    need(gap.min() > -1.e-8 and slack.min() > -1.e-9, f'interval mismatch {gap.min()}, {slack.min()}')
    return dict(instant_beams=len(inst), fixed_beams=len(stat), intervals=len(tests),
                fixed_sum_samples=1000*len(stat), max_instant_rate_error=float(e.max()),
                minimum_instant_margin=float(m.min()), max_fixed_sinr_error=float(ratio.max()),
                minimum_fixed_margin=float(margin.min()), max_fixed_sample_error=float(score.max()),
                max_fixed_user_mean_error=float(user.max()), max_outage_error=float(outage.max()),
                minimum_lower_surplus=float(gap.min()), minimum_upper_eigenvalue=float(slack.min()))
