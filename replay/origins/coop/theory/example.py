"""Figure 4 at I/N=0.12. Run with Python, NumPy and SciPy. No data files."""
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'propagation'))
from wave_solve import solve_one
from clean_model import banks, designs
from propagate import channels
from geometry import need
from replay import decode, independent
from angles import ap_objective, mr_objective, starts


def product(A, B):
    """E[(y' A y)(y' B y)] for y = (standard real normal vector, 1)."""
    return (np.trace(A)*np.trace(B)
            + 2*np.sum(A[:-1, :-1]*B[:-1, :-1])
            + 4*A[:-1, -1]@B[:-1, -1])


def moments(x, j, u):
    """Independent real-quadratic route, conditional on the shared RIS-user link."""
    ch = x.ch
    I = np.eye(ch.m)
    R = np.column_stack((np.sqrt(ch.rv/2)*I, 1j*np.sqrt(ch.rv/2)*I, ch.r[u]))
    # r=R y, z=Z y, conditional scatter variance f=y' B y.
    Z = np.outer(ch.a[j, u], ch.b[j, u]*x.phase[u]) @ R
    Z[:, -1] += ch.d[j, u]
    A = (Z.conj().T @ Z).real
    B = ch.av[j, u]*(R.conj().T @ R).real
    B[-1, -1] += ch.dv[j, u]
    n = ch.n
    Q = Z @ Z.conj().T + np.trace(B)*np.eye(n)
    e4 = product(A, A) + 2*(n+1)*product(A, B) + n*(n+1)*product(B, B)
    return Q, e4


def audit_tts(row, pair):
    """Build all 18 second and fourth moments. Sum contributions at each receiver."""
    label = 'MR-TTS-PA'
    x, lam, rho, p = decode(row, pair, label)
    ch, cfg = x.ch, x.ch.cfg
    Q = np.empty((*p.shape, ch.n, ch.n), complex)
    e4 = np.empty_like(p)
    for j, u in np.ndindex(p.shape):
        Q[j, u], e4[j, u] = moments(x, j, u)
    q = np.trace(Q, axis1=-2, axis2=-1).real
    variance = e4-q*q
    idx = np.arange(ch.u)
    cross = np.einsum('jiab,juba->jiu', Q, Q).real
    cross[:, idx, idx] = 0
    psi = ch.t[:, :, None]*ch.t[:, None, :].conj() + ch.tv[:, None, None]*np.eye(ch.n)
    leak = np.einsum('jab,juba->ju', psi, Q).real
    reflected = np.sum(ch.gr*ch.r*x.phase, axis=1)
    geo_cross = 2*(ch.gd.conj()*reflected).real
    offset = 1 + ch.gv + abs(ch.gd)**2 + abs(reflected)**2 + geo_cross
    signal = np.sum(p*q*q, axis=0)
    own = np.sum(p*variance, axis=0)
    other = np.einsum('jiu,ju->i', cross, p)
    gamma = signal/(own+other+offset)
    watts = p*q
    gt = np.sum(p*leak)
    cost = (np.einsum('jiu,i->ju', cross, lam) + lam*e4
            + rho[0]*leak/cfg.limit + rho[1:, None]*q/cfg.power)
    xi = np.max(lam*q*q/cost)
    upper = xi/(1-xi)

    target = row['methods'][label]
    expected = x.mr(True).intf[:, idx, idx]
    np.testing.assert_allclose(variance, expected, rtol=1.e-9, atol=1.e-12)
    np.testing.assert_allclose(gamma, target['sinr'], rtol=1.e-9)
    np.testing.assert_allclose(watts.sum(axis=1), target['power'], atol=1.e-10)
    np.testing.assert_allclose([gt, upper], [target['gt'], target['upper']], rtol=1.e-9)
    need(gt <= cfg.limit+1.e-8 and max(watts.sum(axis=1)) <= cfg.power+1.e-7, 'budget')
    j, u = watts[:, 0].argmax(), 0
    beam = dict(satellite=int(j+1), user=int(u+1), coefficient=p[j, u], q=q[j, u],
                e4=e4[j, u], variance=variance[j, u], watts=watts[j, u],
                gt=p[j, u]*leak[j, u], mean_direct=np.vdot(ch.d[j, u], ch.d[j, u]).real,
                mean_ris=np.vdot(x.path[j, u], x.path[j, u]).real,
                mean_cross=2*np.vdot(ch.d[j, u], x.path[j, u]).real,
                trace_covariance=q[j, u]-np.vdot(x.h[j, u], x.h[j, u]).real)
    return dict(method=label, largest_for_user1=beam, signal=signal.tolist(),
                self_interference=own.tolist(), other_users=other.tolist(),
                geo_cross=geo_cross.tolist(), geo_and_noise=offset.tolist(),
                sinr=gamma.tolist(), per_satellite_W=watts.sum(axis=1).tolist(),
                gt=gt, upper=upper, max_variance_error=np.max(abs(variance-expected)))


def angle_error(fun, v, step=1.e-5):
    """Central differences in every real angle at an off-solution point."""
    grad = fun(v)[1]
    finite = np.empty_like(grad)
    for key in np.ndindex(v.shape):
        a, b = v.copy(), v.copy()
        a[key] *= np.exp(1j*step)
        b[key] *= np.exp(-1j*step)
        finite[key] = (fun(a)[0]-fun(b)[0])/(2*step)
    np.testing.assert_allclose(finite, grad, rtol=1.e-5, atol=2.e-8)
    return dict(variables=v.size, max_abs_error=np.max(abs(finite-grad)),
                max_abs_derivative=np.max(abs(grad)))


def calculate():
    cfg = next(c for f, limit, c in designs() if f == 4 and limit == .12)
    index = banks()['multi'][cfg]
    row = solve_one(cfg, index, 'sphere')
    pair, _ = channels(cfg, 'sphere')
    ch = pair[0]
    w = independent(*decode(row, pair, 'AP-AO'), 'AP-AO')[-1]
    p = decode(row, pair, 'MR-TTS-PA')[-1]
    v = starts(ch, 1)
    audit = audit_tts(row, pair)
    errors = {'AP_user1': angle_error(ap_objective(ch, w, 0), v[0]),
              'MR_TTS': angle_error(mr_objective(ch, p, True, .5), v)}
    results = {}
    for name, item in row['methods'].items():
        need(item['certified'], name)
        summary = {k: item[k] for k in ('value', 'upper', 'gap', 'power', 'gt')}
        if 'control' in item:
            control = item['control']
            summary.update(winner=control['winner'], trials=control['trials'])
            if 'outer' in control:
                summary.update(progress=control['progress'],
                               endpoint_gradient=control['endpoint_phase_gradient'])
        results[name] = summary
    return dict(figure=4, case=f'M{index:03d}', profile=row['profile'],
                setup=row['settings'], methods=results, tts=audit, gradient=errors)


if __name__ == '__main__':
    print(json.dumps(calculate(), indent=2, allow_nan=False))
