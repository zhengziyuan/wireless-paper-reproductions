"""Optional outer search using the differential of the optimized SINR."""
import numpy as np
from scipy.optimize import minimize

from geometry import need
from power import Problem, solve, TOL
from angles import ap_objective


def envelope(state, sol, matched):
    """Local sensitivity at a regular optimum. Use feasible values for acceptance."""
    x = sol['v']
    t = sol['t']/state.offset
    w = sol['rho']
    cfg = state.ch.cfg
    g = sol['value']
    if matched is None:
        _, d, _, _ = state.active(x)
        a = np.array([ap_objective(state.ch, x, i)(state.phase[i])[1]
                      for i in range(state.ch.u)])
        return ((t*d)/(t@d))[:, None]*a
    _, d, _, _ = matched.metrics(x)
    return matched.derivative(x, t, -g*t, -g*w[0]/cfg.limit,
                              -g*w[1:]/cfg.power) / (t@d)


def refine(ch, tts, entries, maxiter=60):
    """Start at the best supplied valid design. Report every priced trial's accuracy."""
    k = max(range(len(entries)), key=lambda i: entries[i][0]['value'])
    base, p = entries[k]
    shape = p.shape
    r = dict(at=0, trials=0, worst=0., unresolved=0, status=None, seed=k)
    answer = base, p
    prev = base

    def f(y):
        nonlocal prev, answer
        phase = np.exp(1j*y.reshape(shape))
        state = ch.moments(phase)
        mr = None if tts is None else state.mr(tts)
        a = solve(Problem(state, mr), start=prev)
        prev = a
        r['trials'] += 1
        r['worst'] = max(r['worst'], a['gap'])
        if not a['certified']:
            r['unresolved'] += 1
        if a['certified'] and a['value'] > answer[0]['value']:
            answer = a, phase
            r['at'] = r['trials']
        return -a['value'], -envelope(state, a, mr).ravel()

    opt = minimize(f, np.angle(p).ravel(), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=maxiter, gtol=1.e-6,
                                ftol=1.e-12, maxls=12, maxcor=12))
    sol, phase = answer
    state = ch.moments(phase)
    mr = None if tts is None else state.mr(tts)
    grad = envelope(state, sol, mr)
    need(sol['value'] >= base['value'], "best feasible endpoint")
    r.update(steps=int(opt.nit), status=int(opt.status), value=base['value'],
             infnorm=float(np.max(abs(grad))))
    return sol, phase, r
