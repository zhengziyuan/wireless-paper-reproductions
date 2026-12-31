"""Block ascent on passive phases, with independent primal/dual power steps."""
import math
import numpy as np
from scipy.optimize import minimize

from geometry import need
from moments import norm2, square, inner
from power import Problem, solve

ANGLE_TOL = 1.e-6
ANGLE_CAP = 3000
AO_TOL = 1.e-5
AO_CAP = 100


def maximize(f, phase):
    before, g = f(phase)
    shape = phase.shape
    theta = np.angle(phase).ravel()
    def objective(x):
        v, grad = f(np.exp(1j*x.reshape(shape)))
        return -v, -grad.ravel()
    steps = calls = 0
    value = before
    for _ in range(4):
        if np.linalg.norm(g) <= ANGLE_TOL or steps >= ANGLE_CAP:
            break
        opt = minimize(objective, theta, jac=True, method='L-BFGS-B',
                       options=dict(maxiter=ANGLE_CAP-steps, gtol=1.e-8, ftol=1.e-15,
                                    maxls=45, maxcor=15))
        theta = opt.x
        phase = np.exp(1j*theta.reshape(shape))
        steps += opt.nit
        calls += opt.nfev
        value, g = f(phase)
    need(value >= before-1.e-10*max(1., abs(before)), "phase descent")
    return phase, dict(initial=float(before), final=float(value), steps=int(steps),
                       calls=int(calls), residual=float(np.linalg.norm(g)),
                       passed=bool(np.linalg.norm(g) <= ANGLE_TOL))


def ap_objective(ch, beam, i):
    """Per-user AP phase block. No other receiver's SINR depends on this block."""
    a = inner(beam, ch.a[:, i, None])
    d = inner(beam, ch.d[:, i, None])
    const = 1. + ch.gv[i] + (ch.white[:, i, None]*norm2(beam) + ch.rank*square(a)).sum()
    coeff = ch.cascade[:, i]
    def evaluate(v):
        g = ch.gd[i] + ch.g[i]@v
        s = d + a*(coeff@v)[:, None]
        amp = square(s)
        desired = amp[:, i].sum()
        amp[:, i] = 0.
        cost = const + square(g) + amp.sum()
        ratio = desired/cost
        factor = s.conj()*a
        direct = factor[:, i]
        interferers = factor.sum(axis=1)-direct
        grad = (direct-ratio*interferers)@coeff - ratio*g.conj()*ch.g[i]
        return float(ratio), -2*(grad*v).imag/cost
    return evaluate


def mr_objective(ch, p, tts, mu):
    """Stable soft minimum and the full squared GT term in the article."""
    def evaluate(v):
        mr = ch.moments(v).mr(tts)
        signal, den, _, leakage = mr.metrics(p)
        ratio = signal/den
        x = np.min(ratio)
        weights = np.exp((x-ratio)/mu)
        diff = leakage-ch.cfg.limit
        y = x - mu*np.log(weights.sum()) - diff*diff
        coeff = weights/weights.sum()/den
        grad = mr.derivative(p, coeff, -coeff*ratio, -2*diff, np.zeros(ch.j))
        return float(y), grad
    return evaluate


def starts(ch, seed):
    gen = np.random.default_rng([3460068, seed])
    return np.exp(2j*np.pi*gen.uniform(size=ch.default.shape))


def phase_summary(rows):
    return dict(stages=len(rows), steps=sum(r['steps'] for r in rows),
                calls=sum(r['calls'] for r in rows),
                residual=max(r['residual'] for r in rows),
                failed=sum(not r['passed'] for r in rows))


def adaptive(ch, base, initial):
    beam = base['v']
    phase = initial.copy()
    last = None
    steps = []
    state = None
    progress = []
    delta = None
    closed = False
    upper_gap = 0.
    for _ in range(AO_CAP):
        vals = []
        for i in range(ch.u):
            f = ap_objective(ch, beam, i)
            phase[i], result = maximize(f, phase[i])
            vals.append(result['final'])
            steps.append(result)
        state = ch.moments(phase)
        trial = solve(Problem(state), start=last)
        value = trial['value']
        upper_gap = max(upper_gap, trial['gap'])
        need(value >= min(vals)-1.e-6*max(1., value), 'power decreased the lower bound')
        beam = trial['v']
        progress.append(value)
        if last is not None:
            delta = abs(value-last['value'])/max(last['value'], 1.e-8)
        last = trial
        if delta is not None and delta < AO_TOL:
            closed = True
            break
    end = max(np.linalg.norm(ap_objective(ch, beam, i)(phase[i])[1]) for i in range(ch.u))
    meta = dict(outer=len(progress), converged=closed, relative=delta, progress=progress,
                endpoint_phase_gradient=float(end), max_power_gap=upper_gap, **phase_summary(steps))
    return last, phase, meta


def two_stage(ch, tts, base, initial):
    """A first RMO solve, one power refresh, smoothing continuation, final power solve."""
    phase = initial.copy()
    phases = []
    phase, row = maximize(mr_objective(ch, base['v'], tts, 1.), phase)
    phases.append(row)
    state = ch.moments(phase)
    mid = solve(Problem(state, state.mr(tts)))
    mu = 1.
    while mu >= .001:
        phase, row = maximize(mr_objective(ch, mid['v'], tts, mu), phase)
        phases.append(row)
        mu *= .5
    state = ch.moments(phase)
    out = solve(Problem(state, state.mr(tts)))
    meta = dict(refresh=mid['value'], max_power_gap=max(mid['gap'], out['gap']),
                progression=[r['final'] for r in phases],
                **phase_summary(phases))
    return out, phase, meta
