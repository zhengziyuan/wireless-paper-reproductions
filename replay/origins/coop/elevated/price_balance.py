"""Close an otherwise open AP power step on a single satellite.

Two normalized resource loads permit a one-dimensional price search. The
phase commands are fixed throughout. Only a replayed feasible policy and a
full-direction bound can close the bracket, irrespective of optimizer status.
"""

import numpy as np
from scipy.optimize import least_squares

from angles import AO_CAP, AO_TOL, ap_objective, maximize, phase_summary
from experiment import pack
from geometry import need
from power import Problem, TOL, solve
from replay import decode, independent
from stage_prices import alternate, certify, details


def weighted(problem, r):
    """Minimize the worst stream price at resource weights (r, 1-r)."""
    c = problem.c
    need(problem.mr is None and c.j == 1 and 0. <= r <= 1., 'single-satellite AP')
    rho = np.array([r, 1.-r])

    def sample(y):
        # User prices stay interior. The final logit fixes the common offset.
        x = np.r_[y, 0.]
        t = np.exp(x-x.max())
        t /= t.sum()
        block = problem.matrix(t, rho)
        z, den = block.fractions(t, rho)
        need(np.all((z > 0.) & (z < 1.)) and np.min(den) > 0., 'stream fractions')
        return t, block, z, den

    def residual(y):
        z = sample(y)[2]
        return np.log(z[:-1])-np.log(z[-1])

    def jacobian(y):
        # Envelope theorem for each maximizing direction. Differentiate log z.
        t, b, z, den = sample(y)
        d = (b.signal/z[:, None]-b.total)/den[:, None]
        return (d[:-1]-d[-1])@(np.diag(t)-np.outer(t, t))[:, :-1]

    opt = least_squares(residual, np.zeros(c.u-1), jac=jacobian, bounds=(-32., 32.),
                        xtol=2.e-14, ftol=2.e-14, gtol=2.e-14, max_nfev=100)
    t, block, z, _ = sample(opt.x)
    need(np.ptp(z) < 2.e-11, 'unbalanced stream prices')
    xi = float(z.min())
    p = np.linalg.solve(block.signal.T-xi*block.total.T, np.full(c.u, xi))
    loads = block.cost.T@p
    need(min(p) > 0. and abs(rho@loads-1.) < 1.e-6 and min(loads) > 0.,
         'weighted resource identity')
    # A solution for one weighted budget can oversubscribe an individual budget.
    v = block.direction*np.sqrt(p/loads.max())[None, :, None]
    signal, den, watts, gt = problem.x.active(v)
    ratios = signal/den
    lo = float(ratios.min())
    hi = float(z.max()/(1.-z.max()))
    gap = (hi-lo)/max(1., hi)
    need(lo > 0. and gap >= -1.e-9 and max(watts) <= c.cfg.power+1.e-7
         and gt <= c.cfg.limit+1.e-8, 'resource-normalized solution')
    state = dict(value=lo, upper=hi, gap=gap, v=v, t=t, rho=rho, sinr=ratios,
                 power=watts, gt=float(gt), certified=bool(gap <= TOL), lp=0,
                 solver_status='balanced', steps=0)
    row = dict(gt_weight=r, gt_load=float(loads[0]), power_load=float(loads[1]),
               scatter=float(np.ptp(z)), feasible=lo, upper=hi, gap=gap,
               calls=int(opt.nfev), status=int(opt.status))
    return state, row


def balanced(problem):
    """Check both resource endpoints, then bisect only if required."""
    left, right = 0., 1.
    samples = []
    for k in range(50):
        r = float(k) if k < 2 else (left+right)/2.
        value, row = weighted(problem, r)
        samples.append(row)
        # Aim well inside the required tolerance even near an active-set switch.
        if value['gap'] <= 1.e-9 or (k == 49 and value['certified']):
            value['steps'] = k+1
            return value, samples
        if row['gt_load'] > row['power_load']:
            left = r
        else:
            right = r
        need(left < right, 'unclosed boundary solution')
    raise ValueError('single-satellite price gap')


def ap_step(problem, previous, events, seed, step):
    """Apply the existing checks and keep the states of any extra repair."""
    first = solve(problem, start=previous)
    if first['certified']:
        return first
    attempts = dict(initial=first, cuts=certify(problem, first))
    if previous is not None:
        cold = solve(problem)
        attempts['reset'] = cold
        if not cold['certified']:
            attempts['reset_cuts'] = certify(problem, cold)

    def choose():
        return max(attempts, key=lambda k: (attempts[k]['certified'], attempts[k]['value']))

    selected = attempts[choose()]
    event = dict(seed=seed, step=step)
    if not selected['certified'] or selected['value'] < first['value']-1.e-8:
        answer, sequence = balanced(problem)
        attempts['balanced'] = answer
        # Save both price vectors and actual powers before and after the repair.
        event.update(sequence=sequence, angles=np.angle(problem.x.phase).tolist(),
                     witnesses={k: pack('AP-AO', attempts[k], None, None)
                                for k in ('initial', 'balanced')})
    key = choose()
    result = attempts[key]
    event.update(chosen=key, records={k: details(v) for k, v in attempts.items()})
    events.append(event)
    need(result['certified'] and result['value'] >= first['value']-1.e-8 and
         max(x['value'] for x in attempts.values()) <= min(x['upper'] for x in attempts.values())+1.e-8,
         'incompatible AP price certificates')
    return result


def guarded(ch, base, command, events, seed, history):
    """Use exactly the same phase blocks, stopping rule and three starts."""
    if ch.j != 1:
        return alternate(ch, base, command, events, seed, history)
    beam = base['v']
    phase = command.copy()
    last = None
    values, gaps, stages = [], [], []
    relative = None
    converged = False
    for it in range(AO_CAP):
        scores = []
        for i in range(ch.u):
            phase[i], out = maximize(ap_objective(ch, beam, i), phase[i])
            scores.append(out['final'])
            stages.append(out)
        point = ap_step(Problem(ch.moments(phase)), last, events, seed, it+1)
        y = point['value']
        need(y >= min(scores)-1.e-6*max(1., y), 'AP downlink after phase update')
        values.append(y)
        gaps.append(point['gap'])
        if last is not None:
            relative = abs(y-last['value'])/max(last['value'], 1.e-8)
        beam, last = point['v'], point
        if relative is not None and relative < AO_TOL:
            converged = True
            break
    gradient = max(np.linalg.norm(ap_objective(ch, beam, i)(phase[i])[1]) for i in range(ch.u))
    history.append(dict(values=values, gaps=gaps))
    info = dict(outer=len(values), converged=converged, relative=relative, progress=values,
                endpoint_phase_gradient=float(gradient), max_power_gap=max(gaps), **phase_summary(stages))
    return last, phase, info


def check_witnesses(row, channels):
    """Independently evaluate both sides of each repaired intermediate step."""
    worst = 0.
    for event in row.get('corrections', {}).get('AP-AO', []):
        for label, policy in event.get('witnesses', {}).items():
            item = dict(methods={'AP-AO': dict(policy, angles=event['angles'])})
            args = decode(item, channels, 'AP-AO')
            y, upper, watts, gt, _ = independent(*args, 'AP-AO')
            error = max(np.max(abs(y-policy['sinr'])), abs(upper-policy['upper']),
                        np.max(abs(watts-policy['power'])), abs(gt-policy['gt']))
            worst = max(worst, float(error))
            cfg = channels[0].cfg
            need(error < 1.e-6 and max(watts) <= cfg.power+1.e-7 and gt <= cfg.limit+1.e-8
                 and policy['certified'] == (label == 'balanced'), 'intermediate AP replay')
    return worst
