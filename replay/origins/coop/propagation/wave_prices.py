"""Close rare fixed-phase numerical gaps by separating stream-price inequalities."""
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

from power import TOL, allocation, simplex


def certify(problem, original):
    """Keep the original stop status and try a bounded price correction if needed.

    At a requested fractional SINR xi, every beam gives a linear inequality
    (signal - xi*total) @ t - xi*cost @ rho <= 0. MR has fixed beam statistics.
    In AP the current prices give a maximizing beam for each stream. Append
    these cuts and check the resulting prices against all directions again.
    """
    if original['certified']:
        return original
    ch = problem.c
    t, rho = original['t'], original['rho']
    nt, nr = ch.u, ch.j+1
    constraints = np.zeros((2, nt+nr+1))
    constraints[0, :nt] = 1.
    constraints[1, nt:-1] = 1.
    objective = np.r_[np.zeros(nt+nr), -1.]
    bounds = [(1.e-12, 1.)]*nt + [(0., 1.)]*nr + [(None, None)]
    best = original
    cuts = []
    status = -1
    for step in range(1, 33):
        block = problem.matrix(t, rho)
        cuts.append(block)
        threshold = best['value']+.05*TOL*max(1., best['value'])
        xi = threshold/(1.+threshold)
        rows = []
        for cut in cuts:
            scale = cut.total @ original['t']+cut.cost @ original['rho']
            lhs = np.column_stack([cut.signal-xi*cut.total, -xi*cut.cost])/scale[:, None]
            rows.append(np.column_stack([lhs, np.ones(len(scale))]))
        matrix = np.vstack(rows)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", "Unrecognized options detected.*threads", OptimizeWarning)
            result = linprog(objective, matrix, np.zeros(len(matrix)), constraints, np.ones(2),
                             bounds=bounds, method='highs-ds',
                             options=dict(threads=1, primal_feasibility_tolerance=1.e-10,
                                          dual_feasibility_tolerance=1.e-10))
        status = int(result.status)
        if not result.success:
            break
        t = simplex(result.x[:nt])
        rho = simplex(result.x[nt:-1])
        block = problem.matrix(t, rho)
        bound = float(np.max(block.fractions(t, rho)[0]))
        if not 0. < bound < 1.:
            continue
        upper = bound/(1.-bound)
        if problem.mr is None:
            p, _, _, inner = allocation(block, xi)
            vectors = block.direction*np.sqrt(p.reshape(ch.j, ch.u))[..., None]
            signal, noise, watts, gt = problem.x.active(vectors)
        else:
            # All MR directions are independent of prices. Preserve the primal.
            vectors, inner = original['v'], original['lp']
            signal, noise, watts, gt = problem.mr.metrics(vectors)
        sinr = signal/noise
        value = float(min(sinr))
        gap = (upper-value)/max(1., upper)
        if (value >= original['value']-1.e-9*max(1., original['value'])
                and -1.e-9 <= gap < best['gap']
                and max(watts) <= ch.cfg.power+1.e-7 and gt <= ch.cfg.limit+1.e-8):
            best = dict(original, value=value, sinr=sinr, power=watts, gt=float(gt),
                        v=vectors, t=t, rho=rho, upper=upper, gap=gap, lp=int(inner),
                        certified=bool(gap <= TOL))
        if best['certified'] or problem.mr is not None:
            break
    trace = dict(initial_value=original['value'], initial_upper=original['upper'],
                 initial_gap=original['gap'], rounds=step, lp_status=status)
    return dict(best, price_correction=trace)
