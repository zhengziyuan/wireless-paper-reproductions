"""Solver-independent tests for statistical CSI. No reference ordinates here."""
from pathlib import Path
import math
import sys

import numpy as np
from scipy.optimize import minimize, nnls

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'hotspot-satcom'))
from fig10_independent import (require, check_close, direct_power, metrics, draw,
                               declared_moments, reference_phases, complex_state as z,
                               square, validate_projector, quadrature)

TARGET = 10**.3
SCHEMES = ('NoRIS', 'TwoStage', 'AO')
GATES = ('physical_constraint_pass', 'convergence_pass', 'solver_primal_pass', 'qt_sdr_bound_pass')


def expanded_moments(x, p, nr=False):
    """Return E[h^H h] and mean channels using ground-link conditioning."""
    d, g = x['direct_mean'], x['matrix_mean']
    a = x['ground_mean'] * p
    var = x['ground_variance']
    h = d.copy() if nr else d + a@g
    Q = []
    for i, row in enumerate(h):
        q = np.outer(row.conj(), row) + np.diag(x['direct_variance'][i])
        if not nr:
            q += g.conj().T @ (var[i, :, None]*g)
            q += np.diag((abs(a[i])**2 + var[i]) @ x['matrix_variance'])
        Q.append(q)
    for mu, v in zip(x['nhu_mean'], x['nhu_variance']):
        Q.append(np.outer(mu.conj(), mu) + np.diag(v))
    Q = np.stack(Q)
    return (Q + Q.conj().transpose(0, 2, 1)) * .5, h


def criterion(x, p, P):
    """TwoStage objective via covariance of conditional second moments.

    For independent proper entries of the shared satellite fluctuation Z,
    the conditional second moment of user u is Q[u] plus
        L[u]^H Z + Z^H L[u] + Z^H M[u] Z - E[Z^H M[u] Z].
    For two distinct users the expected trace product is the product of
    unconditional moments plus two correlation terms. The last term has no
    angular derivative since both M matrices undergo the same diagonal
    unitary similarity and the row variance sum is diagonal.
    """
    Q, h = expanded_moments(x, p)
    u = len(h)
    Q = Q[:u]
    a, G = x['ground_mean'] * p, x['matrix_mean']
    v, D = x['ground_variance'], x['matrix_variance'].sum(axis=1)
    L = a.conj()[:, :, None] * h[:, None, :] + v[:, :, None] * G
    M = a.conj()[:, :, None] * a[:, None, :] + np.stack([np.diag(w) for w in v])
    Qsum = Q.sum(axis=0)
    Lsum = L.sum(axis=0)
    value = np.vdot(P, Qsum).real
    theta = np.zeros(25)
    for i in range(u):
        for j in range(i):
            value -= (np.vdot(Q[i], Q[j]).real + 2*np.vdot(L[i], D[:, None]*L[j]).real
                      + np.vdot(M[i], D[:, None]*M[j]*D[None, :]).real)
        H = P - (Qsum-Q[i])
        theta += 2*np.real(1j*a[i] * (G @ (H @ h[i].conj())))
        C = (D[:, None]*(Lsum-L[i])).conj()
        theta -= 2*np.real(-1j*a[i].conj() * (C@h[i]) + 1j*a[i]*(G @ (a[i].conj()@C)))
    return float(value), 1j*p*theta


def rate_gradient(x, p, W):
    """Angular derivative of the sum of log total/interfering powers."""
    u = len(x['direct_mean'])
    received = direct_power(x, p, W, False)
    _, value = metrics(received, u)
    weights = 1./(1.+received[:u].sum(axis=1))
    den = denominator(received)[:u]
    GW = x['matrix_mean'] @ W
    r = x['ground_mean'] * p
    field = x['direct_mean'] @ W + r @ GW
    theta = np.zeros(25)
    for i in range(u):
        slopes = -2*np.imag((r[i, :, None]*GW)*field[i].conj())
        theta += weights[i]*slopes.sum(axis=1)
        slopes[:, i] = 0
        theta -= slopes.sum(axis=1) / den[i]
    return value, 1j*p * (theta / math.log(2))


def denominator(power):
    t = power.copy()
    np.fill_diagonal(t, 0.)
    return t.sum(axis=1) + 1.


def physical(x, p, W, nr, evaluation=None):
    u = len(x['direct_mean'])
    require(p.shape == (25,) and W.shape == (16, 16), 'beam or phase dimensions')
    mod = float(np.max(abs(abs(p)**2 - 1.)))
    received = direct_power(x, p, W, nr)
    sinr, value = metrics(received, u)
    total = float(np.vdot(W, W).real)
    slack = float(np.min(sinr[u:])-TARGET)
    require(np.isfinite(value) and np.isfinite(total) and np.all(np.isfinite(sinr)), 'nonfinite evaluation')
    feasible = bool(total <= 100*(1+1e-5) and slack >= -1e-5 and mod <= 1e-12)
    if evaluation is not None:
        check_close(sinr, evaluation['sinr'], 'all SINRs', 1e-9, 1e-10)
        check_close(total, evaluation['total_power'], 'power', 1e-10, 1e-12)
        check_close(value, evaluation['hu_sum_rate'], 'sum rate', 1e-10, 1e-10)
    return received, value, dict(tx=total, min_nhu_slack=slack, squared_modulus_error=mod, feasible=feasible)


def qt_test(x, p, nr, W, V, p0, p1):
    """Cross-check each fixed-auxiliary QT minorizer and a dual upper estimate.

    A tangent plane to the sum of natural logarithms in the U HU lower
    bounds supplies fixed positive weights. Use nonnegative least squares
    to fit NHU and power multipliers and maximize the resulting Hermitian
    quadratic by columns. This is an extra floating-point diagnostic.
    """
    u = len(x['direct_mean'])
    den = denominator(p0)
    c = np.diag(p0) / den**2
    cross = np.diag(direct_power(x, p, W+V, nr) - p0 - p1)
    lower = cross/den - c*denominator(p1)
    old = np.diag(direct_power(x, p, 2*W, nr) - 2*p0)/den - c*den
    check_close(old, metrics(p0, u)[0], 'QT tangency', 1e-9, 1e-10)
    upper_error = float(max(0., (lower-metrics(p1, u)[0]).max()))
    margin = float(lower[u:].min() - TARGET)
    require(upper_error <= 1e-5 and margin >= -1e-5 and np.all(lower[:u] > -1), 'QT minorization')
    prev = metrics(p0, u)[1]
    require(np.log1p(lower[:u]).sum()/math.log(2) >= prev-1e-6, 'minorizer decrease')
    Q, _ = expanded_moments(x, p, nr)
    a = np.einsum('ijk,ki->ij', Q, W) / den[:, None]
    columns = -c[:, None, None] * (Q @ V)
    for i in range(16):
        columns[i, :, i] = a[i]
    gradients = np.concatenate((columns, -V[None, :, :])).reshape(17, -1)
    real = np.vstack((gradients.real.T, gradients.imag.T))
    lam0 = 1. / (1.+lower[:u])
    rhs = -real[:, :u] @ lam0
    norm = np.linalg.norm(real[:, u:], axis=0)
    require(norm.min() > 0, 'degenerate constraint')
    weights, _ = nnls(real[:, u:] / norm, rhs)
    weights = weights / norm
    lam, mu = np.r_[lam0, weights[:-1]], weights[-1]
    # The sum-power budget can be slack. A zero multiplier is valid when
    # the interference quadratics already make all column Hessians positive.
    require(mu >= 0 and np.all(lam >= 0), 'dual domain')
    base = mu * np.eye(16) + np.einsum('i,ijk->jk', lam*c, Q)
    H = base[None, :, :] - (lam*c)[:, None, None] * Q
    require(np.linalg.eigvalsh(H).min() > 0., 'convex block dual Hessian')
    linear = a * lam[:, None]
    optimum = np.linalg.solve(H, linear[:, :, None])[:, :, 0]
    const = 100*mu - c @ lam - TARGET * lam[u:].sum()
    dual = const + np.vdot(linear, optimum).real
    actual = const + 2*np.vdot(linear, V.T).real - np.einsum('jn,jnk,jk->', V.T.conj(), H, V.T).real
    slack = (lower[u:]-TARGET) @ lam[u:] + mu*(100-np.vdot(V,V).real)
    check_close(actual, lam0@lower[:u] + slack, 'QT Lagrangian', 2e-9, 2e-10)
    require(dual >= actual-1e-8, 'invalid quadratic maximum')
    raw_gap = (dual - lam0@lower[:u]) / math.log(2)
    if raw_gap > 2e-8:
        # Only the *upper estimate* is refined here. The recorded primal
        # beams, phase, constraints and stopping history never change.
        scale = np.maximum(weights, np.r_[np.full(16-u, 1e-5), 1e-5])
        def objective(y):
            trial = y * scale
            l = np.r_[lam0, trial[:-1]]
            pen = trial[-1]
            m = pen*np.eye(16) + np.einsum('i,ijk->jk', l*c, Q)
            C = m[None,:,:] - (l*c)[:,None,None]*Q
            b = a*l[:,None]
            arg = np.linalg.solve(C,b[:,:,None])[:,:,0]
            cost = 100*pen - c@l - TARGET*l[u:].sum() + np.vdot(b,arg).real
            recv = ((Q @ arg.T)*arg.T.conj()).sum(axis=1).real
            lb = 2*(a.conj()*arg).sum(axis=1).real - c*denominator(recv)
            derivative = np.r_[lb[u:]-TARGET, 100.-np.vdot(arg,arg).real]
            return cost, derivative*scale
        result = minimize(objective, weights/scale, method='L-BFGS-B', jac=True,
                          bounds=[(0.,None)]*(16-u)+[(1e-10,None)],
                          options=dict(ftol=1e-14, gtol=1e-11, maxiter=100))
        trial = result.x*scale
        if np.all(trial>=0) and trial[-1]>0 and np.isfinite(result.fun) and result.fun < dual:
            candidate = np.r_[lam0,trial[:-1]]
            m = trial[-1]*np.eye(16) + np.einsum('i,ijk->jk', candidate*c, Q)
            if np.linalg.eigvalsh(m[None,:,:]-(candidate*c)[:,None,None]*Q).min()>0:
                dual,lam,mu = objective(result.x)[0],candidate,trial[-1]
    gap = (dual - lam0@lower[:u]) / math.log(2)
    stat = np.linalg.norm(real @ np.r_[lam, mu]) / max(np.linalg.norm(rhs), 1e-14)
    return dict(lower_margin=margin, qt_violation=upper_error, tangent_dual_gap=float(gap),
                original_tangent_gap=float(raw_gap), relative_stationarity=float(stat))


def inputs(f, projectors=None):
    u, db = f['U'], f['satellite_db']
    require(type(u) is int and 1 <= u <= 6 and db in (0, 10, 20), 'case coordinate')
    vals = dict(K=16-u, N=16, J=16, M=25, ground_db=0, nhu_db=3, total_power_w=100,
                noise=1, scenario_seed=3309957, monte_carlo=1000)
    require(all(type(f[k]) in (int, float) and f[k] == w for k,w in vals.items())
            and f['author_coordinates_recovered'] is False, 'scene scope')
    x = {k: z(v) if isinstance(v, dict) else np.asarray(v) for k,v in f['mean_inputs'].items()}
    reference = declared_moments(u, db)
    require(x.keys() == reference.keys(), 'moment keys')
    err = max(check_close(x[k], a, k, 2e-13, 4e-10) for k,a in reference.items())
    phi0 = draw(x, np.random.default_rng(3309957))[-1]
    phase = z(f['phases'])
    check_close(phase, reference_phases(phi0, u), 'phase schedule', 2e-14, 0)
    P = z(f['projector_square'])
    supplied, delta = [], 0.
    if projectors is not None:
        require([t['user'] for t in projectors] == list(range(16-u)), 'projector order')
    for i, (m,v) in enumerate(zip(x['nhu_mean'],x['nhu_variance'])):
        if projectors is not None:
            a = z(projectors[i]['P'])
            d = validate_projector(m.conj(), v, a, projectors[i]['diagnostic'])
            delta = max(delta, d['independent_max_abs'])
        else:
            a,tail = quadrature(m.conj(), v, 40)
            require(tail < 2e-15, 'quadrature tail')
        supplied.append(a)
    check_close(P, square(supplied), 'expected projector product', 5e-12, 0)
    return x, phase, P, dict(moments_max_abs=err, projector_max_abs=delta if projectors else None)


def phase_check(x, P, W, o, stop, name):
    p, g = z(o['phi']), z(o['gradient'])
    require(p.shape == g.shape == (25,) and np.max(abs(abs(p)**2-1)) <= 1e-12, 'phase')
    value, gradient = criterion(x, p, P) if name == 'TwoStage' else rate_gradient(x, p, W)
    error = check_close(g, gradient, 'angular gradient', 1e-9, 1e-10)
    delta = check_close(value, o['value'], 'phase objective', 2e-9, 2e-10)
    r = float(np.linalg.norm(gradient))
    require(stop['iterations'] == o['iterations'] and stop['threshold'] == 1e-6
            and stop['iteration_cap'] == 100000 and stop['total_backtracks'] == o['backtracks']
            and stop['stop_rule'] == 'Riemannian_gradient_norm'
            and (stop['converged'] is (r <= 1e-6))
            and (stop['converged'] or stop['iterations'] == stop['iteration_cap']), 'inner stopping')
    check_close(r, stop['final_residual'], 'phase norm', 1e-9, 1e-10)
    return p, dict(value_error=delta, gradient_error=error, norm=r, it=o['iterations'])


def audit_start(lang, name, sid, row, x, phases, P):
    """Reduce one local full trajectory to an endpoint and its check results."""
    u = len(x['direct_mean'])
    nr = name == 'NoRIS'
    require(row['scheme'] == name and row['start_id'] == sid and set(row['checks']) == set(GATES),
            'wrong start')
    if 'failure' in row:
        require(all(v is False for v in row['checks'].values()), 'certified exception')
        return {k:row[k] for k in ('scheme','start_id','checks','failure')}
    initial = row['initial_state']
    W, p = z(initial['W']), z(initial['phi'])
    check_close(p, phases[sid], 'phase index', 2e-14, 0)
    power, prior, info = physical(x, p, W, nr, row['initial_evaluation'])
    require(info['feasible'], 'initial state')
    physical_steps = [info]
    stops, events = row['stops'], row['events']
    history = row['history']
    require(len(events) in range(1,201) and len(stops) ==
            1 + (len(events) if name == 'AO' else int(name == 'TwoStage')), 'trajectory length')
    angles, blocks, warnings, retries = [], [], [], []
    if name == 'TwoStage':
        p, note = phase_check(x, P, W, row['phase'], stops[0], name)
        angles.append(note)
        require(len(history['phase']) == note['it']+1 and np.min(np.diff(history['phase']),initial=0.) >= -1e-8,
                'TwoStage criterion path')
        check_close(history['phase'][-1], row['phase']['value'], 'criterion end')
        history = history['QT']
        power, prior, _ = physical(x, p, W, nr)
    check_close(prior, row['qt_initial_objective'], 'initial objective', 1e-9, 1e-10)
    seq = [prior]
    solvers = []
    for j, e in enumerate(events):
        status, backend = e['solver_status'], e['solver']
        if lang == 'python':
            attempts = e['attempts']
            require(status in ('optimal','optimal_inaccurate') and backend in ('CLARABEL','SCS')
                    and attempts[-1] == dict(status=status,solver=backend,accepted=True)
                    and not any(a['accepted'] for a in attempts[:-1]), 'invalid solver disposition')
            if len(attempts) > 1:
                retries.append(dict(step=j+1, attempts=attempts))
        else:
            require(status in ('Solved','Inaccurate/Solved') and backend == 'SDPT3', 'CVX disposition')
        if status not in ('optimal', 'Solved'):
            warnings.append(dict(step=j+1, status=status))
        solvers.append(backend)
        require(np.isfinite(e['primal']) and np.isfinite(e['bound']) and e['primal']>=0 and e['bound']>=0,
                'diagnostic domain')
        V = z(e['W'])
        active, middle, m = physical(x, p, V, nr)
        physical_steps.append(m)
        blocks.append(qt_test(x, p, nr, W, V, power, active))
        W = V
        if name == 'AO':
            p, note = phase_check(x, P, W, e['phase'], stops[j], name)
            angles.append(note)
        power, final, m = physical(x, p, W, nr)
        physical_steps.append(m)
        require(middle >= prior-1e-6 and final >= middle-1e-6, 'nonmonotonic block')
        check_close(e['objective'], final, 'candidate value', 1e-9, 1e-10)
        seq.append(final)
        prior = final
    check_close(seq, history, 'entire outer path', 1e-9, 1e-10)
    last = row['final_state']
    require(last['no_ris'] is nr, 'mode')
    check_close(p, z(last['phi']), 'final phase identity', 1e-14, 0)
    check_close(W, z(last['W']), 'final beam identity', 1e-14, 0)
    _, rate, m = physical(x, p, W, nr, row['evaluation'])
    diff = np.diff(seq)/np.maximum(np.abs(seq[:-1]), 1e-12)
    end = stops[-1]
    require(np.all(diff[:-1]>=1e-4) and len(events)==end['iterations'] and end['iteration_cap']==200
            and end['threshold']==1e-4 and end['stop_rule']=='signed_relative_objective_increase'
            and end['converged'] is bool(diff[-1] < 1e-4)
            and (end['converged'] or len(events)==200), 'recorded stopping rule')
    check_close(end['final_residual'], diff[-1], 'last relative increment', 1e-9, 0)
    maxpr = max(e['primal'] for e in events)
    maxbd = max(e['bound'] for e in events)
    flags = dict(physical_constraint_pass=m['feasible'], convergence_pass=all(t['converged'] for t in stops),
                 solver_primal_pass=maxpr<=1e-5, qt_sdr_bound_pass=maxbd<=1e-5)
    require(flags==row['checks'] and all(t['feasible'] for t in physical_steps), 'gate mismatch')
    residuals = dict(min_nhu_margin=min(q['min_nhu_slack'] for q in physical_steps),
         max_tx_power=max(q['tx'] for q in physical_steps),
         max_unit_modulus_squared_error=max(q['squared_modulus_error'] for q in physical_steps),
         min_qt_lower_margin=min(q['lower_margin'] for q in blocks),
         max_qt_bound_error=max(q['qt_violation'] for q in blocks),
         max_abs_tangent_dual_gap=max(abs(q['tangent_dual_gap']) for q in blocks),
         max_abs_before_dual_refinement=max(abs(q['original_tangent_gap']) for q in blocks),
         max_relative_stationarity=max(q['relative_stationarity'] for q in blocks),
         max_gradient_error=max((q['gradient_error'] for q in angles), default=0.),
         max_phase_value_error=max((q['value_error'] for q in angles), default=0.),
         reported_primal=maxpr, reported_bound=maxbd)
    reduced = [dict(reason=t['termination'], it=t['iterations'], residual=t['final_residual'],
                    threshold=t['threshold'], cap=t['iteration_cap'],
                    **({'backtracks':t['total_backtracks']} if 'total_backtracks' in t else {})) for t in stops]
    return dict(scheme=name, start_id=sid, checks=flags, state=last, value=rate, final=m, history=history,
                stops=reduced, solver=solvers, warnings=warnings, retries=retries, diagnostics=residuals)


def fixed_designs(records, u):
    require([(r['scheme'],r['start_id']) for r in records]==[(n,i) for n in SCHEMES for i in range(u+1)],
            'incomplete start coverage')
    out = {}
    for n in SCHEMES:
        choices = [r for r in records if r['scheme']==n and all(r['checks'].values())]
        best = max(choices, key=lambda r:(r['value'], -r['start_id']), default=None)
        if best is not None:
            out[n] = best
    return out


def paired(x, choices, observed=None):
    """Independent repeat using the published channel ordering for all designs."""
    u = len(x['direct_mean'])
    rng = np.random.default_rng(np.random.SeedSequence([3309957,u,271828]))
    states = {k:(z(v['state']['W']), z(v['state']['phi']), v['state']['no_ris']) for k,v in choices.items()}
    samples = {k:np.zeros(1000) for k in states}
    sums = {k:np.zeros((16,16)) for k in states}
    for i in range(1000):
        d,n,r,g,_ = draw(x,rng)
        for k,(W,p,nr) in states.items():
            hu = d if nr else d+(p*r)@g
            rx = abs(np.vstack([hu,n]) @ W)**2
            sums[k] += rx
            samples[k][i] = metrics(rx,u)[1]
    report = {}
    for k, a in samples.items():
        b = dict(selected_id=choices[k]['start_id'], rate=choices[k]['value'],
                 sample_mean=float(a.mean()), se=float(a.std(ddof=1)/math.sqrt(1000)),
                 empirical_ratio=metrics(sums[k]/1000,u)[1], count=1000)
        if observed is not None:
            orig = observed[k]
            require(orig['selected_id']==b['selected_id'], 'selection')
            for key in ('rate','sample_mean','se','empirical_ratio'):
                check_close(b[key], orig[key], key, 1e-9, 1e-11)
            if 'samples' in orig:
                b['max_sample_error'] = check_close(a, orig['samples'], 'MC vector', 1e-9, 1e-11)
        report[k] = b
    return report, samples
