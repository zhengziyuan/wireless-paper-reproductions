"""Offline check of both U=1 optimizations, without CVX, CVXPY or MATLAB.

Recomputes all 60 statistical QT updates and 24 phase endpoints, plus the
six selected-design Monte Carlo series. Reference values enter only after
the numerical checks. No original channel cache or author code is assumed.
"""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

HERE = Path(__file__).resolve().parent
HOT = HERE.parents[1] / 'hotspot-satcom'
TOOLS = HOT.parents[1] / 'tools'
sys.path.insert(0, str(HOT))
from fig10_independent import (check_close, complex_state as unpack, declared_moments,
                               direct_power, draw, metrics, reference_phases,
                               require, square, validate_projector)

NAMES = ('NoRIS', 'TwoStage', 'AO')
LANGS = ('python', 'matlab')
TARGET = 10**0.3
QOS_TOL = 1e-5
PHASE_TOL = 1e-12


def pairs(items):
    out = dict(items)
    require(len(out) == len(items), 'duplicate JSON key')
    return out


def finite(s):
    x = float(s)
    require(math.isfinite(x), 'nonfinite JSON value')
    return x


def read(path):
    return json.loads(Path(path).read_text(encoding='utf8'), object_pairs_hook=pairs,
                      parse_float=finite, parse_constant=finite)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs(root=HERE):
    meta = read(root / 'python/metadata.json')
    pins = meta['source_sha256']
    require(meta['algorithm'] == 'corrected_QT_erratum_NOT_original_printed_invalid_SOC'
            and meta['paper_pass'] is False and meta['phase_squared_tolerance'] == PHASE_TOL
            and meta['independent_reference_used_in_design'] is False, 'design provenance')
    require(len(pins) == 25 and 'statistical_final_ieee_defaults_config.json' in pins, 'source count')
    for key, digest in pins.items():
        p = (HOT / key).resolve()
        require(p.parent in (HOT, TOOLS / 'hotspot-final-ieee-physical-gate-v1')
                and p.is_file() and sha(p) == digest, 'source identity ' + key)
    expected = ['scenario'] + [f'projector-{i:04}' for i in range(15)]
    expected += [f'{n}-start{i}' for n in NAMES for i in (0, 1)] + ['evaluate']
    require(meta['stages_in_order'] == expected and meta['reviewed_jobs'] == len(expected), 'stage coverage')
    f = read(root / 'python/inputs.json')
    dims = dict(U=1, K=15, N=16, J=16, M=25, satellite_db=20, ground_db=0, nhu_db=3,
                total_power_w=100, noise=1, scenario_seed=3309957, monte_carlo=1000)
    require(all(type(f[k]) in (int, float) and f[k] == v for k, v in dims.items())
            and f['author_coordinates_recovered'] is False, 'configuration')
    x = {k: unpack(z) if isinstance(z, dict) else np.asarray(z) for k, z in f['mean_inputs'].items()}
    theory = declared_moments(1, 20)
    require(x.keys() == theory.keys(), 'channel declaration')
    err = max(check_close(x[k], v, k, 2e-13, 4e-10) for k, v in theory.items())
    phi0 = draw(x, np.random.default_rng(3309957))[-1]
    starts = unpack(f['phases'])
    check_close(starts, reference_phases(phi0, 1), 'initial phase schedule', 2e-14, 0)
    obs = read(root / 'python/projectors.json')
    require([r['user'] for r in obs] == list(range(15)), 'projector identities')
    projectors = [unpack(r['P']) for r in obs]
    checks = [validate_projector(x['nhu_mean'][j].conj(), x['nhu_variance'][j],
                                 projectors[j], obs[j]['diagnostic']) for j in range(15)]
    P = unpack(f['projector_square'])
    delta = check_close(P, square(projectors), 'projector product', 2e-12, 0)
    vals, U = np.linalg.eigh(P)
    require(vals.min() >= -2e-12, 'non-PSD phase criterion')
    factor = U * np.sqrt(np.maximum(vals, 0.))
    return x, starts, factor, dict(moment_max_abs=err, projectors=len(checks), square_error=delta,
        projector_max_abs=max(c['independent_max_abs'] for c in checks),
        quadrature_order_delta=max(c['order_delta'] for c in checks),
        omitted_trace_bound=max(c['tail_bound'] for c in checks), source_files=len(pins))


def physical(x, p, W, nr, e=None):
    require(p.shape == (25,) and W.shape == (16, 16), 'phase or beam shape')
    modulus = float(np.max(np.abs(np.abs(p)**2 - 1)))
    require(modulus <= PHASE_TOL, 'unit modulus')
    tx = float(np.vdot(W, W).real)
    power = direct_power(x, p, W, nr)
    ratio, rate = metrics(power, 1)
    margin = float(np.min(ratio[1:]) - TARGET)
    require(np.isfinite(rate) and tx <= 100 * (1 + QOS_TOL) and margin >= -QOS_TOL, 'power or QoS')
    if e is not None:
        check_close(e['sinr'], ratio, 'all 16 SINRs', 1e-10, 1e-10)
        check_close(e['hu_sum_rate'], rate, 'HU objective', 1e-10, 1e-11)
        check_close(e['total_power'], tx, 'total power', 1e-10, 1e-12)
    return power, rate, dict(total_power=tx, min_nhu_slack=margin, phase_error=modulus)


def phase_fg(x, p, basis, criterion):
    """Angular derivative using scalar fields per stream.

    With one HU the pair penalty vanishes. A square root of the averaged
    projector product turns the trace objective into total received power.
    The variance term is constant for angles on the torus.
    """
    power = direct_power(x, p, basis, False)[0]
    terms = (x['ground_mean'][0] * p)[:, None] * (x['matrix_mean'] @ basis)
    fields = x['direct_mean'][0] @ basis + terms.sum(axis=0)
    per_stream = -2 * (terms * fields.conj()).imag
    if criterion:
        return float(power.sum()), per_stream.sum(axis=1)
    den = 1 + power[1:].sum()
    total = den + power[0]
    dlog = per_stream.sum(axis=1) / total - per_stream[:, 1:].sum(axis=1) / den
    return float(np.log2(total / den)), dlog / math.log(2)


def phase_replay(x, start, basis, criterion, obs, stop, recorded_history=None):
    """Independently trace the phase steps in angular coordinates."""
    end, g = unpack(obs['phi']), unpack(obs['gradient'])
    require(end.shape == g.shape == (25,) and np.max(abs(abs(end)**2-1)) <= PHASE_TOL, 'phase endpoint')
    v, theta = phase_fg(x, end, basis, criterion)
    err = check_close(g, 1j*end*theta, 'tangent gradient', 5e-11, 1e-10)
    check_close(v, obs['value'], 'phase value', 1e-10, 1e-11)
    norm = float(np.linalg.norm(theta))
    require(stop['converged'] is True and stop['iteration_cap'] == 100000
            and stop['termination'] == 'gradient_tolerance' and stop['threshold'] == 1e-6
            and stop['iterations'] == obs['iterations'] < 100000
            and stop['total_backtracks'] == obs['backtracks']
            and 0 <= norm <= 1e-6, 'RGD termination')
    check_close(norm, stop['final_residual'], 'phase residual', 1e-11, 1e-9)
    value, dt = phase_fg(x, start, basis, criterion)
    history = [value]
    initial_norm = float(np.linalg.norm(dt))
    seed = 1 / max(initial_norm, np.finfo(float).tiny)
    p = start.copy()
    backtracks = 0
    for it in range(obs['iterations']):
        require(np.linalg.norm(dt) > 1e-6, 'phase step after stopping')
        # Projection of p + alpha * i*p*dt onto the circle adds atan(alpha*dt).
        step = seed
        for _ in range(60):
            angle = np.arctan(step * dt)
            trial = p * np.exp(1j * angle)
            v_trial, dt_trial = phase_fg(x, trial, basis, criterion)
            if v_trial - value >= 1e-4 * step * (dt @ dt):
                break
            step *= 0.5
            backtracks += 1
        else:
            raise ValueError('independent line search exhausted')
        diff = dt - dt_trial
        sy = angle @ diff
        if sy > 0 and angle @ angle > 0:
            seed = sy / (diff @ diff) if it % 2 == 0 else (angle @ angle) / sy
        else:
            seed = 2 * step
        seed = np.clip(seed, 1e-12, 1e12)
        value, dt, p = v_trial, dt_trial, trial
        history.append(value)
    require(backtracks == obs['backtracks'], 'line search count')
    path_gap = check_close(p, end, 'retracted phase replay', 1e-8, 0)
    if recorded_history is not None:
        check_close(history, recorded_history, 'criterion history', 1e-9, 0)
    return end, dict(gradient_error=err, replay_phase_error=path_gap, residual=norm,
                     iterations=obs['iterations'], backtracks=backtracks)


def denominator(power):
    t = power.copy()
    np.fill_diagonal(t, 0.)
    return 1. + t.sum(axis=1)


def qt_lower(x, p, nr, old, new, p0, p1):
    # Twice the real cross term follows from the quadratic polarization identity.
    cross = np.diag(direct_power(x, p, old + new, nr) - p0 - p1)
    den = denominator(p0)
    return cross / den - np.diag(p0) * denominator(p1) / den**2


def qt_dual(x, p, nr, old, new, p0, lower):
    """Dual upper estimate for the *single-HU convex QT block* in SINR units.

    This is a floating point diagnostic, not an interval proof. Combine
    lower_0, the 15 (lower_j - target) inequalities and the power slack
    with nonnegative multipliers. Fit those multipliers to stationarity
    without using a solver's dual variables. The resulting concave
    quadratic has a closed-form maximum for each column of W.
    """
    mu = x['direct_mean'][0].copy()
    cov = np.diag(x['direct_variance'][0]).astype(complex)
    if not nr:
        r, v, G = x['ground_mean'][0], x['ground_variance'][0], x['matrix_mean']
        mu += (p*r) @ G
        cov += G.conj().T @ (v[:, None] * G)
        cov += np.diag((abs(r)**2 + v) @ x['matrix_variance'])
    Q = np.stack([cov + np.outer(mu.conj(), mu)] + [
        np.outer(m.conj(), m) + np.diag(v) for m, v in zip(x['nhu_mean'], x['nhu_variance'])])
    Q = (Q + Q.conj().transpose(0, 2, 1)) * 0.5
    den = denominator(p0)
    c = np.diag(p0) / den**2
    a = np.einsum('jnk,kj->jn', Q, old) / den[:, None]
    columns = -c[:, None, None] * (Q @ new)
    for j in range(16):
        columns[j, :, j] = a[j]
    gradients = np.concatenate((columns, -new[None, :, :])).reshape(17, -1)
    real = np.vstack((gradients.real.T, gradients.imag.T))
    norm = np.linalg.norm(real[:, 1:], axis=0)
    weights, _ = nnls(real[:, 1:] / norm, -real[:, 0])
    weights = weights / norm
    lam, power_multiplier = np.r_[1., weights[:15]], weights[15]
    require(power_multiplier > 0 and np.all(lam >= 0), 'dual domain')
    cost = np.einsum('j,jnk->nk', lam*c, Q) + power_multiplier * np.eye(16)
    H = cost[None, :, :] - (lam*c)[:, None, None] * Q
    require(np.linalg.eigvalsh(H).min() > 0., 'QT quadratic definiteness')
    linear = a * lam[:, None]
    maximizers = np.linalg.solve(H, linear[:, :, None])[:, :, 0]
    upper = (100 * power_multiplier - c @ lam - TARGET * lam[1:].sum()
             + np.vdot(linear, maximizers).real)
    stationary = real @ np.r_[1., weights]
    # Independently evaluate the same quadratic at the recorded candidate.
    current = (100 * power_multiplier - c @ lam - TARGET * lam[1:].sum()
               + 2*np.vdot(linear, new.T).real - np.einsum('jn,jnk,jk->', new.T.conj(), H, new.T).real)
    slack = (lower[1:] - TARGET) @ lam[1:] + power_multiplier*(100 - np.vdot(new, new).real)
    check_close(current, lower[0] + slack, 'QT Lagrangian', 2e-9, 2e-10)
    require(upper >= current - 1e-8 and np.isfinite(upper), 'quadratic maximum')
    return dict(dual_minus_lower=float(upper - lower[0]),
                dual_relative_gap=float((upper - lower[0]) / (1 + abs(lower[0]))),
                stationarity_relative=float(np.linalg.norm(stationary) / np.linalg.norm(real[:, 0])))


def trajectory(lang, scheme, sid, rec, x, phases, B):
    require(rec['scheme'] == scheme and rec['start_id'] == sid, 'start identity')
    require(set(rec['checks']) == {'physical_constraint_pass', 'convergence_pass',
            'solver_primal_pass', 'qt_sdr_bound_pass'} and all(v is True for v in rec['checks'].values()),
            'this packet requires all four gates on every start')
    nr = scheme == 'NoRIS'
    init = rec['initial_state']
    p, W = unpack(init['phi']), unpack(init['W'])
    check_close(p, phases[sid], 'initial phase', 2e-14, 0)
    _, _, data = physical(x, p, W, nr, rec['initial_evaluation'])
    metrics_list = [data]
    events, stops = rec['events'], rec['stops']
    require(len(events) in range(1, 201) and len(stops) ==
            1 + (len(events) if scheme == 'AO' else int(scheme == 'TwoStage')), 'block counts')
    history = rec['history']
    phase_info, qt_info = [], []
    if scheme == 'TwoStage':
        p, pi = phase_replay(x, p, B, True, rec['phase'], stops[0], history['phase'])
        phase_info.append(pi)
        history = history['QT']
    p0, prev, _ = physical(x, p, W, nr)
    path = [prev]
    check_close(prev, rec['qt_initial_objective'], 'initial QT objective', 1e-10, 1e-11)
    for i, ev in enumerate(events):
        if lang == 'python':
            # The recorded solver policy accepts both statuses subject to the
            # same physical, primal and lower bound tests. Keep every warning.
            require(ev['solver'] == 'CLARABEL' and ev['solver_status'] in ('optimal', 'optimal_inaccurate')
                    and ev['attempts'][-1]['status'] == ev['solver_status']
                    and ev['attempts'][-1]['solver'] == ev['solver']
                    and ev['attempts'][-1]['accepted'] is True
                    and all(a['accepted'] is False for a in ev['attempts'][:-1]), 'Python solver outcome')
        else:
            require(ev['solver'] == 'SDPT3' and ev['solver_status'] == 'Solved'
                    and rec['paper_pass'] is False, 'MATLAB solver outcome')
        require(0 <= ev['primal'] <= 1e-5 and 0 <= ev['bound'] <= 1e-5, 'recorded gate')
        V = unpack(ev['W'])
        p1, candidate, info = physical(x, p, V, nr)
        metrics_list.append(info)
        old_lower = qt_lower(x, p, nr, W, W, p0, p0)
        check_close(old_lower, metrics(p0, 1)[0], 'QT tangency', 1e-9, 1e-11)
        lower = qt_lower(x, p, nr, W, V, p0, p1)
        over = float(max(0., (lower - metrics(p1, 1)[0]).max()))
        margin = float(lower[1:].min() - TARGET)
        require(over <= 1e-5 and margin >= -QOS_TOL and lower[0] > -1
                and candidate >= prev - 1e-6 and np.log2(1 + lower[0]) >= prev - 1e-6,
                'active feasibility, QT minorization or ascent')
        diag = qt_dual(x, p, nr, W, V, p0, lower)
        require(abs(diag['dual_relative_gap']) <= 1e-5, 'additional QT dual gap check')
        diag.update(bound_over=over, lower_margin=margin)
        qt_info.append(diag)
        W = V
        if scheme == 'AO':
            p, pi = phase_replay(x, p, V, False, ev['phase'], stops[i])
            phase_info.append(pi)
        p0, value, info = physical(x, p, W, nr)
        metrics_list.append(info)
        require(value >= candidate - 1e-6, 'phase descent')
        check_close(value, ev['objective'], 'outer objective', 1e-10, 1e-11)
        path.append(value)
        prev = value
    check_close(history, path, 'objective history', 1e-10, 1e-11)
    final = rec['final_state']
    require(final['no_ris'] is nr, 'scheme state')
    check_close(unpack(final['phi']), p, 'final phase identity', 1e-14, 0)
    check_close(unpack(final['W']), W, 'final beam identity', 1e-14, 0)
    _, rate, last = physical(x, p, W, nr, rec['evaluation'])
    residuals = np.diff(path) / np.maximum(abs(np.array(path[:-1])), 1e-12)
    stop = stops[-1]
    require(stop['converged'] is True and stop['termination'] == 'relative_improvement'
            and stop['stop_rule'] == 'signed_relative_objective_increase'
            and stop['iteration_cap'] == 200 and stop['threshold'] == 1e-4
            and stop['iterations'] == len(events) and np.all(residuals[:-1] >= 1e-4)
            and residuals[-1] < 1e-4, 'first outer termination')
    check_close(residuals[-1], stop['final_residual'], 'signed residual', 1e-10, 0)
    result = dict(scheme=scheme, start=sid, objective=rate, final=last, qt_steps=len(events),
                  optimal_inaccurate_steps=[j+1 for j, e in enumerate(events)
                                            if e['solver_status'] == 'optimal_inaccurate'],
                  min_nhu_slack=min(a['min_nhu_slack'] for a in metrics_list),
                  max_tx_power=max(a['total_power'] for a in metrics_list),
                  max_squared_modulus_error=max(a['phase_error'] for a in metrics_list),
                  min_qt_margin=min(z['lower_margin'] for z in qt_info),
                  maximum_qt_violation=max(z['bound_over'] for z in qt_info),
                  max_abs_relative_qt_dual_gap=max(abs(z['dual_relative_gap']) for z in qt_info),
                  max_relative_stationarity=max(z['stationarity_relative'] for z in qt_info),
                  final_relative_increase=float(residuals[-1]), phase=phase_info)
    return result, (p, W, nr), np.array(path)


def sample_check(series, power, observed):
    rate = metrics(power / 1000, 1)[1]
    err = check_close(series, observed['samples'], 'paired sample sequence', 1e-9, 0)
    mean = float(series.mean())
    se = float(series.std(ddof=1)/math.sqrt(len(series)))
    check_close([mean, rate, se], [observed[k] for k in ('sample_mean', 'empirical_ratio', 'se')],
                'sample mean, ratio, SE', 1e-10, 1e-11)
    return dict(draws=len(series), sample_mean=mean, empirical_ratio=rate, se=se, max_sample_error=err)


def evaluate_mc(x, selected, observations):
    keys = list(selected)
    rng = np.random.default_rng(np.random.SeedSequence([3309957, 1, 271828]))
    totals = {k: np.zeros((16, 16)) for k in keys}
    series = {k: np.zeros(1000) for k in keys}
    # Independent scalar construction from means and variances. Each draw
    # is shared across all six designs and across the 16 streams.
    for i in range(1000):
        d, n, r, g, _ = draw(x, rng)
        for k in keys:
            p, W, nr = selected[k]
            hu = d if nr else d + (r * p) @ g
            power = abs(np.vstack([hu, n]) @ W)**2
            totals[k] += power
            series[k][i] = metrics(power, 1)[1]
    results = {k: sample_check(series[k], totals[k], observations[k]) for k in keys}
    pairs = {}
    for lang in LANGS:
        z = series[lang, 'TwoStage'] - series[lang, 'AO']
        pairs[lang] = dict(two_stage_minus_ao=float(z.mean()),
                           paired_mc_se=float(z.std(ddof=1)/math.sqrt(len(z))))
    return results, pairs


def reference(root=TOOLS):
    fig = read(root / 'hotspot-case13-fig10-comparison-v1/recorded-comparison.json')
    require(fig['figure'] == 10 and fig['U'] == 1 and fig['beta_s_linear'] == 10**(20/10)
            and fig['paper_doi'] == '10.1109/TWC.2023.3309957'
            and fig['graphical_reading_allowance_approx'] == 0.05
            and fig['reference_metric_and_parameters_proven_equivalent'] is False,
            'reference axes or applicability')
    top, bottom = fig['axis_y_top_pdf_points'], fig['axis_y_bottom_pdf_points']
    maximum, minimum = fig['axis_y_top_rate'], fig['axis_y_bottom_rate']
    refs = {}
    for row in fig['results']:
        val = minimum + (bottom - row['transcribed_y_pdf_points'])*(maximum-minimum)/(bottom-top)
        check_close(val, row['graphical_rate_approx'], 'graph transcription scaling')
        refs[row['scheme']] = dict(figure_reading=val,
            old_20dB_ground_minus3dB_nhu_sample_mean=row['saved_sample_log_rate_mean'],
            old_20dB_ground_minus3dB_nhu_empirical_ratio=row['saved_empirical_power_ratio_rate'])
    require(len(fig['results']) == 3 and set(refs) == set(NAMES), 'complete reference')
    return refs


def verify(root=HERE):
    x, phases, B, evidence = inputs(root)
    starts, designs, paths, selected, obs, summary = [], {}, {}, {}, {}, {}
    for lang in LANGS:
        mc = read(root / lang / 'monte_carlo.json')
        require(set(mc) == set(NAMES), 'MC schemes')
        summary[lang] = {}
        for n in NAMES:
            collection = []
            for sid in (0, 1):
                rec = read(root / lang / f'{n}-start{sid}.json')
                row, design, path = trajectory(lang, n, sid, rec, x, phases, B)
                starts.append(dict(language=lang, **row))
                designs[lang, n, sid], paths[lang, n, sid] = design, path
                collection.append(row['objective'])
            # The starts are ranked by statistical objective before sampling.
            best = int(np.argmax(collection))
            require(mc[n]['selected_id'] == best, 'selected start')
            check_close(mc[n]['rate'], collection[best], 'selected rate', 1e-10, 1e-11)
            selected[lang, n], obs[lang, n] = designs[lang, n, best], mc[n]
            summary[lang][n] = dict(selected_id=best, moment_rate=collection[best],
                                    start_spread=float(abs(collection[0]-collection[1])))
    tested, pairwise = evaluate_mc(x, selected, obs)
    for (l, s), row in tested.items():
        summary[l][s].update(row)
    same = read(root / 'matlab-replay.json')
    samples = read(root / 'matlab-mc-replay.json')
    require(same['paper_pass'] is False and same['fresh_optimization'] is False
            and same['projectors'] == 15 and len(same['starts']) == 6
            and same['qt_count'] == 30 and same['phase_endpoints'] == 12
            and max(same['max_abs'].values()) < 1e-8, 'MATLAB saved-state check')
    for a, y in zip(same['starts'], starts[:6]):
        require(a['scheme'] == y['scheme'] and a['start'] == y['start'] and a['qt_steps'] == y['qt_steps'],
                'MATLAB replay IDs')
        check_close([a['sum_rate'], a['power'], a['min_nhu_margin']],
                    [y['objective'], y['final']['total_power'], y['final']['min_nhu_slack']],
                    'MATLAB replay', 1e-9, 0)
    require(samples['paper_pass'] is False and samples['realizations'] == 1000
            and samples['common_channel_arrays'] is True and samples['scheme_order'] == list(NAMES)
            and samples['python_sample_count'] == 3000 and 0 <= samples['python_samples_max_abs'] < 1e-9
            and 0 <= samples['python_ratio_max_abs'] < 1e-9
            and all(samples['selected_'+l] == [summary[l][n]['selected_id'] for n in NAMES] for l in LANGS),
            'MATLAB MC comparison')
    diffs = {}
    for n in NAMES:
        a, b = (summary[l][n] for l in LANGS)
        diffs[n] = dict(selected_id_equal=a['selected_id'] == b['selected_id'],
            moment_rate_abs=abs(a['moment_rate'] - b['moment_rate']),
            sample_mean_abs=abs(a['sample_mean'] - b['sample_mean']),
            max_abs_trajectory_by_start=[float(abs(paths['python', n, i]-paths['matlab', n, i]).max())
                                         for i in range(2)])
    # These readings are historical transcriptions. They cannot determine
    # solver settings, design selection, physical acceptance or stop rules.
    refs = reference()
    for lang in LANGS:
        for n, z in summary[lang].items():
            z['minus_figure'] = {k: z[k] - refs[n]['figure_reading']
                                 for k in ('moment_rate', 'empirical_ratio', 'sample_mean')}
            z['within_reading_allowance'] = {k: abs(v) <= .05 for k, v in z['minus_figure'].items()}
    return dict(schema='fig10-one-hu-dual-language-v1', input_checks=evidence, starts=starts,
        qt_steps=sum(a['qt_steps'] for a in starts),
        inaccurate_qt_steps=sum(len(a['optimal_inaccurate_steps']) for a in starts),
        phase_endpoints=sum(len(a['phase']) for a in starts),
        phase_iterations=sum(p['iterations'] for a in starts for p in a['phase']),
        largest_abs_relative_qt_dual_gap=max(a['max_abs_relative_qt_dual_gap'] for a in starts),
        monte_carlo_values=sum(r['draws'] for r in tested.values()),
        monte_carlo_max_abs=max(r['max_sample_error'] for r in tested.values()),
        reference=refs, summary=summary, differences=diffs, paired=pairwise,
        replay_checks_pass=True, author_geometry_verified=False, reference_equivalence_verified=False,
        printed_soc_used=False, paper_pass=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', action='store_true', help='print the full recomputed record')
    args = parser.parse_args()
    r = verify()
    if args.json:
        print(json.dumps(r, allow_nan=False, indent=2))
        return
    print(f"{len(r['starts'])} starts, {r['qt_steps']} QT steps, {r['phase_endpoints']} phase endpoints, "
          f"{r['monte_carlo_values']} paired rate values checked.")
    print(f"Solver warnings retained: {r['inaccurate_qt_steps']} optimal_inaccurate QT steps.")
    print('Language  Scheme     Start      Moment      E[log]      MC ratio     Fig.10')
    for l in LANGS:
        for n, row in r['summary'][l].items():
            print(f"{l:10}{n:11}{row['selected_id']:5} {row['moment_rate']:11.6f} "
                  f"{row['sample_mean']:11.6f} {row['empirical_ratio']:13.6f} "
                  f"{r['reference'][n]['figure_reading']:10.6f}")
    print('Numerical replay passed. Figure agreement and full-paper reproduction remain unverified.')


if __name__ == '__main__':
    main()
