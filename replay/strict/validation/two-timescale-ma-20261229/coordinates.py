"""Audit every saved element move from consecutive sweep positions.

No optimizer is called. A tangent plane bounds the concave surrogate on the
outer polygon. Checking all its vertices gives an upper bound on improvement
over the accepted move, including when the optimum is on the boundary.
"""
import numpy as np
from physics import LN2, diag, herm, fixed_positions, STOP

TAU = 2*np.pi


def largest(curve, pair):
    # Entrywise absolute value in the curvature matrix, exact larger root.
    a, b, c = (curve @ pair).transpose(2, 0, 1)
    return (a+c+np.hypot(a-c, 2*b))/2


def products(d):
    return np.stack([d[..., 0]**2, abs(d[..., 0]*d[..., 1]), d[..., 1]**2], axis=-1)


def mrt(t, row, delta, sc, power):
    d, gain, k, _ = sc
    n, m = t.shape[1], len(d)
    diff = d[:, None, :]-d
    wave = np.exp(1j*TAU*(t @ d.T))
    gram = wave.swapaxes(1, 2) @ wave.conj()
    u = wave[np.arange(len(t)), row]
    single = u[:, :, None]*u.conj()[:, None, :]
    cross = gain[:, None]*gain
    np.fill_diagonal(cross, 0.)
    frac = cross/(1+k)**2
    direct = gain**2*(n*n+n*(2*k+1)/(1+k)**2)
    denom = n*sum(gain)/power + (frac*(k*k*abs(gram)**2+n*(2*k+1))).sum(axis=2)
    val = np.log1p(direct/denom).sum(axis=1)/LN2
    weights = direct/(LN2*denom*(direct+denom))
    factor = k*k*frac
    slopes = -2*TAU*(gram.conj()*single).imag*factor
    gradient = -np.einsum('su,suv,uvd->sd', weights, slopes, diff, optimize=True)
    blocks = np.einsum('suv,uvj->suj', factor*abs(gram-single), products(diff))
    a, b, c = np.moveaxis(blocks, -1, 0)
    rho = TAU**2*(weights*(a+c+np.hypot(a-c, 2*b))).sum(axis=1)
    inc = ((gradient-0.5*rho[:, None]*delta)*delta).sum(axis=1)
    return val, inc, gradient-rho[:, None]*delta


def zf(t, row, delta, sc, power):
    d, gain, k, _ = sc
    n, m = t.shape[1], len(d)
    h = np.exp(1j*TAU*(t @ d.T))
    chosen = h[np.arange(len(t)), row]
    h[np.arange(len(t)), row] = 0.
    factor = k/(1+k)
    cov = np.eye(m)/(1+k)+herm(h) @ h*(factor/n)
    inv = np.linalg.inv(cov)
    y = (n/m)*np.eye(m)+factor*inv
    x = (diag(inv).real[:, :, None, None]*y[:, None, :, :]
         - factor*inv.conj()[:, :, :, None]*inv[:, :, None, :])
    ymax = np.linalg.eigvalsh(x)[..., -1]
    hy = (chosen[:, None, :] @ y)[:, 0]
    hx = np.einsum('si,suij->suj', chosen, x)
    numer = (hy*chosen.conj()).sum(axis=1).real
    denom = (hx*chosen.conj()[:, None, :]).sum(axis=-1).real
    assert np.all(denom > 0)
    ratio = numer[:, None]/denom
    lin = hy[:, None, :]-ratio[:, :, None]*(hx-ymax[:, :, None]*chosen[:, None, :])
    q = 2*lin/denom[:, :, None]
    gradients = -TAU*((q.conj()*chosen[:, None, :]).imag @ d)
    rho = TAU**2*largest(abs(q), products(d))
    eta = power*gain*(n-m)/m
    base = ratio+1/eta
    change = ((gradients-0.5*rho[:, :, None]*delta[:, None, :])*delta[:, None, :]).sum(axis=-1)
    assert np.all(base+change > 0)
    grad_end = gradients-rho[:, :, None]*delta[:, None, :]
    tangent = (grad_end/(base+change)[:, :, None]).sum(axis=1)/LN2
    return (np.log1p(ratio*eta).sum(axis=1)/LN2,
            np.log1p(change/base).sum(axis=1)/LN2, tangent)



def certificate(t, rows, delta, tangent, extent, bounds=None):
    """Normalized polygon for a displacement. Reject empty polygons."""
    count, n = t.shape[:2]
    x = t[np.arange(count), rows]
    others = t[np.arange(n)[None, :] != rows[:, None]].reshape(count, n-1, 2)
    diff = others-x[:, None, :]
    norms = np.linalg.norm(diff, axis=2)
    assert np.all(norms >= 0.5-1e-6)
    box = np.broadcast_to(np.vstack([-np.eye(2), np.eye(2)]), (count, 4, 2))
    mat = np.concatenate([box, diff/norms[:, :, None]], axis=1)
    low, high = (-extent, extent) if bounds is None else map(np.asarray, bounds)
    rhs = np.column_stack([x-low, high-x, (norms**2-0.25)/(2*norms)])
    tol = 2e-12*np.maximum(1, abs(rhs).max(axis=1))
    violation = np.max((mat @ delta[:, :, None])[:, :, 0]-rhs, axis=1)
    i, j = np.triu_indices(3+n, 1)
    a, b = mat[:, i], mat[:, j]
    det = a[:, :, 0]*b[:, :, 1]-b[:, :, 0]*a[:, :, 1]
    ok = abs(det) > 1e-13
    num = rhs[:, i, None]*b-rhs[:, j, None]*a
    cand = np.stack([num[:, :, 1], -num[:, :, 0]], axis=-1)/np.where(ok, det, 1.)[:, :, None]
    ok &= np.all(cand @ mat.swapaxes(1, 2) <= (rhs+tol[:, None])[:, None, :], axis=2)
    assert np.all(np.any(ok, axis=1))
    slopes = (cand-delta[:, None, :]) @ tangent[:, :, None]
    gap = np.maximum(0, np.where(ok, slopes[..., 0], -np.inf).max(axis=1))
    return violation, tol, gap


def objective(t, sc, power, mode):
    n = t.shape[1]
    if mode == 'MRT':
        return mrt(t, np.zeros(len(t), int), np.zeros((len(t), 2)), sc, power)[0]
    d, gain, k, _ = sc
    m = len(d)
    h = np.exp(1j*TAU*t @ d.T)
    inv = np.linalg.inv((np.eye(m)+(k/n)*(herm(h) @ h))/(1+k))
    return np.log1p((power*(n-m)/m)*gain/diag(inv).real).sum(axis=1)/LN2



def audit(x, sc, power, mode, A=2., saved=None, bounds=None):
    """Check a sequence with the initial position first. Keep residuals separately."""
    x = np.asarray(x, float)
    n = x.shape[1]
    assert x.shape[2] == 2 and 2 <= len(x) <= 10001
    assert np.max(abs(x[0]-fixed_positions(n))) < 1e-12 and np.isfinite(x).all()
    extent = np.array([2, n//2])*A/2
    if bounds is not None:
        low, high = map(np.asarray, bounds)
        assert low.shape == high.shape == (2,) and (low < high).all()
        assert np.min(x-low) >= -1e-6 and np.min(high-x) >= -1e-6
    count = n*(len(x)-1)
    obj = objective(x, sc, power, mode)
    steps = np.diff(obj)/abs(obj[:-1])
    signed = bool((steps[:-1] >= STOP).all() and steps[-1] < STOP)
    initial_error = 0.
    if saved is not None:
        initial_error = float(np.max(abs(obj-np.asarray(saved['objective']))))
        assert len(saved['coordinate_updates']) == count
    results = dict(count=count, sweeps=len(x)-1, first_stop=signed, last_increase=float(steps[-1]),
                   objective=float(obj[-1]), max_objective_error=initial_error,
                   min_lower_slack=None, min_increment=None, max_normalized_violation=0.,
                   max_gap=0., max_gap_ratio=0., max_primal_ratio=0., saved_certificate_violations=0,
                   gap_exceedances=0, primal_exceedances=0)
    before = np.empty(count+1)
    before[-1] = obj[-1]
    changes = np.empty(count)
    func = mrt if mode == 'MRT' else zf
    for start in range(0, count, 512):
        end = min(start+512, count)
        i, row = np.divmod(np.arange(start, end), n)
        t = np.where((np.arange(n) < row[:, None])[:, :, None], x[i+1], x[i])
        delta = x[i+1, row]-x[i, row]
        value, increment, gradient = func(t, row, delta, sc, power)
        before[start:end] = value
        changes[start:end] = increment
        violation, tol, gap = certificate(t, row, delta, gradient, extent, bounds)
        limits = 1e-10*np.maximum(1, abs(value))
        for key, vector in [('max_gap', gap), ('max_gap_ratio', gap/limits),
                            ('max_normalized_violation', violation), ('max_primal_ratio', violation/tol)]:
            results[key] = max(results[key], float(vector.max()))
        results['gap_exceedances'] += int(np.count_nonzero(gap > limits))
        results['primal_exceedances'] += int(np.count_nonzero(violation > tol))
    real = np.diff(before)
    assert np.isfinite(before).all() and np.isfinite(changes).all()
    results['min_increment'] = float(real.min())
    results['min_lower_slack'] = float((real-changes).min())
    results['sweep_identity_error'] = float(abs(before[::n]-obj).max())
    if saved is not None:
        updates = saved['coordinate_updates']
        stored = np.array([[e['before'], e['after'], e['surrogate'], e['lower_bound_gap'],
                            e['certificate']['minorant_increment']] for e in updates])
        current = np.column_stack([before[:-1], before[1:], before[:-1]+changes, real-changes, changes])
        results['max_objective_error'] = max(initial_error, float(abs(stored-current).max()))
        for i, e in enumerate(updates):
            c = e['certificate']
            assert (e['sweep'], e['antenna']) == divmod(i, n)
            if not (e['solver_status'] == 'certified_global_2d' and e['original_subproblem_unchanged']
                    and c['global_objective_gap_upper_bound'] <= c['global_objective_gap_tolerance']
                    and c['maximum_normalized_constraint_violation'] <= c['normalized_constraint_tolerance']):
                results['saved_certificate_violations'] += 1
    return results

