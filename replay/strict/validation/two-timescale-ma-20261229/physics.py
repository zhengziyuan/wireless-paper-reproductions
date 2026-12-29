"""Independent receiver and fixed-array checks for the two-timescale experiments.

One call evaluates all 1000 draws for a geometry. The bank's seed is a
reconstruction choice. No published figure value enters any computation.
"""
import math
import numpy as np

LN2 = math.log(2)
BIS = 1e-12
STOP = 5e-5
CAP = 1500


def generated(n, m, g):
    """Portable replay of the disclosed bank generator, independent of power."""
    rng = np.random.default_rng(np.random.SeedSequence([241005912, n, m, g]))
    d = rng.uniform(50, 70, m)
    th = rng.uniform(-np.pi/2, np.pi/2, m)
    ph = rng.uniform(-np.pi/2, np.pi/2, m)
    shape = (1000, n, m)
    z = (rng.normal(size=shape)+1j*rng.normal(size=shape))/np.sqrt(2)
    return d, th, ph, z, rng


def fixed_positions(n):
    r, c = 2, n//2
    assert n in (4, 6, 8)
    a, b = np.indices((r, c))
    return np.column_stack([a.ravel()-(r-1)/2, b.ravel()-(c-1)/2])/2


def scenario(n, m, g, kappa):
    distance, elevation, azimuth, z, _ = generated(n, m, g)
    directions = np.column_stack([np.cos(elevation)*np.sin(azimuth), np.sin(elevation)])
    gain = (1e-4/1e-11)*distance**(-2.8)
    return directions, gain, kappa, z


def channel(position, scenario, spatial_root=None):
    direction, gain, kappa, z = scenario
    phase = np.exp(2j*np.pi*(np.asarray(position) @ direction.T))
    if spatial_root is not None:
        z = spatial_root @ z
    return (math.sqrt(kappa)*phase+z)*np.sqrt(gain/(1+kappa))


def herm(a):
    return a.swapaxes(-1, -2).conj()


def diag(a):
    return np.diagonal(a, axis1=-2, axis2=-1)


def measure(y):
    received = abs(y)**2
    desired = diag(received).copy()
    u = np.arange(y.shape[-1])
    received[:, u, u] = 0
    return np.log1p(desired/(1+received.sum(axis=-1))).sum(axis=-1)/LN2


def mobile(h, power, mode):
    if mode == 'MRT':
        w = h*np.sqrt(power/(abs(h)**2).sum(axis=(1, 2), keepdims=True))
    else:
        assert mode == 'ZF'
        # QR avoids making the normal equations in the primary implementation.
        q, r = np.linalg.qr(h)
        basis = q @ herm(np.linalg.inv(r))
        w = basis*np.sqrt((power/h.shape[-1])/(abs(basis)**2).sum(axis=1, keepdims=True))
    obs = herm(h) @ w
    norm = (abs(w)**2).sum(axis=(1, 2))
    leak = abs(obs)
    u = np.arange(h.shape[-1])
    leak[:, u, u] = 0
    return measure(obs), norm, leak.max(axis=(1, 2))*np.sqrt(1e-11)


def waterfill(h, power):
    r = np.linalg.qr(h, mode='r')
    cost = (abs(np.linalg.inv(r))**2).sum(axis=2)
    sorted_cost = np.sort(cost)
    levels = (power+np.cumsum(sorted_cost, axis=1))/np.arange(1, h.shape[-1]+1)
    level = np.min(levels, axis=1, keepdims=True)
    allocation = np.maximum(level-cost, 0)
    assert np.max(abs(allocation.sum(axis=1)-power)) < 1e-9
    return np.log1p(allocation/cost).sum(axis=1)/LN2


def multiplier(lam, b2, budget):
    """Apply the original upper bisection endpoint to each active sample."""
    def used(nu):
        den = lam + nu[:, None]
        with np.errstate(divide='ignore', invalid='ignore'):
            terms = b2/den**2
        terms = np.where((den == 0) & (b2 <= BIS**2), 0, terms)
        return terms.sum(axis=1)
    lo = np.zeros(len(lam))
    active = used(lo) > budget
    hi = active.astype(float)
    for _ in range(100):
        grow = used(hi) > budget
        if not grow.any():
            break
        hi[grow] *= 2
    else:
        raise ArithmeticError('power multiplier bracket')
    for _ in range(120):
        todo = (hi-lo) > BIS*np.maximum(hi, 1)
        if not todo.any():
            return hi
        mid = (lo+hi)/2
        large = used(mid) > budget
        lo = np.where(large & todo, mid, lo)
        hi = np.where(~large & todo, mid, hi)
    raise ArithmeticError('bisection budget')


def fixed_qt(h, power, scheme):
    """Full fixed-array QT. Stop each draw independently and retain cap events."""
    n, m = h.shape[-2:]
    assert scheme in ('FPA-MRT', 'FPA-OPT')
    v = h/np.linalg.norm(h, axis=1, keepdims=True)
    y0 = herm(h) @ v
    y = y0*np.sqrt(power/m)
    pending = np.arange(len(h))
    rate = measure(y)
    iterations = np.zeros(len(h), int)
    converged = np.zeros(len(h), bool)
    max_power_excess = max_decrease = max_complementarity = 0.
    for k in range(1, CAP+1):
        total = 1+(abs(y)**2).sum(axis=-1)
        target = diag(y)
        scale = total/((total-abs(target)**2)*LN2)
        eta = target/total
        coeff = scale*abs(eta)**2
        if scheme == 'FPA-MRT':
            hv = y0[pending]
            q = (coeff[:, :, None]*(abs(hv)**2)).sum(axis=1)
            rhs = scale*(eta.conj()*diag(hv)).real
            nu = multiplier(q, rhs**2, power)
            denom = q+nu[:, None]
            a = np.divide(rhs, denom, out=np.zeros_like(rhs), where=denom > 0)
            w = v[pending]*a[:, None, :]
            y = hv*a[:, None, :]

        else:
            a = h[pending]
            q = (a*coeff[:, None, :]) @ herm(a)
            rhs = a*(scale*eta)[:, None, :]
            lam, u = np.linalg.eigh(q)
            assert (lam[:, 0] >= -BIS*np.maximum(1, lam[:, -1])).all()
            lam = np.maximum(0, lam)
            rhs0 = herm(u) @ rhs
            energy = (abs(rhs0)**2).sum(axis=-1)
            nu = multiplier(lam, energy, power)
            denom = lam+nu[:, None]
            basis = np.divide(rhs0, denom[:, :, None], out=np.zeros_like(rhs0), where=denom[:, :, None] > 0)
            w = u @ basis
            y = herm(a) @ w
        residual = (abs(w)**2).sum(axis=(1, 2))-power
        max_power_excess = max(max_power_excess, float(residual.max()))
        max_complementarity = max(max_complementarity, float(abs(nu*residual).max()))
        updated = measure(y)
        old = rate[pending]
        increase = updated-old
        assert np.isfinite(updated).all() and (old > 0).all()
        max_decrease = max(max_decrease, float(-increase.min()))
        stop = increase/abs(old) < STOP
        rate[pending] = updated
        iterations[pending] = k
        converged[pending] = stop
        if stop.all():
            break
        y = y[~stop]
        pending = pending[~stop]
    return rate, dict(unconverged=int((~converged).sum()), steps=int(iterations.sum()),
                      longest=int(iterations.max()), max_power_excess=max_power_excess,
                      max_complementarity=max_complementarity, max_decrease=max_decrease)


def fixed_suite(sc, power):
    n = sc[3].shape[1]
    h = channel(fixed_positions(n), sc)
    rates = {'FPA-ZF': waterfill(h, power)}
    stats = {}
    for kind in ('FPA-MRT', 'FPA-OPT'):
        rates[kind], stats[kind] = fixed_qt(h, power, kind)
    return rates, stats

