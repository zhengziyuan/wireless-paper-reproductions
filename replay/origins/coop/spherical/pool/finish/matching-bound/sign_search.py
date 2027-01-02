"""A 64-sign matched-beam search for both one and three satellites."""
import numpy as np
from scipy.linalg import eig
from scipy.optimize import minimize
from mr_models import FAST, ALPHA, require
from transfer import reprice


def fixed(ch, theta):
    """Identical phase interface. Each spacecraft count uses its own power step."""
    z = np.exp(1j*theta.reshape(6, -1))
    if ch.j == 3:
        point, _ = reprice(ch, FAST, z)
        sol = point.sol
        require(sol['certified'], 'fixed MR price gap')
        return point.g, point.grad.ravel(), sol['v'], sol['rho'], sol['upper']
    s = ch.moments(z)
    f = s.mr(True)
    a, b, eta = f.desired[0], f.intf[0], s.offset
    resource = np.stack((f.leak[0]/ch.cfg.limit, f.power[0]/ch.cfg.power))
    candidates = []
    for row in resource:
        matrix = (b+eta[:, None]*row)/a[:, None]
        require(matrix.min() > 0., 'positive Perron problem')
        values, left, right = eig(matrix, left=True)
        idx = int(np.argmax(values.real))
        p = right[:, idx].real
        p = p/(p@row)
        lam = left[:, idx].real/a
        lam = lam/(lam@eta)
        require(min(lam) > 0. and min(p) > 0., 'positive Perron directions')
        candidates.append((float(1./values[idx].real), p, lam))
    active = int(candidates[1][0] < candidates[0][0])
    value, p, lam = candidates[active]
    den = eta+b@p
    require(max(resource@p) <= 1.+1.e-8 and max(abs(a*p/den-value)) < 2.e-8,
            'direct power check')
    rho = np.eye(2)[active]
    g = f.derivative(p[None, :], lam, -value*lam, -value*rho[0]/ch.cfg.limit,
                     -value*rho[1:]/ch.cfg.power)/(lam@den)
    return value, g.ravel(), p[None, :], rho, value


def finite_difference(ch, theta):
    t = theta+.14*np.cos(np.arange(len(theta)))
    direction = np.sin(np.arange(len(theta))+.37)
    direction /= np.linalg.norm(direction)
    h = 2.e-4
    left, _, p1, a, _ = fixed(ch, t-h*direction)
    right, _, p2, b, _ = fixed(ch, t+h*direction)
    _, g, p, c, _ = fixed(ch, t)
    switched = any(np.any((v > 1.e-7) != (u > 1.e-7))
                   for v, u in [(p1, p), (p2, p), (a, c), (b, c)])
    error = abs((right-left)/(2*h)-float(g@direction))
    return float(error), switched

def signs(ch):
    """Preserve the best evaluated point, including rejected line-search trials."""
    primary = np.angle(np.einsum('jinm,jin->im', ch.J.conj(), ch.d))
    starts = []
    for code in range(64):
        theta = primary+np.pi*((code >> np.arange(6)) & 1)[:, None]
        v, _, _, _, _ = fixed(ch, theta.ravel())
        starts.append((v, code, theta.ravel()))
    starts.sort(key=lambda z: (-z[0], z[1]))
    best = starts[0]
    trace = []
    for value, mask, initial in starts[:3]:
        top = value
        def objective(theta):
            nonlocal best, top
            trial, g, _, _, _ = fixed(ch, theta)
            if trial > best[0]:
                best = (trial, mask, theta.copy())
            top = max(top, trial)
            return -trial, -g

        z = minimize(objective, initial, jac=True, method='L-BFGS-B',
                     options=dict(ftol=1.e-15, gtol=1.e-10, maxiter=130,
                                  maxfun=360, maxls=40, maxcor=16))
        trace.append(dict(code=mask, initial=value, final=float(-z.fun), best=top,
                          iterations=int(z.nit), calls=int(z.nfev), status=int(z.status)))
    diff, changed = finite_difference(ch, starts[0][2])
    _, code, theta = best
    value, grad, p, price, upper = fixed(ch, theta)
    angles = theta.reshape(6, -1)
    s = ch.moments(np.exp(1j*angles))
    num, den, sat, gt = s.mr(True).metrics(ALPHA*p)
    require(max(sat) < ch.cfg.power and gt < ch.cfg.limit and p.min() >= 0.,
            'positive margins after the common power reserve')
    return dict(starts=trace, code=code, derivative=diff, switched=changed, nominal=value,
                fixed_upper=float(upper), lower=float(min(num/den)), resources=price.tolist(),
                gradient=float(max(abs(grad))), angles=angles.tolist(), powers=p.tolist())
