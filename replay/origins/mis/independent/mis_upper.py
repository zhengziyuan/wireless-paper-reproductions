"""Upper bounds for all stationary competitors via weighted aperture energy.

The optimizer uses only dimensions and angles. Every positive diagonal and
every user simplex vector gives a valid upper bound, including the initial pair.
"""
from math import prod
import json
import numpy as np

from mis_audit import HERE, load, need, read

STEPS = 384


def steering(first, k):
    """Canonical columns correspond to the cosine of the azimuth."""
    r, c = np.indices(first).reshape(2, -1)
    alpha = np.linspace(-np.pi/3, np.pi/3, k)[:, None]
    return np.exp(1j*np.pi/np.sqrt(2)*(np.sin(alpha)*r+np.cos(alpha)*c))


def search(first, k):
    A = steering(first, k)
    M = prod(first)
    w = np.ones(k)/k
    t = np.ones(M)
    best = np.inf
    record = {}
    for step in range(STEPS+1):
        B = np.sqrt(w[:, None]/t)*A
        lam, U = np.linalg.eigh(B@B.conj().T)
        top = lam[-1]
        bound = .01*M*top
        if step == 0:
            initial = bound
        if bound < best:
            best = bound
            record = dict(upper=float(bound), uniform=float(initial), step=step, steps=STEPS,
                          user_weights=w.tolist(), diagonal=t.tolist())
        if step == STEPS:
            break
        # Average nearly active directions to stabilize eigenvalue ties.
        temp = .2/(1+step/8)**1.4
        mix = np.exp((lam/top-1)/temp)
        mix /= mix.sum()
        G = (U*mix)@U.conj().T
        du = abs(U)**2@(mix*lam)/(top*w)
        dt = np.sum((G@B)*B.conj(), axis=0).real/(top*t)
        rate = 1./(1+step/24)**.7
        w *= np.exp(-rate*du/np.max(du))
        t *= np.exp(rate*dt/np.max(dt))
        # Restore the mirrored angle and aperture symmetries.
        w = .5*(w+w[::-1])
        x = t.reshape(first)
        x = .5*(x+x[::-1])
        t = (.5*(x+x[:, ::-1])).ravel()
        w = np.maximum(1.e-12, w)
        t = np.maximum(1.e-6, t)
        w /= w.sum()
        t /= t.mean()
    return record


def audit(q, witness):
    """Test the diagonal majorant in the original cell space."""
    m = q['first']
    M, k = prod(m), q['users']
    A = steering(m, k)
    w = np.asarray(witness['user_weights'])
    t = np.asarray(witness['diagonal'])
    upper = witness['upper']
    need(w.shape == (k,) and t.shape == (M,) and min(w) >= 0 and min(t) > 0, 'positive weights')
    need(abs(w.sum()-1.) < 1.e-10 and abs(t.mean()-1.) < 1.e-10, 'weight normalization')
    need(0 <= witness['step'] <= witness['steps'] == STEPS, 'weight search budget')
    s = upper/(.01*M)
    H = A.conj().T@(w[:, None]*A)
    least = np.linalg.eigvalsh(np.diag(s*t)-H)[0]
    initial = .01*M*np.linalg.eigvalsh(A@A.conj().T)[-1]/k
    need(abs(initial-witness['uniform']) < 1.e-8 and upper <= initial+1.e-8, 'spectral comparison')
    need(abs(least) < 1.e-8 and q['score'] <= upper+1.e-8, 'fixed energy bound')
    return float(least)


def verify(root=HERE):
    fixed = load('fixed', root)
    bank = read(root/'fixed-bounds.json')
    need(len(fixed) == 127 and set(bank) == set(fixed), 'stationary comparison grid')
    for code, q in fixed.items():
        need(bank[code]['code'] == code, 'bound key')
        audit(q, bank[code])
    return bank


def compute(root=HERE):
    fixed = load('fixed', root)
    need(len(fixed) == 127, 'all stationary controls')
    out = {}
    for code, q in fixed.items():
        witness = search(q['first'], q['users'])
        audit(q, witness)
        out[code] = dict(code=code, **witness)
    return out


if __name__ == '__main__':
    old = verify()
    new = compute()
    print(json.dumps(dict(controls=len(new),
                          maximum_change=max(abs(q['upper']-old[key]['upper']) for key, q in new.items())),
                     indent=2, allow_nan=False))
