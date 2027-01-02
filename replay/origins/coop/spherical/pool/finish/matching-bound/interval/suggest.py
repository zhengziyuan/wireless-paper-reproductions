"""Optional floating-point generation. This code is not a trusted verifier."""
from pathlib import Path
import argparse
import json
import math
import numpy as np

from exact_mr import M, Q, S, SIZE, TRI, USERS, HERE, pairs, require
from matrix_bound import DEN, Ledger
from relax_mr import relax, scene
from verify_mr import order


def middle(q):
    return (q.lo+q.hi)/(2*S)


def matrix(a):
    h = np.empty((SIZE, SIZE), complex)
    for (i, j), (real, imag) in zip(TRI, a, strict=True):
        x = complex(middle(real), middle(imag))
        h[i, j] = h[j, i] = x.real
        if i != j:
            h[i, j] = x
            h[j, i] = x.conjugate()
    return h


def support(h, pad, shift=None):
    """Schur multiplier on a sphere. Return a candidate, not the proof."""
    a = h[1:, 1:] if shift is None else h[1:, 1:]-np.diag(shift)
    eig, u = np.linalg.eigh(M*a)
    v = np.sqrt(M)*(u.conj().T@h[1:, 0])
    mass = np.square(np.abs(v))
    lo = max(0., eig[-1])+pad
    hi = lo+np.linalg.norm(v)+pad
    for _ in range(45):
        mu = (lo+hi)/2.
        if np.sum(mass/np.square(mu-eig)) > 1.:
            lo = mu
        else:
            hi = mu
    tail = np.full(M, hi/M+pad)
    if shift is not None:
        tail += shift
    value = h[0, 0].real+np.sum(mass/(hi-eig))+tail.sum()+3*pad
    vec = v/(hi-eig)
    if eig[-1] > 0. and np.linalg.norm(vec) < 1.-1.e-8:
        phase = vec[-1]/abs(vec[-1]) if vec[-1] else 1.
        vec[-1] = phase*np.sqrt(max(0., 1.-np.linalg.norm(vec[:-1])**2))
    x = np.r_[1., np.sqrt(M)*(u@vec)]
    return value, tail, x


def upper(a, b=None, floor=None):
    """Two heuristic diagonal choices: spherical and linearized on the torus."""
    ratio = b is not None
    level = a[0, 0].real/b[0, 0].real if ratio else 0.
    answer = np.inf
    best = None
    def try_level(value, shifts=None):
        nonlocal answer, best
        k = a-value*b if ratio else a
        scale = max(1.e-12, float(np.max(np.abs(a))), float(np.max(np.abs(k))))
        pad = scale*2.e-10
        bound, tail, x = support(k, pad, shifts)
        if ratio:
            bound = value+max(0., bound)/floor
        if bound < answer:
            answer, best = bound, tail
        return x
    for _ in range(12 if ratio else 1):
        x = try_level(level)
        if ratio:
            nxt = np.vdot(x, a@x).real/np.vdot(x, b@x).real
            if abs(nxt-level) < 1.e-10*max(1.e-9, abs(level)):
                break
            level = nxt
    diff = a-level*b if ratio else a
    x = np.exp(1j*np.angle(diff[:, 0]))
    x[0] = 1.
    for _ in range(14):
        if ratio:
            level = np.vdot(x, a@x).real/np.vdot(x, b@x).real
        h = a-level*b if ratio else a
        y = (h@x)[1:]
        shifts = np.real(np.conj(x[1:])*y)
        x[1:] = np.exp(1j*np.angle(y-np.diag(h)[1:]*x[1:]))
    try_level(level, shifts)
    return answer, best


def pack(b, c, tail):
    t = [round(DEN*float(x)) for x in tail]
    if min(t) == max(t):
        t = t[:1]
    return [round(DEN*float(b)), round(DEN*float(c))]+t


def suggest(a, b, mode, floor, hint, zero_ok):
    f = matrix(a)
    if mode == 'absolute':
        c, tail = upper(f)
        return pack(0, c, tail)
    h, low = matrix(b), middle(floor)
    if mode == 'ratio':
        t, tail = upper(f, h, low)
        return pack(t, 0, tail)
    require(mode == 'affine', 'witness type')
    slope, span, sign = hint
    t = middle(slope)
    c, tail = upper(f-t*h)
    if sign < 0 and min(-t-c/middle(q) for q in span) < 1.e-12:
        t, tail = upper(f, h, low)
        c = 0.
        if t >= -1.e-15:
            require(zero_ok, 'analytic zero bound')
            return []
    return pack(t, c, tail)


def prices(modes, cents):
    """Propose one price per receiver vertex using a positive homogeneous map."""
    ids = np.array([m[0] for m in modes])
    a = np.array([m[1] for m in modes], float)/float(S)
    costs = np.array([m[2] for m in modes], float)/float(S)
    gt = np.array([m[3] for m in modes], float)/float(S)
    b = costs+(100./cents)*gt[:, None, None]
    rows = np.arange(len(modes))
    lam = np.ones((6, a.shape[-1]))
    high = np.inf
    selected = None
    for _ in range(100):
        c = b*lam
        least = c.min(axis=2)
        least[rows, ids] = 0.
        cap = (c[rows, ids]+least.sum(axis=1, keepdims=True))/a
        next_price = np.stack([cap[ids == k].min(axis=0) for k in USERS])
        require(next_price.min() > 0., 'positive candidate')
        ratio = lam/next_price
        if ratio.max() < high:
            high = ratio.max()
            selected = lam.copy()
        if ratio.max() <= (1.+1.e-10)*ratio.min():
            break
        # A vertex with a large self cost may be slack at every price.
        # Keep such vertices from consuming all digits during normalization.
        limited = np.minimum(next_price, 100.*next_price.min(axis=1, keepdims=True))
        lam = .2*lam+.8*limited/limited.mean()
    selected /= selected.max()
    require(selected.min() > 1.e-17, 'price dynamic range')
    return [[max(1, round(float(x)*DEN)) for x in v] for v in selected]


def command(angle):
    x, y = math.cos(angle), math.sin(angle)
    sign = 1 if x >= 0. else -1
    return [sign, round(Q*sign*y/(1.+abs(x)))]


def control(row):
    return dict(commands=[[command(v) for v in z] for z in row['angles']],
                square=[[round(Q*.9998*p) for p in values] for values in row['powers']])


def save(path, data):
    body = (json.dumps(data, separators=(',', ':'), allow_nan=False)+'\n').encode('ascii')
    require(len(body) < 700000, 'packet size')
    with path.open('xb') as f:
        f.write(body)


def generate(target, source):
    target.mkdir(exist_ok=False, parents=True)
    policies = {}
    offers = {}
    for file in sorted(source.glob('proof-*.json')):
        for row in json.loads(file.read_bytes()):
            tag = row['id']
            require(tag not in policies, 'unique controls')
            # No objective, candidate score, figure or price from this archive.
            policies[tag] = control(row['search'])
    chosen = {}
    models = {}
    for multi, single in pairs():
        win, lose = order(multi, single)
        chosen[win.name()] = policies[win.name()]
        name = scene(lose)
        if name not in models:
            book = Ledger([], suggest)
            models[name] = relax(lose, book)
            save(target/(name+'.json'), book.rows)
            print(name, len(book.rows), 'diagonals', flush=True)
        if lose.name() not in offers:
            offers[lose.name()] = prices(models[name], lose.cents)
    require((len(chosen), len(offers), len(models)) == (60, 84, 7), 'packet inventory')
    save(target/'commands.json', chosen)
    save(target/'prices.json', offers)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--records', type=Path, default=HERE.parent/'refinements')
    args = parser.parse_args()
    generate(args.out, args.records)
