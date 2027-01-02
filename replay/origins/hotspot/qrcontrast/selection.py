"""Compare the sign of the unshifted QT term with tests after adding one.

The shifted controls are frozen results in ../rounding. Two fresh paths use
the same physical channels, active solver, lifted optimizer and proposals.
Rows of phase contain exp(+i theta); the lifted vector is its conjugate.
"""
from pathlib import Path
import argparse
import json
import sys
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / 'rounding'
sys.path.insert(0, str(PREVIOUS))
import paired_qt as qt

POWER, TARGET, N, K, U = qt.POWER, qt.THRESHOLD, qt.TOTAL, qt.K, qt.U
CYCLES, PROPOSALS = qt.STEPS, qt.DRAWS
NAMES = ('strict', 'domain')
EXAMPLES = (0, 17, 499, 973, 999)
LN2 = np.log(2.)
need = qt.need


def unpack(x):
    a = np.asarray(x)
    return a[..., 0] + 1j * a[..., 1]


def power(x):
    return x.real * x.real + x.imag * x.imag


def field_terms(d, cascade, W, phases, a=None):
    """Directly evaluate b = 2 Re(conj(a) s) - |a|^2 D, excluding the 1 in 1+b.

    Project beams once and contract all candidates in a common matrix.
    D includes unit noise and fifteen other beams. The incumbent is row 0.
    """
    u, m, _ = cascade.shape
    Z = np.concatenate((cascade, d[:, None, :]), axis=1) @ W
    Z = np.ascontiguousarray(Z.transpose(1, 0, 2)).reshape(m + 1, -1)
    coeff = np.column_stack((phases, np.ones(len(phases))))
    y = (coeff @ Z).reshape(len(phases), u, -1)
    i = np.arange(u)
    signal = y[:, i, i]
    y[:, i, i] = 0.
    D = 1. + power(y).sum(axis=2)
    if a is None:
        a = signal[0] / D[0]
    term1 = 2. * (a.conj() * signal).real
    term2 = power(a) * D
    return term1 - term2, signal, D


def compare(b):
    """The two selectors use exactly the same log1p scores where both admit."""
    need(np.isfinite(b).all(), 'finite minorants')
    low = b.min(axis=1)
    valid = low > -1.
    strict = low > 0.
    shifted = 1. + low > 1.
    need(valid[0] and np.all(strict >= shifted), 'incumbent or threshold')
    domain = np.full(len(b), -np.inf)
    domain[valid] = np.log1p(b[valid]).sum(axis=1) / LN2
    prior = np.where(strict, domain, 0.)
    # argmax keeps the first entry on exact ties. Entry zero is incumbent.
    idx = (int(prior.argmax()), int(domain.argmax()))
    need(valid[idx[0]] and valid[idx[1]], 'valid selected points')
    return idx, domain, strict, shifted, valid


def replay_witness(arrays, draw):
    """Evaluate the *actual stored* incumbent and choices on a saved old path.

    This replay needs neither the orientation of the original eigenvectors
    nor the other 1,999 proposals. It does not infer which one would win.
    """
    old = json.loads((PREVIOUS / f'witness-{draw:04}.json').read_bytes())
    h, g, r = (x[draw] for x in arrays[:3])
    c = r[:, :, None] * g[None]
    rows = []
    for rec in old['steps']['legacy']:
        record = rec['rounding']
        phases = np.exp(1j * np.array([rec[key] for key in ('prior', 'legacy', 'domain')]))
        w = unpack(rec['beam'])
        b, signal, D = field_terms(h[K:], c, w, phases)
        a = signal[0] / D[0]
        # A second order of contraction checks signs even at very small b.
        full = np.stack([(h[K:] + p @ c) @ w for p in phases])
        i = np.arange(U)
        s = full[:, i, i]
        full[:, i, i] = 0.
        den = 1. + np.sum(abs(full)**2, axis=2)
        alt = 2 * (a.conj() * s).real - abs(a)**2 * den
        e = float(np.max(abs(b - alt) / np.maximum(1.e-285, abs(b))))
        need(np.all((alt > 0) == (b > 0)) and e < 1.e-6, 'sign audit')
        idx, scores, strict, shifted, valid = compare(b)
        actual = np.log1p(power(signal) / D).sum(axis=1) / LN2
        need(np.max(abs(actual - [rec['active'], *rec['rates']])) < 1.e-7, 'witness beams')
        need(np.max(abs(scores - [record['incumbent'], record['surrogate'],
                                   record['surrogate'] + record['loose']])) < 1.e-7, 'witness scores')
        for j, role in enumerate(('incumbent', 'shifted_strict', 'shifted_domain')):
            weakest = int(b[j].argmin())
            rows.append(dict(draw=draw, cycle=rec['step'], role=role, weak_user=weakest+1,
                min_b=float(b[j, weakest]), strict=bool(strict[j]), shifted=bool(shifted[j]),
                domain=bool(valid[j]), score=float(scores[j]), rate=float(actual[j]),
                relative_check=e, stored_rejected=record['rejected_first'],
                stored_strict_challengers=record['valid'], stored_strict_index=record['chosen'],
                stored_domain_index=record['log_only']))
    return rows


def proposals(V, phase, draw, cycle):
    e, vec = np.linalg.eigh(V)
    n = len(e)
    need(n == len(phase) + 1 and e[0] > -1.e-10 and max(abs(np.diag(V)-1)) < 1.e-8, 'cone')
    root = vec * np.sqrt(np.maximum(0., e))
    rng = np.random.default_rng([316799, draw, cycle])
    normal = (rng.standard_normal((PROPOSALS,n)) +
              1j * rng.standard_normal((PROPOSALS,n))) / np.sqrt(2.)
    raw = normal @ root.T
    need(abs(raw).min() > 1.e-13, 'well-defined rounding')
    f = raw[:, :-1] / raw[:, -1:]
    err = float(abs(root @ root.conj().T - V).max())
    return np.vstack([phase, (f/abs(f)).conj()]), err


def solve_step(library, d, cascade, protected, previous, draw, cycle, clocks):
    active, lifted, factor = library
    phase, w, warm, level = previous
    hu = d + phase @ cascade
    before = qt.stats(hu, hu @ w)[0]
    t0 = perf_counter()
    w, warm, ar = active.solve(hu, protected, w, before, np.full(K,TARGET), warm, power=POWER)
    a, now, margin, watts = qt.physical(hu, protected, w)
    need(abs(ar['before']-level)<1.e-7 and now >= level-1.e-6, 'active ascent')
    t1 = perf_counter()
    c, B = lifted.affine(d, cascade, w, a, qt.NOISE)
    fallback = False
    try:
        V, qr = factor.factor(c,B,phase)
    except (ArithmeticError, ValueError, np.linalg.LinAlgError):
        V, qr = qt.secondary(lifted, factor, c, B, phase)
        fallback = True
    need(max(ar['gap'],qr['gap']) <= 1.e-7, 'subproblem gaps')
    t2 = perf_counter()
    phases, err = proposals(V, phase, draw, cycle)
    b, signal, D = field_terms(d,cascade,w,phases,a)
    idx, scores, strict, shifted, domain = compare(b)
    clocks += np.array([t1-t0, t2-t1, perf_counter()-t2])
    need(abs(scores[0]-now) < 1.e-7 and abs(ar['rate']-now)<1.e-7, 'tight incumbent')
    need(scores[idx[1]] <= qr['upper'] + 1.e-7 and err < 1.e-7, 'lifted upper bound')
    # Repeat the physical score without using the minorant or block contractions.
    follow = []
    users = []
    for j in idx:
        trial = phases[j]
        hf = d + trial @ cascade
        _, value, _, _ = qt.physical(hf, protected, w)
        rates = qt.stats(hf, hf @ w)[1]
        need(np.max(abs(np.log1p(power(signal[j])/D[j])/LN2 - rates))<1.e-8, 'physical replay')
        need(np.max(abs(abs(trial)-1))<1.e-11 and value>=scores[j]-1.e-7, 'minorant')
        users.append(rates.tolist())
        follow.append((trial, w, warm, value))
    need(follow[1][-1] >= now - 1.e-7, 'domain descent')
    return dict(follow=follow, users=users, before=before, phase=phase, active=now, margin=margin,
                watts=watts, qr=qr, ar=ar, V=V, fallback=fallback, error=err, idx=idx, b=b,
                scores=scores, strict=strict, shifted=shifted, domain=domain)


COUNTS = ('rejected', 'empty', 'eligible', 'invalid', 'rounded_incumbent', 'rounded_rejections',
          'different', 'held', 'drop', 'fallback', 'retry', 'rank_gt_one')
EXTREMA = ('max_rank', 'active_gap', 'passive_gap', 'power_error', 'root_error', 'worst_drop',
           'largest_loss', 'shortfall')
STATS = ('active', 'rate', 'held', 'different', 'rejected', 'rounded_incumbent', 'empty',
         'invalid', 'rounded_rejections', 'drop', 'gain')


def snap(z, cycle):
    """Keep both alternative choices at one state in addition to its SDP witness."""
    v, vec = np.linalg.eigh(z['V'])
    ar, qr = z['ar'], z['qr']
    r = qr['rank_columns']
    A = vec[:, -r:] * np.sqrt(np.maximum(0., v[-r:]))
    need(np.max(abs(A @ A.conj().T - z['V'])) < 1.e-10, 'stored factor')
    selected = [0, *z['idx']]
    return dict(cycle=cycle, prior=np.angle(z['phase']).tolist(), beam=qt.pack(z['follow'][0][1]),
                auxiliary=qt.pack(z['before']), active=z['active'], margin=z['margin'],
                multipliers=ar['dual'], active_gap=ar['gap'], active_objective=ar['objective'],
                factor=qt.pack(A), diagonal=qr['dual'], passive_gap=qr['gap'],
                passive_objective=qr['objective'], choices=z['idx'],
                angles=[np.angle(x[0]).tolist() for x in z['follow']], users=z['users'],
                b=z['b'][selected].tolist(), scores=z['scores'][selected].tolist())


def log(q,z,branch,cycle):
    idx = z['idx']
    chosen = idx[branch]
    score = z['follow'][branch][-1]
    other = z['follow'][1-branch][-1]
    active = z['active']
    n = int(z['strict'][1:].sum())
    invalid = int((~z['domain'][1:]).sum())
    rounded = int((z['strict'][1:] & ~z['shifted'][1:]).sum())
    changed = idx[0] != idx[1]
    held = chosen == 0
    rejected = not z['strict'][0]
    weak = bool(z['strict'][0] and not z['shifted'][0])
    drop = score < active - 1.e-7
    rank = z['qr']['rank_columns']
    for key, value in zip(COUNTS, (rejected, n==0, n, invalid, weak, rounded, changed, held, drop,
                                    z['fallback'], len(z['ar']['failed_trials']), rank>1), strict=True):
        q[key] += int(value)
    loss = z['scores'][idx[1]]-z['scores'][idx[0]]
    for key, value in zip(EXTREMA, (rank, z['ar']['gap'], z['qr']['gap'], abs(z['watts']-POWER),
                      z['error'], active-score, loss, -z['margin']), strict=True):
        q[key] = max(q[key], float(value))
    if cycle in qt.POINTS:
        q['points'].append(dict(active=active, rate=score, other=other, chosen=chosen, eligible=n,
                             invalid=invalid, users=z['users'][branch]))
    return [float(t) for t in (active, score, held, changed, rejected, weak, n==0, invalid,
                                rounded, drop, loss)]


def trajectory(library, arrays, draw, clocks):
    need(qt.operating_point()==(POWER,TARGET) and PROPOSALS==2000 and CYCLES==100, 'budget')
    h, g, r, t = (arr[draw] for arr in arrays[:4])
    protected = h[:K]
    d = h[K:]
    cascade = r[:, :, None] * g[None]
    phase = np.exp(1j*t)
    w, minimum = qt.initial(h,g,r,t)
    _, level, _, _ = qt.physical(d+phase@cascade,protected,w)
    state = [(phase,w,None,level)]*2
    split = first_weak = 0
    trace = np.zeros((2,CYCLES,len(STATS)))
    logs = [dict.fromkeys(COUNTS+EXTREMA,0) for _ in NAMES]
    for q in logs:
        q['points'] = []
    witness = dict(draw=draw, initial=qt.pack(w), start=t.tolist(), steps={key:[] for key in NAMES})
    for i in range(1,CYCLES+1):
        z = solve_step(library,d,cascade,protected,state[0],draw,i,clocks)
        alt = z if not split else solve_step(library,d,cascade,protected,state[1],draw,i,clocks)
        if not split and z['idx'][0]!=z['idx'][1]:
            split = i
        if not first_weak and z['strict'][0] and not z['shifted'][0]:
            first_weak = i
        for j, record in enumerate((z,alt)):
            trace[j,i-1] = log(logs[j],record,j,i)
            if i in (1, *qt.POINTS, split, first_weak):
                witness['steps'][NAMES[j]].append(snap(record,i))
            state[j] = record['follow'][j]
    need(not logs[1]['drop'] and (split or logs[0]==logs[1]), 'coupling')
    row = dict(draw=draw, minimum=minimum, initial=level, split=split, first_weak=first_weak,
               strict=logs[0], domain=logs[1])
    return row,witness,trace


def batch(first=0,last=1,root=qt.STRICT,seconds=None, *, pilot=False):
    need(0 <= first < last <= N, 'range')
    ids = [0,973] if pilot else range(first,last)
    library = qt.solvers(root)
    start = perf_counter()
    previous = []
    elapsed = []
    entries = []
    selected = {}
    extremes = {}
    clocks = np.zeros(3)
    trend = np.zeros((2,CYCLES,len(STATS)))
    with qt.limits(POWER,TARGET):
        arrays,meta,admission = qt.inputs()
        for draw in ids:
            tick = perf_counter()
            if pilot:
                previous.extend(replay_witness(arrays,draw))
            try:
                row,example,history = trajectory(library,arrays,draw,clocks)
            except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
                raise ArithmeticError(f'Failed at draw {draw} after {len(entries)} completed draws') from exc
            delta = row['domain']['points'][-1]['rate'] - row['strict']['points'][-1]['rate']
            for j,value in enumerate((delta,-delta,row['strict']['largest_loss'],row['strict']['worst_drop'])):
                if value > 1.e-7 and (j not in extremes or extremes[j][0] < value):
                    extremes[j] = (value,example)
            if draw in EXAMPLES:
                selected[draw] = example
            entries.append(row)
            trend += history
            elapsed.append(perf_counter()-tick)
            if seconds is not None and perf_counter()-start >= seconds:
                break
    for _, example in extremes.values():
        selected[example['draw']] = example
    return dict(first=first, stop=draw+1, requested=last, entries=entries, pilot=pilot,
                previous=previous, meta=meta, admission=admission, history=trend.tolist(),
                witnesses=[selected[j] for j in sorted(selected)], cost=clocks.tolist(), seconds=elapsed)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--last',type=int,default=1)
    p.add_argument('--pilot',action='store_true')
    p.add_argument('--output',type=Path)
    args = p.parse_args()
    data = batch(args.first,args.last,pilot=args.pilot)
    for row in data['entries']:
        print(row['draw'],row['split'],row['first_weak'],
              *(x['rate'] for name in NAMES for x in row[name]['points']))
    if args.output:
        with args.output.open('x',encoding='utf8') as f:
            json.dump(data,f,allow_nan=False)
