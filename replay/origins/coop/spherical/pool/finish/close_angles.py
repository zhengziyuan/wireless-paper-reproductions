"""Finish unconverged pooled controls without touching the pooled archive.

This is an incremental diagnostic run. The only data input is ../states.
An AP modification also requires a separate reprice of the two PA controls.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
POOL = HERE.parent
sys.path.insert(0, str(POOL))
from transfer import (AP, FAST, STAT, DensePoint, FullProblem, Prices, TOL, bank,
                      channels, groups, load, maximum, need, np, pack,
                      phase_block, reprice)
from dense_links import contract
from moments import inner
from search import AP_BLOCK, GRADIENT, direction, MEMORY
from block_finish import derivatives, step
from face import Face
from verify_exact import Channel, decode, fields, finite
from harmonics import shifts

PROTOCOL = 'dense-close-1'
CLOSED = 2.e-10
ALLOWANCE = 2.e-12
TARGET = .72
MAX_BLOCKS = 24
MAX_ANGLES = 270
BACKTRACKS = 18
PA = {STAT: 'MR-S-PA', FAST: 'MR-TTS-PA'}


def selected():
    """Freeze the failing subset before any new evaluation."""
    cfgs = bank()
    base = load(POOL)
    sequence = [(key, name) for key, cfg in cfgs.items() for name in groups(cfg)]
    work = [(key, name) for key, name in sequence
            if not base[key]['methods'][name]['control']['balanced']]
    need(len(sequence) == 552 and len(work) == 73 and
         Counter(name for _, name in work) == {AP: 43, STAT: 5, FAST: 25},
         'pool revision or subset changed')
    return cfgs, base, work


def problem(ch, name, z):
    x = ch.moments(z)
    return FullProblem(x, None if name == AP else x.mr(name == FAST))


def recover(ch, name, rec):
    """Extract beams or MR weights from the archived commands and dual prices."""
    prob = problem(ch, name, np.exp(1j*np.asarray(rec['angles'])))
    t, rho, v = (np.asarray(rec[k]) for k in ('t', 'rho', 'coeff'))
    need(t.shape == (ch.u,) and rho.shape == (ch.j+1,) and v.shape == (ch.j, ch.u)
         and min(t) >= 0. and min(rho) >= 0. and v.min() >= 0.
         and max(abs(t.sum()-1.), abs(rho.sum()-1.)) < 1.e-10, 'simplex prices')
    block = prob.matrix(t, rho)
    xi = float(max(block.fractions(t, rho)[0]))
    need(0. < xi < 1., 'finite price')
    upper = xi/(1.-xi)
    if name == AP:
        v = block.direction*np.sqrt(v)[..., None]
        a, d, watts, leakage = prob.x.active(v)
    else:
        a, d, watts, leakage = prob.mr.metrics(v)
    sinr = a/d
    g = float(min(sinr))
    gap = (upper-g)/max(1., upper)
    cfg = ch.cfg
    need(max(watts) <= cfg.power+1.e-7 and leakage <= cfg.limit+1.e-8
         and g > 0. and rec['certified'] and -1.e-9 <= gap <= TOL, 'archive certificate')
    need(max(maximum(sinr-rec['sinr']), maximum(watts-rec['power']),
             abs(leakage-rec['gt']), abs(g-rec['value']), abs(upper-rec['upper']),
             abs(gap-rec['gap'])) < 1.e-8, 'archive metrics')
    q = dict(t=t, rho=rho, v=v, value=g, sinr=sinr, gt=float(leakage),
             upper=upper, power=watts, gap=gap, certified=True)
    p = DensePoint(prob.x, name, q)
    h = rec['control']
    need(abs(h['gradient']-maximum(p.grad)) < 2.e-10
         and (abs(h['block']-p.block_norm()) < 2.e-9 if p.ap else h['block'] is None)
         and bool(p.balanced()) == h['balanced'] and h['value'] == rec['value']
         and h['upper'] == rec['upper'], 'archived residuals')
    return p


def check_metrics(cfg, records):
    """Independent uncompressed moment replay, including all price bounds."""
    raw, _ = fields(cfg, 'sphere')
    direct = [Channel(cfg, b, raw) for b in (False, True)]
    corr, _ = finite(cfg)
    worst = 0.
    for name, row in records.items():
        a, upper, watts, gt = decode(row, records, name, cfg, direct, corr)
        gap = (upper-min(a))/max(1., upper)
        err = max(maximum(a-row['sinr']), abs(min(a)-row['value']), abs(upper-row['upper']),
                  maximum(watts-row['power']), abs(gt-row['gt']), abs(gap-row['gap']))
        need(err < 1.e-8 and 0. < min(a) and max(watts) <= cfg.power+1.e-7
             and gt <= cfg.limit+1.e-8 and -1.e-9 <= gap <= TOL and row['certified'],
             'independent interval')
        worst = max(worst, float(err))
    return worst


def quadratics(ch, v, i):
    """Exact fixed-beam AP blocks, using dense J and full scatter covariance."""
    d = inner(v, ch.d[:, i, None])
    response = np.concatenate((d[..., None], v.conj() @ ch.J[:, i]), axis=2)
    own = response[:, i].copy()
    response[:, i] = 0.
    other = np.vstack((response.reshape(-1, ch.m+1), np.r_[ch.gd[i], ch.g[i]]))
    a = own.conj().T @ own
    b = other.conj().T @ other
    b[0, 0] += 1. + ch.gv[i] + contract(ch.cov[:, i:i+1], v).sum()
    return a, b


def differential_test(p):
    """Independent coordinate shifts and AP Hessian-vector differences."""
    shifted = shifts(p)
    discrepancy = maximum(shifted-p.grad)
    need(discrepancy < 2.e-10, ('fixed-price shift', discrepancy))
    checks = dict(shift=discrepancy, maximum=maximum(shifted))
    if not p.ap:
        return checks
    worst = 0.
    for i, z in enumerate(p.x.phase):
        a, b = quadratics(p.x.ch, p.sol['v'], i)
        f, g, H = derivatives(a, b, z)
        evaluate = phase_block(p.x.ch, p.sol['v'], i)
        value, grad = evaluate(z)
        need(max(abs(f-value), abs(f-p.sol['sinr'][i]), maximum(g-grad)) < 1.e-9,
             'dense angular quadratic')
        h = np.cos(.67*(np.arange(len(z))+1)+i)
        h /= np.linalg.norm(h)
        eps = 1.e-5
        minus, plus = [evaluate(z*np.exp(1j*d*h))[1] for d in (-eps, eps)]
        err = maximum((plus-minus)/(2.*eps)-H@h)/max(1., maximum(H@h))
        need(err < 1.e-7, ('block curvature', err))
        worst = max(worst, err)
    checks['curvature'] = worst
    return checks


def residual(p):
    return max(maximum(p.grad)/GRADIENT, p.block_norm()/AP_BLOCK if p.ap else 0.)


def tight(p):
    q = p.sol
    return (q['certified'] and -CLOSED <= q['gap'] <= CLOSED
            and max(q['power']) <= p.cfg.power+1.e-8 and q['gt'] <= p.cfg.limit+1.e-9)


def short(record):
    keep = ('angles', 'control', 'value', 'upper', 'sinr', 'coeff', 'power', 'gt',
            'gap', 'certified', 't', 'rho')
    return {k: record[k] for k in keep if k in record}


def correct_support(prob, name, initial, counts):
    """Warm primal-dual correction. All columns and budgets price the bound."""
    visited = set()
    for threshold in (1.e-10, 1.e-4, 1.e-2):
        f = Face(prob, initial, threshold)
        support = tuple(f.stream)
        if support in visited:
            continue
        visited.add(support)
        try:
            q, steps, reason = f.correct()
        except (np.linalg.LinAlgError, FloatingPointError):
            q, steps, reason = None, 0, 'singular'
        counts['face_'+reason] += 1
        counts['newton_steps'] += steps
        if q is not None:
            point = DensePoint(prob.x, name, q)
            if tight(point):
                return point
    return None


def priced(ch, name, z, previous, counts):
    """No selection on an unclosed lower/upper interval."""
    counts['calls'] += 1
    prob = problem(ch, name, z)
    if previous is not None:
        p = correct_support(prob, name, previous.sol, counts)
        if p is not None:
            return p
    for seed in ([previous.sol, None] if previous is not None else [None]):
        counts['general'] += 1
        try:
            p, _ = reprice(ch, name, z, seed)
        except (np.linalg.LinAlgError, FloatingPointError, ValueError) as exc:
            if isinstance(exc, ValueError) and not str(exc).startswith(
                    ('power LP status', 'finite prices', 'bracket', 'direct endpoint replay')):
                raise
            counts[type(exc).__name__] += 1
            continue
        if tight(p):
            return p
        p = correct_support(prob, name, p.sol, counts)
        if p is not None:
            return p
    counts['no_interval'] += 1
    return None


class Finish:
    """Use exact fixed-beam blocks or the repriced angle derivative."""

    def __init__(self, start):
        self.p = start
        self.base = start.g
        self.best = self.base
        self.counts = Counter()
        self.path = []
        self.history = []
        self.changed = 0
        self.blocks = 0
        self.angles = 0

    def accept(self, mode, h, q):
        p = self.p
        need(tight(q) and q.g >= self.best - ALLOWANCE*max(1., self.best), 'accepted interval')
        if q.mask != p.mask:
            self.changed += 1
        self.path.append([mode, h, q.g, q.sol['upper'], maximum(q.grad), q.block_norm()])
        self.p = q
        self.best = max(self.best, q.g)

    def line(self, mode, inc):
        p = self.p
        g = p.grad.ravel()
        slope = float(g@inc)
        if slope <= 0.:
            self.counts['no_ascent'] += 1
            return False
        for h in range(BACKTRACKS):
            change = inc * .5**h
            z = p.x.phase * np.exp(1j*change.reshape(p.x.phase.shape))
            q = priced(p.x.ch, p.method, z, p, self.counts)
            if q is None:
                continue
            gain = q.g-p.g
            if gain < 1.e-4*slope*.5**h:
                if (q.g < self.best-ALLOWANCE*max(1., self.best)
                        or residual(q) >= .88*residual(p)):
                    self.counts['reject'] += 1
                    continue
                self.counts['roundoff'] += 1
            self.accept(mode, h, q)
            if mode == 'L':
                y = g-q.grad.ravel()
                curvature = float(change@y)
                if curvature > 1.e-10*np.linalg.norm(change)*np.linalg.norm(y):
                    self.history.append((change, y, curvature))
                    self.history = self.history[-MEMORY:]
            else:
                self.history.clear()
            return True
        return False

    def block(self):
        """One group of six fixed-beam Newton proposals, priced jointly."""
        p = self.p
        self.blocks += 1
        new = p.x.phase.copy()
        for i, z in enumerate(p.x.phase):
            a, b = quadratics(p.x.ch, p.sol['v'], i)
            new[i], info = step(a, b, z)
            self.counts['local_moves'] += info['moves']
            self.counts['local_tests'] += info['probes']
        return self.line('B', np.angle(new*p.x.phase.conj()).ravel())

    def solve(self):
        if not tight(self.p):
            q = priced(self.p.x.ch, self.p.method, self.p.x.phase, self.p, self.counts)
            if q is None or q.g < self.base-ALLOWANCE*max(1., self.base):
                return 'initial interval'
            self.accept('P', 0, q)
        while residual(self.p) > TARGET:
            if self.p.ap and maximum(self.p.grad) <= 5.e-7 and self.blocks < MAX_BLOCKS:
                if self.block():
                    continue
            if self.angles >= MAX_ANGLES:
                return 'iteration limit'
            self.angles += 1
            if self.line('L', direction(self.p.grad.ravel(), self.history)):
                continue
            if self.p.ap and self.blocks < MAX_BLOCKS and self.block():
                continue
            return 'line search'
        return 'target'


def run(index, cfgs, base, work):
    key, name = work[index]
    cfg = cfgs[key]
    before = base[key]['methods'][name]
    ch = channels(cfg)[0]
    start = recover(ch, name, before)
    need(not start.balanced(), 'selected nonstationary source')
    original_error = check_metrics(cfg, {name: before})
    pre = differential_test(start)
    prices = Prices()
    prices.case = key
    solver = Finish(start)
    associated = Counter()
    with prices.installed():
        status = solver.solve()
        p = solver.p
        rec = {name: short(p.final())}
        if p.ap and not cfg.single:
            # Recompute both PA baselines, using the actual new AP phases.
            for source, target in PA.items():
                q = priced(ch, source, p.x.phase, None, associated)
                need(q is not None and tight(q), ('PA bound', key, source))
                rec[target] = short(pack(target, q.sol, None, None))
    new = recover(ch, name, rec[name])
    post = differential_test(new)
    diff = check_metrics(cfg, rec)
    need(p.g >= start.g-ALLOWANCE*max(1., start.g), 'source lower bound')
    return dict(index=index, case=key, method=name, initial=start.snapshot(), methods=rec,
                exit=status, path=solver.path, counts=dict(solver.counts),
                blocks=solver.blocks, angles=solver.angles, changed=solver.changed,
                pa=dict(associated), lp=prices.stats(), before=pre, after=post,
                replay=max(original_error, diff), closed=bool(tight(new) and new.balanced()))


def write(out, rows):
    out = Path(out)
    data = (json.dumps(rows, allow_nan=False, separators=(',', ':'))+'\n').encode()
    need(len(data) < 700000, 'archive size')
    with out.open('xb') as f:
        f.write(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--first', type=int, default=0)
    parser.add_argument('--stop', type=int, default=73)
    parser.add_argument('--out', type=Path, required=True, help='New directory only')
    args = parser.parse_args()
    need(0 <= args.first < args.stop <= 73, 'half-open index range')
    cfgs, base, work = selected()
    args.out.mkdir(parents=True, exist_ok=False)
    for begin in range(args.first, args.stop, 10):
        end = min(begin+10, args.stop)
        rows = []
        for i in range(begin, end):
            r = run(i, cfgs, base, work)
            print(i, r['case'], r['method'], r['exit'], r['closed'], flush=True)
            rows.append(r)
        write(args.out/f'angles-{begin:02d}-{end-1:02d}.json', rows)


if __name__ == '__main__':
    main()
