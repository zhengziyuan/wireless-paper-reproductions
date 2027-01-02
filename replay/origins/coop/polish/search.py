"""Independent add-on phase refinement for cooperative Figures 4 and 5."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PROP = HERE.parent/'propagation'
sys.path.insert(0, str(PROP))
from propagate import channels, need
from wave_solve import solve_one
from wave_prices import certify
from clean_model import designs, banks
from moments import norm2, pairs
from power import Problem, solve, TOL
from replay import independent
from angles import ap_objective
from face import correct, jacobian_probe

METHODS = ('AP-AO', 'MR-S-TS', 'MR-TTS-TS')
PROTOCOL = 'sphere-envelope-2'
STEPS = 160
BACKTRACKS = 20
MEMORY = 12
GRADIENT = 5.e-8
AP_BLOCK = 5.e-6
BOUNDARY = 1.e-7
COLUMNS = ('iteration', 'halvings', 'status', 'increment_max', 'lower', 'upper',
           'gap', 'gt', 'max_power', 'gradient_inf', 'active_mask', 'price_status',
           'initial_gap', 'correction_rounds', 'price_iterations', 'lp_iterations', 'face')


def maximum(x):
    return float(np.max(np.abs(x)))


def label(i):
    return f'M{i:03d}'


def grid():
    index = banks()['multi']
    return [(f, label(index[cfg]), cfg) for f, _, cfg in designs() if f in (4, 5)]


def bitmask(bits):
    return sum(1 << j for j, active in enumerate(bits) if active)


def explicit(state, method, sol):
    """Replay with dense second and fourth moments and all unit-direction prices."""
    coeff = norm2(sol['v']) if method == 'AP-AO' else sol['v']
    data = independent(state, sol['t']/state.offset, sol['rho'], coeff, method)
    ratios, upper, power, gt, vectors = data
    diff = max(maximum(ratios-sol['sinr']), abs(min(ratios)-sol['value']),
               abs(upper-sol['upper']), maximum(power-sol['power']), abs(gt-sol['gt']))
    cfg = state.ch.cfg
    need(diff < 1.e-6 and max(power) <= cfg.power+1.e-7 and gt <= cfg.limit+1.e-8
         and min(ratios) > 0 and upper >= min(ratios)-1.e-8, 'independent feasibility')
    if method == 'AP-AO':
        need(maximum(vectors-sol['v']) < 1.e-6, 'recovered AP beams')
    return float(diff)


class Point:
    """One fixed command, its optimal transmission candidate and phase sensitivity."""
    def __init__(self, state, method, sol):
        self.x = state
        self.method = method
        self.ap = method == 'AP-AO'
        self.fast = method == 'MR-TTS-TS'
        self.sol = sol
        self.g = sol['value']
        self.cfg = state.ch.cfg
        z = None if self.ap else state.mr(self.fast)
        self.signal, self.denom, power, gt = self.outputs(state, z)
        need(maximum(self.signal/self.denom-sol['sinr']) < 1.e-7 and
             maximum(power-sol['power']) < 1.e-7 and abs(gt-sol['gt']) < 1.e-8,
             'point metrics')
        self.lam = sol['t']/state.offset
        self.price = sol['rho']/np.array([self.cfg.limit]+[self.cfg.power]*state.ch.j)
        self.scale = float(self.lam @ self.denom)
        self.grad = self.differential(z)
        need(self.scale > 0 and np.isfinite(self.grad).all(), 'finite sensitivity')
        watts = norm2(sol['v']) if self.ap else sol['v']*z.power
        used = np.r_[gt/self.cfg.limit, power/self.cfg.power]
        # Bits 0..17 are powered streams, 18..21 binding resources and
        # 22..25 positive resource multipliers. They are numerical flags.
        self.mask = bitmask(np.r_[watts.ravel() > BOUNDARY, used >= 1.-BOUNDARY,
                                  sol['rho'] > BOUNDARY])

    def outputs(self, x, mr=None):
        if self.ap:
            return x.active(self.sol['v'])
        return (mr if mr is not None else x.mr(self.fast)).metrics(self.sol['v'])

    def differential(self, mr):
        v = self.sol['v']
        a = self.lam
        g = self.g
        if self.ap:
            # Target i: h_i^H [w_i w_i^H - g sum_{k!=i} w_k w_k^H] h_i.
            # The scatter covariance and AP resource costs are phase invariant.
            B = ((1.+g)*np.eye(self.x.ch.u)-g)*a[None, :]
            dm = np.einsum('jki,jkn->jin', B*pairs(v, self.x.h), v)
            grad = self.x.ch.adjoint(self.x.phase, dm, -g*a*self.x.geo)
        else:
            # Coefficients stay fixed in this derivative. The directions, transmit
            # power, interference and protected-terminal power all change.
            grad = mr.derivative(v, a, -g*a, -g*self.price[0], -g*self.price[1:])
        return grad/self.scale

    def lagrangian(self, x):
        s, d, p, gt = self.outputs(x)
        return float((self.lam@(s-self.g*d) - self.g*self.price@np.r_[gt, p])/self.scale)

    def block_norm(self):
        if not self.ap:
            return None
        f = [ap_objective(self.x.ch, self.sol['v'], u) for u in range(self.x.ch.u)]
        return float(max(np.linalg.norm(fi(z)[1]) for fi, z in zip(f, self.x.phase)))

    def balanced(self):
        return (maximum(self.grad) <= GRADIENT and
                (not self.ap or self.block_norm() <= AP_BLOCK))

    def record(self):
        q = self.sol
        need(q['certified'], 'closed endpoint interval')
        coeff = norm2(q['v']) if self.ap else q['v']
        return dict(value=q['value'], upper=q['upper'], gap=q['gap'], gt=q['gt'],
                    power=q['power'].tolist(), sinr=q['sinr'].tolist(),
                    t=q['t'].tolist(), rho=q['rho'].tolist(), coeff=coeff.tolist(),
                    angles=np.angle(self.x.phase).tolist(), active=self.mask,
                    gradient_inf=maximum(self.grad), gradient_l2=float(np.linalg.norm(self.grad)),
                    ap_max_block=self.block_norm(), balanced=self.balanced(),
                    dense_error=explicit(self.x, self.method, q))


def recover(ch, method, row):
    """Build the beam from unit coefficients and archived prices, never from a chart."""
    phase = np.exp(1j*np.array(row['angles']))
    x = ch.moments(phase)
    t, rho, coeff = (np.asarray(row[key], float) for key in ('t', 'rho', 'coeff'))
    need(t.shape == (ch.u,) and rho.shape == (ch.j+1,) and coeff.shape == (ch.j, ch.u)
         and min(t) >= 0 and min(rho) >= 0 and coeff.min() >= 0
         and abs(t.sum()-1.) < 1.e-9 and abs(rho.sum()-1.) < 1.e-9, 'saved prices')
    ratios, bound, power, gt, beams = independent(x, t/x.offset, rho, coeff, method)
    value = float(min(ratios))
    gap = float((bound-value)/max(1., bound))
    need(maximum(ratios-row['sinr']) < 1.e-6 and abs(bound-row['upper']) < 1.e-6
         and abs(value-row['value']) < 1.e-6 and maximum(power-row['power']) < 1.e-6
         and abs(gt-row['gt']) < 1.e-7 and max(power) <= ch.cfg.power+1.e-7
         and gt <= ch.cfg.limit+1.e-8 and -1.e-9 <= gap <= TOL, 'replay source')
    v = beams if method == 'AP-AO' else coeff
    q = dict(v=v, value=value, upper=float(bound), gap=gap, power=power, gt=float(gt),
             sinr=ratios, rho=rho, t=t, certified=True, solver_status=0, steps=0, lp=0)
    return Point(x, method, q)


class FailedStep(Exception):
    pass


def price(ch, method, phase, start=None, use_face=False):
    x = ch.moments(phase)
    mr = None if method == 'AP-AO' else x.mr(method == 'MR-TTS-TS')
    prob = Problem(x, mr)
    try:
        sol = certify(prob, solve(prob, start=start))
        if use_face:
            sol = correct(prob, sol)
    except (np.linalg.LinAlgError, FloatingPointError) as exc:
        raise FailedStep(type(exc).__name__) from exc
    except ValueError as exc:
        if not str(exc).startswith(('power LP status', 'finite prices', 'bracket', 'direct endpoint replay')):
            raise
        raise FailedStep(str(exc)) from exc
    return Point(x, method, sol)


def direction(g, memory):
    """Inverse BFGS metric times the ascent gradient. y is the decrease in gradient."""
    q = g.copy()
    factors = []
    for s, y, sy in reversed(memory):
        a = (q@s)/sy
        factors.append(a)
        q -= a*y
    if memory:
        _, y, sy = memory[-1]
        q *= sy/(y@y)
    else:
        q *= min(100., .12/max(maximum(g), 1.e-15))
    for (s, y, sy), a in zip(memory, reversed(factors)):
        q += (a-(q@y)/sy)*s
    if q@g <= 0:
        memory.clear()
        q = g
    return q/max(1., maximum(q)/.6)


def trace_row(j, h, status, size, p):
    if p is None:
        return [j, h, status, float(size)]+[None]*(len(COLUMNS)-4)
    q = p.sol
    corr = q.get('price_correction', {})
    return [j, h, status, float(size), p.g, q['upper'], q['gap'], q['gt'],
            float(max(q['power'])), maximum(p.grad), p.mask, q['solver_status'],
            corr.get('initial_gap'), corr.get('rounds', 0), q['steps'], q['lp'], q.get('face')]


def refine(first, cap, use_face=True):
    """Monotone accepted lower values. Every attempted step gets its own bounds."""
    history = []
    p = first
    memory = []
    accepted = 0
    reason = 'steps'
    for j in range(1, cap+1):
        if p.balanced():
            reason = 'gradient'
            break
        g = p.grad.ravel()
        d = direction(g, memory)
        inc = float(d@g)
        if inc <= 0.:
            reason = 'no_direction'
            break
        for h in range(BACKTRACKS):
            if len(history) == 2*cap:
                reason = 'proposals'
                break
            alpha = .5**h
            step = alpha*d
            trial = p.x.phase*np.exp(1j*step.reshape(p.x.phase.shape))
            try:
                q = price(p.x.ch, p.method, trial, p.sol, use_face)
            except FailedStep as exc:
                history.append(trace_row(j, h, str(exc), maximum(step), None))
                continue
            if not q.sol['certified']:
                status = 'unclosed'
            elif q.g-p.g >= max(1.e-4*alpha*inc, 2.e-14*max(1., p.g)):
                status = 'accept'
            else:
                status = 'reject'
            history.append(trace_row(j, h, status, maximum(step), q))
            if status != 'accept':
                continue
            y = g-q.grad.ravel()
            sy = float(step@y)
            if sy > 1.e-10*np.linalg.norm(step)*np.linalg.norm(y):
                memory.append((step, y, sy))
                memory = memory[-MEMORY:]
            p = q
            accepted += 1
            break
        else:
            reason = 'backtrack'
            break
        if reason == 'proposals':
            break
    if p.balanced():
        reason = 'gradient'
    return p, dict(start=first.record(), end=p.record(), accepted=accepted,
                   stop=reason, trace=history)


def probes(p, use_face=True):
    """Differentiate a fixed Lagrangian, then allow transmission to adapt again."""
    z = p.x.phase
    ch = p.x.ch
    dense = np.cos(.371*(np.arange(z.size).reshape(z.shape)+1.))
    dense /= np.linalg.norm(dense)
    directions = {'dense': dense}
    if np.linalg.norm(p.grad) > 1.e-13:
        directions['steepest'] = p.grad/np.linalg.norm(p.grad)
    result = {}
    for name, direction_ in directions.items():
        exact = float(np.sum(direction_*p.grad))
        small = 1.e-5
        m, a = [p.lagrangian(ch.moments(z*np.exp(1j*h*direction_))) for h in (-small, small)]
        fixed = (a-m)/(2*small)
        need(abs(fixed-exact) <= 5.e-7*max(1., abs(exact)), 'fixed Lagrangian derivative')
        trials = []
        for size in (.001, .0001):
            sides = []
            for sign in (-1, 1):
                try:
                    q = price(ch, p.method, z*np.exp(1j*size*sign*direction_), p.sol, use_face)
                except FailedStep as exc:
                    sides.append(dict(failure=str(exc)))
                    continue
                sides.append(dict(lower=q.g, upper=q.sol['upper'], active=q.mask,
                                  gap=q.sol['gap'], closed=q.sol['certified']))
            trial = dict(size=size, minus=sides[0], plus=sides[1])
            if all('lower' in v for v in sides):
                b, a = sides
                trial.update(left=(p.g-b['lower'])/size, right=(a['lower']-p.g)/size,
                             low=(a['lower']-max(b['upper'], b['lower']))/(2*size),
                             high=(max(a['upper'], a['lower'])-b['lower'])/(2*size),
                             changed=not (b['active'] == p.mask == a['active']))
            trials.append(trial)
        result[name] = dict(expected=exact, fixed=fixed, absolute=abs(fixed-exact), repriced=trials)
    return result


def series(source, selected):
    """Recreate the lower-budget phase comparison without reading its published table."""
    cfgs = grid()
    tags = [k for _, k, _ in cfgs]
    need(len(tags) == 24 and len(set(selected)) == len(selected)
         and set(selected) <= set(tags) and selected, 'selected main settings')
    if source is not None:
        saved = {}
        for file in sorted(source.glob('multi-*.json')):
            for row in json.loads(file.read_bytes()):
                tag = label(row['id'])
                need(tag not in saved, 'unique input state')
                saved[tag] = row
    for fig in (4, 5):
        limits = [c.limit for f, tag, c in cfgs if tag in selected and f == fig]
        if not limits:
            continue
        prior = {}
        for f, tag, cfg in cfgs:
            if f != fig or cfg.limit > max(limits):
                continue
            row = saved[tag] if source is not None else solve_one(cfg, int(tag[1:]), 'sphere')
            need(row['settings'] == cfg.fields() and row['profile'] == 'sphere', 'sphere setup')
            ch = channels(cfg, 'sphere')[0][0]
            for method in METHODS:
                own = recover(ch, method, row['methods'][method])
                starts = {'own': own}
                winner = tag
                previous = None
                if method in prior:
                    prev, pcfg, phase, earlier = prior[method]
                    need(replace(pcfg, limit=cfg.limit) == cfg and pcfg.limit < cfg.limit, 'same channels')
                    q = price(ch, method, phase)
                    need(q.sol['certified'], 'unresolved neighbor power')
                    previous = dict(name=prev, lower=q.g, upper=q.sol['upper'], gap=q.sol['gap'])
                    if q.g > own.g+1.e-9*max(1., own.g):
                        winner = prev
                        starts['neighbor'] = q
                    need(max(own.g, q.g) >= earlier-1.e-6*max(1., earlier), 'relaxed budget')
                kept = starts.get('neighbor', own)
                prior[method] = winner, cfg, kept.x.phase, kept.g
                if tag not in selected:
                    continue
                if method != 'AP-AO':
                    # An extra search, separate from the TS-only phase paths.
                    data = row['methods'][method[:-2]+'PA']
                    starts['ap'] = recover(ch, method, dict(data, angles=row['methods']['AP-AO']['angles']))
                yield tag, f, cfg, method, previous, winner, starts


def study(selected, source=PROP/'sphere/states', cap=STEPS, use_face=True):
    need(1 <= cap <= 400, 'iteration cap')
    for tag, fig, cfg, method, previous, orig, initial in series(source, selected):
        paths, endpoints = {}, {}
        for name, p in initial.items():
            endpoints[name], paths[name] = refine(p, cap, use_face)
        choice = max(endpoints, key=lambda name: endpoints[name].g)
        best = endpoints[choice]
        checks = dict(primary=probes(initial['own'],use_face), selected=probes(best,use_face))
        jac = {}
        for label_, p in (('primary',initial['own']),('selected',best)):
            prob = Problem(p.x, None if p.ap else p.x.mr(p.fast))
            jac[label_] = jacobian_probe(prob,p.sol)
        yield dict(protocol=PROTOCOL if use_face else 'base-prices', figure=fig, case=tag,
                   method=method, settings=cfg.fields(), face_check=jac, selected_gradient=best.grad.tolist(),
                   seeds='states' if source is not None else 'fresh', retained_source=orig,
                   previous=previous, cap=cap, columns=COLUMNS, paths=paths, selected=choice, probes=checks)


def save(folder, row):
    name = f"{row['case']}-{row['method']}.json"
    with (folder/name).open('x', encoding='utf-8', newline='\n') as f:
        json.dump(row, f, allow_nan=False, separators=(',', ':'))
        f.write('\n')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', type=Path, required=True, help='new run directory')
    cli.add_argument('--cases', nargs='+', help='e.g. M046 M060. Default all 24 cases')
    cli.add_argument('--fresh', action='store_true', help='also solve primary designs from geometry')
    cli.add_argument('--cap', type=int, default=STEPS)
    cli.add_argument('--base-prices', action='store_true', help='omit the extra active-set Newton correction')
    args = cli.parse_args()
    chosen = args.cases or [tag for _, tag, _ in grid()]
    args.out.mkdir(parents=True)
    for item in study(chosen, None if args.fresh else PROP/'sphere/states', args.cap, not args.base_prices):
        save(args.out, item)
        print(item['case'], item['method'], item['selected'],
              item['paths'][item['selected']]['end']['value'], flush=True)
