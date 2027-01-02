"""Replay the matched sign screen and retain every returned control.

The optimizer has no input files. Run with --out and a new directory, or
use --help to select a block. The physical model lives in the parent tree.
"""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
from scipy.optimize import minimize
from power_face import Fields, maxabs, need, THRESHOLD, FACE_EPS, RESERVE

HERE = Path(__file__).resolve().parent
MODEL = HERE.parent
sys.path.insert(0, str(MODEL))
from mr_models import FAST, channels, source, ALPHA
from sign_search import fixed, finite_difference

CASES = tuple(['M%03d' % i for i in (*range(35, 47), *range(55, 67))] +
              ['S%03d' % i for i in range(96)])
GROUP = 8
BUDGET = dict(ftol=1.e-15, gtol=1.e-10, maxiter=130, maxfun=360, maxls=40, maxcor=16)
LONG = dict(ftol=0., gtol=2.e-9, maxiter=520, maxfun=1440, maxls=40, maxcor=32)


def channel(cfg):
    x = channels(cfg)[0]
    need(x.u == 6 and x.m == 25 and x.j in (1, 3) and cfg.signed, 'MR study settings')
    need(ALPHA == RESERVE, 'same power reserve')
    return Fields(x)


def commands(run):
    yield 'returned', run['returned']
    if run['trial'] is not None:
        yield 'trial', run['trial']


def record(run):
    return run['returned'] if run['trial'] is None else run['trial']


def passes(x):
    """Apply the physical price and angular tests independently of solver codes."""
    return (x['regular'] and x['grad'] <= THRESHOLD and x['legacy'] <= THRESHOLD and
            x['gradient_error'] <= 1.e-8 and
            -1.e-8 <= x['dual'] - x['nominal'] <= 2.e-8 * max(1., x['dual']))


def direction(size):
    u = np.sin(np.arange(size) + .37)
    return u / np.linalg.norm(u)


def capture(fields, theta):
    """Always reprice at x, including after an abnormal line-search return."""
    t = np.asarray(theta, dtype=float).reshape(fields.ch.u, fields.ch.m)
    beta, grad, p, rho, upper = fixed(fields.ch, t.ravel())
    columns = fields.at(t)
    physical = columns.physical(p)
    independent, face = columns.branch(p, beta, rho)
    k = int(np.argmax(abs(independent)))
    need(abs(physical['nominal'] - beta) < 2.e-8 and
         physical['lower'] <= min(upper, face['dual']) + 1.e-9, 'fixed price interval')
    return dict(angles=t.tolist(), coeff=p.tolist(), beta=float(beta), bound=float(upper),
                legacy=maxabs(grad), gradient_error=maxabs(grad - independent), axis=k,
                component=float(independent[k]), slope=float(independent @ direction(grad.size)),
                **physical, **face)


def run(fields, theta, initial, options):
    """L-BFGS-B, recording the best objective call even if the step is rejected."""
    best = (float(initial), theta.copy())
    calls = 0

    def objective(x):
        nonlocal best, calls
        val, g, _, _, _ = fixed(fields.ch, x)
        calls += 1
        if val > best[0]:
            best = (float(val), x.copy())
        return -val, -g

    z = minimize(objective, theta, jac=True, method='L-BFGS-B', options=options.copy())
    need(calls == int(z.nfev), 'function call count')
    x = capture(fields, z.x)
    y = None if np.array_equal(best[1], z.x) else capture(fields, best[1])
    need(abs((x if y is None else y)['beta'] - best[0]) < 1.e-8, 'trial price replay')
    return dict(initial=float(initial), reported=float(-z.fun), best=best[0],
                status=int(z.status), iterations=int(z.nit), calls=calls,
                message=str(z.message), returned=x, trial=y)


def seeds(ch):
    base = np.angle(np.einsum('jinm,jin->im', ch.J.conj(), ch.d))
    for code in range(64):
        yield (base + np.pi * ((code >> np.arange(6)) & 1)[:, None]).ravel()


def screen(ch):
    seeds64 = list(seeds(ch))
    scores = [float(fixed(ch, angle)[0]) for angle in seeds64]
    order = sorted(range(64), key=lambda k: (-scores[k], k))
    return scores, [(k, seeds64[k]) for k in order[:3]]


def freeze(fields, tag):
    scores, starts = screen(fields.ch)
    attempts = [dict(mask=k, **run(fields, x, scores[k], BUDGET)) for k, x in starts]
    first = max(attempts, key=lambda z: z['best'])
    # Reproduce the old diagnostic budget too. Extra captures are accounted
    # for separately. These checks take place after all three optimizations.
    diff, changed = finite_difference(fields.ch, starts[0][1])
    original_trial = record(first)
    v = fixed(fields.ch, np.asarray(original_trial['angles']).ravel())[0]
    need(abs(v - first['best']) <= 1.e-8, 'selected nominal trial')
    return dict(id=tag, scores=scores, winner=first['mask'], runs=attempts,
                derivative=float(diff), switched=bool(changed))


def pending(item):
    for h in item['runs']:
        for kind, x in commands(h):
            if not passes(x):
                yield h['mask'], kind, x


def extend(fields, item):
    more = []
    for mask, kind, x in pending(item):
        t = np.asarray(x['angles']).ravel()
        checked = capture(fields, t)
        need(abs(x['beta'] - checked['beta']) < 1.e-8 and
             maxabs(np.asarray(checked['coeff']) - x['coeff']) < 1.e-6 and
             abs(checked['grad'] - x['grad']) < 1.e-8,
             'frozen seed must be repriced before its continuation')
        more.append(dict(mask=mask, seed=kind, **run(fields, t, checked['beta'], LONG)))
    return dict(id=item['id'], runs=more)


def encode(value):
    return json.dumps(value, allow_nan=False, separators=(',', ':')) + '\n'


def filename(part, offset):
    need(part in ('freeze', 'extra') and offset % GROUP == 0, 'file index')
    return part + '-' + CASES[offset] + '.json'


def groups(start, stop):
    need(0 <= start < stop <= len(CASES) and start % GROUP == stop % GROUP == 0,
         'choose a range in multiples of eight')
    return range(start, stop, GROUP)


def read(folder, part, offset):
    rows = json.loads((folder / filename(part, offset)).read_bytes())
    need(tuple(x['id'] for x in rows) == CASES[offset:offset+GROUP], 'ordered cases')
    return rows


def solve(folder, part, start=0, stop=120):
    cfg, _, _ = source(False)
    for offset in groups(start, stop):
        if part == 'freeze':
            rows = [freeze(channel(cfg[tag]), tag) for tag in CASES[offset:offset+GROUP]]
        else:
            rows = [extend(channel(cfg[x['id']]), x) for x in read(folder, 'freeze', offset)]
        yield filename(part, offset), rows


def cost(part, rows):
    runs = [h for x in rows for h in x['runs']]
    saved = [q for h in runs for _, q in commands(h)]
    counts = dict(cases=len(rows), runs=len(runs), controls=len(saved),
                  code0=sum(h['status'] == 0 for h in runs),
                  code1=sum(h['status'] == 1 for h in runs),
                  other=sum(h['status'] not in (0, 1) for h in runs),
                  passed=sum(passes(h['returned']) for h in runs),
                  pending=sum(not passes(x) for x in saved),
                  irregular=sum(not x['regular'] for x in saved),
                  iterations=sum(h['iterations'] for h in runs),
                  calls=sum(h['calls'] for h in runs), captures=len(saved),
                  overhead=(68 * len(rows) if part == 'freeze' else len(runs)),
                  max_gradient=max((x['grad'] for x in saved), default=0.),
                  max_error=max((x['gradient_error'] for x in saved), default=0.))
    counts['all_calls'] = counts['calls'] + counts['overhead'] + counts['captures']
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('part', choices=('freeze', 'extra'))
    parser.add_argument('--out', type=Path, required=True, help='same new folder for both phases')
    parser.add_argument('--start', type=int, default=0, help='inclusive multiple of 8')
    parser.add_argument('--stop', type=int, default=120, help='exclusive multiple of 8')
    a = parser.parse_args()
    need(a.out.resolve() != HERE, 'use a different output folder')
    a.out.mkdir(exist_ok=True, parents=True)
    for i in groups(a.start, a.stop):
        need(not (a.out / filename(a.part, i)).exists(), 'refusing to replace a prior run')
    for path, packet in solve(a.out, a.part, a.start, a.stop):
        with (a.out / path).open('x', encoding='utf-8', newline='') as f:
            f.write(encode(packet))
        print(path, cost(a.part, packet), flush=True)


if __name__ == '__main__':
    main()
