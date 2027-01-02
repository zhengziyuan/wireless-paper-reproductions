"""Targeted geometry, moment, Gram and corrupted-witness tests."""
from copy import deepcopy
import json

from exact_mr import (I, S, Q, HERE, M, USERS, ONE, ZERO, TRI, Column, Setting, links,
                      command, energy, conjugate_product, mul, linear, feasible, require)
from matrix_bound import Ledger, positive
from verify_mr import read, fields
from relax_mr import ceiling, certified_modes


def equal(a, b):
    require(max(a.lo, b.lo) <= min(a.hi, b.hi), 'different moment formulas')
    require(max(a.hi-a.lo, b.hi-b.lo)*10**24 < S, 'wide moment enclosure')


def rejects(fn, *a):
    try:
        fn(*a)
    except ValueError:
        return 1
    raise RuntimeError('bad witness accepted')


def value(h, x):
    """Real quadratic form evaluated using the stored lower triangle."""
    result = ZERO
    for z, (i, j) in zip(h, TRI, strict=True):
        w = mul(conjugate_product(x[i], x[j]), z)[0]
        result += w if i == j else 2*w
    return result


def direct(setting, control):
    count = 0
    for psi, users in links(setting):
        for k, t in enumerate(users):
            x = [(ONE, ZERO)]+[command(pair) for pair in control['commands'][k]]
            m = t.mean(Column(x))
            equal(value(t.q, x), m.norm2()+t.cov.trace)
            equal(value(t.variance, x), t.variance_at(m))
            for a in (psi, users[k-1].cov, users[k-1].projector, users[k-1].error):
                equal(value(a.lift(t), x), a.evaluate(m)+a.overlap(t.cov))
            count += 6
    return count


def tests():
    failures = 0
    for k in (0, 1, -Q, Q, Q//3, -Q//5):
        for s in (-1, 1):
            equal(energy(command([s, k])), ONE)
    for pair in ([0, 0], [-1, -Q-1], [1, Q+1], [True, 0], [1, True]):
        failures += rejects(command, pair)

    # Two-dimensional block with eigenvalues 3 +/- sqrt(5).
    h = [(3*ONE if i == j else ZERO, ZERO) for i, j in TRI]
    h[1] = (ONE, 2*ONE)
    require(positive(h) > 0, 'positive example')
    h[1] = (3*ONE, 4*ONE)
    failures += rejects(positive, h)
    h[1] = (I(-5*S, 5*S), ZERO)  # midpoint positive definite, interval not so
    failures += rejects(positive, h)
    failures += rejects(fields, [('key', 3), ('key', 4)])
    failures += rejects(Ledger([[1, 2, 3]]).finish)

    root = HERE/'witnesses'
    controls, prices = read(root, 'commands'), read(root, 'prices')
    multi = Setting(20, 1)
    single = Setting(20, 1, 2500, 4)
    signed = Setting(20, 1, 2500, 6)
    count = direct(multi, controls['M035'])+direct(signed, controls['S050'])
    low, _, _, _ = feasible(multi, controls['M035'])
    modes, book = certified_modes(single, read(root, 'S051'))
    high, _, _ = ceiling(modes, 1, prices['S051'])
    require(low > high and book.verified > 0, 'paired replay')
    for n in (-1, Q*10**9):
        fake = deepcopy(controls['M035'])
        fake['square'][0][0] = n
        failures += rejects(feasible, multi, fake)
    bad = deepcopy(prices['S051'])
    bad[0][0] = 0
    failures += rejects(ceiling, modes, 1, bad)
    failures += rejects(ceiling, modes, 1, prices['M035'])
    bad = read(root, 'S051')
    bad[0] = [0, 0, 0]  # would require the positive receive form to be nonpositive
    failures += rejects(certified_modes, single, bad)
    require(count == 144 and failures == 14, 'test count')
    return dict(moments=count, unit_circle=12, rejected=failures, controls=2, pair='M035/S051')


if __name__ == '__main__':
    results = tests()
    print(json.dumps(results, indent=2))
