"""Diversity control for the two equatorial terminals."""
import numpy as np

from angles import adaptive
from geometry import Setup, USERS, need
from moments import Channel, inner
from power import Problem, TOL, solve
from experiment import pack


def associations(ch):
    """The two edge satellites are equidistant from each equatorial terminal."""
    need(ch.j == 3 and ch.u == 6, 'MSC layout')
    for first in (0, 2):
        for second in (0, 2):
            pick = [0, 0, first, second, 2, 2]
            u = np.arange(6)
            z = inner(ch.d[pick, u], ch.a[pick, u])
            yield [1+first, 1+second], np.exp(-1j*np.angle(z[:, None]*ch.cascade[pick, u]))


def diversify(row):
    ch = Channel(Setup(**row['settings']))
    rows = []
    best = None
    for pair, seed in associations(ch):
        warm = solve(Problem(ch.moments(seed)))
        ans, phase, meta = adaptive(ch, warm, seed)
        good = bool(warm['certified'] and meta['converged'] and meta['failed'] == 0
                    and meta['max_power_gap'] <= TOL)
        rows.append(dict(pair=pair, start=warm['value'], final=ans['value'], gap=meta['max_power_gap'],
                         residual=meta['residual'], outer=meta['outer'], steps=meta['steps'], ok=good))
        if best is None or (good, ans['value']) > (best[0], best[1]['value']):
            best = good, ans, phase, pair
    _, solution, phase, pair = best
    methods = {}
    prev = row['methods']['AP-Joint']
    if best[0] and solution['value'] > prev['value']:
        methods['AP-Route'] = pack('AP-Route', solution, phase, None)
        winner = pair
    else:
        methods['AP-Route'] = prev
        phase = np.exp(1j*np.array(prev['angles']))
        winner = [0, 0]
    s = ch.moments(phase)
    for tts, key in [(False, 'MR-S-Route'), (True, 'MR-TTS-Route')]:
        z = solve(Problem(s, s.mr(tts)))
        methods[key] = pack(key, z, None, None)
    return dict(id=row['id'], settings=row['settings'], starts=rows, route=winner, methods=methods)
