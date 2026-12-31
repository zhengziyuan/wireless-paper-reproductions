"""Numerical settings and figure identities. No ordinate is a solver input."""
from dataclasses import replace

from geometry import Setup, need


METHODS = ('AP-NoRIS', 'MR-S-NoRIS', 'MR-TTS-NoRIS', 'AP-AO',
           'MR-S-PA', 'MR-TTS-PA', 'MR-S-TS', 'MR-TTS-TS')
POWER = ('AP-NoRIS', 'MR-S-NoRIS', 'MR-TTS-NoRIS')
TIMED = tuple(x for x in METHODS if x not in POWER[1:])


def panels():
    for g, db in [(2, 20), (3, 0)]:
        for k in range(11 if g == 2 else 13):
            yield g, k, Setup(leo_db=db, ground_db=db, power=2**(k/2))
    for g, db in [(4, 20), (5, 0)]:
        for k in range(12):
            yield g, k, Setup(leo_db=db, limit=(k+1)/100)
    for g, db in [(6, 20), (7, 0)]:
        for k in range(9):
            yield g, k, Setup(leo_db=db, cells=5*(k+1))
    for g, db in [(8, 0), (9, 10), (10, 20)]:
        for k in range(15):
            yield g, k, Setup(leo_db=db, ground_db=-12+3*k)
    for db in (0, 20):
        for offset in (0, 1.25, 2.5):
            for k in range(12):
                yield 11, k, Setup(leo_db=db, single=offset, limit=(k+1)/100,
                                   power=(150 if offset else 50))


def cases():
    return list(dict.fromkeys(cfg for _, _, cfg in panels()))


def timings():
    a = Setup(leo_db=10, ground_db=9)
    return a, replace(a, cells=15), replace(a, single=1.25, power=150.)


def name(g, cfg, method):
    if g < 11:
        return method
    need(method in ('AP-AO', 'MR-TTS-TS'), 'architecture series')
    a = 'S' if cfg.single else 'M'
    if g == 11:
        label = 'AP' if method == 'AP-AO' else 'MR_TTS_TS'
        tail = f'_offset{cfg.single:g}' if cfg.single else ''
        return f'{a}_{label}_kL{cfg.leo_db:g}{tail}'
    need(g == 12 and cfg.single in (0., 1.25), 'rate series')
    return f"{a}-{'AP' if method == 'AP-AO' else 'MR'},{cfg.leo_db:g}dB"


def mapping():
    ids = {x: i for i, x in enumerate(cases())}
    for g, k, cfg in panels():
        if g < 11:
            for method in METHODS:
                yield g, k, method, ids[cfg], method
            continue
        for method in ('AP-AO', 'MR-TTS-TS'):
            yield 11, k, name(11, cfg, method), ids[cfg], method
            if cfg.single in (0., 1.25):
                yield 12, k, name(12, cfg, method), ids[cfg], method
