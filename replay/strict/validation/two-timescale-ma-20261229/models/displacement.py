"""Figure 18. Apply the original post-design error with a denser reporting grid."""
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
if __name__ == '__main__':
    sys.path.insert(0, str(HERE.parent))
from physics import generated, scenario, channel, mobile
from regimes import decode, verify_new, check

LEVELS = tuple(i/1000 for i in range(51))
MODES = ('MRT', 'ZF')


def nominal(bank, n, g):
    """20 dB is 100 on the linear scale. Store one design per branch."""
    check(n in (4, 6) and 0 <= g < 100, 'unknown design')
    f = 8 if n == 4 else 7
    root = Path(bank)/f'fig{f:02d}'
    row = json.loads((root/f'block-{16 + g//50}.json').read_bytes())[g % 50]
    i, mu, _, _, checks, coords = decode(row)
    check(i == 800+g and checks is not None, 'nominal experiment')
    verify_new(checks, coords, n)
    return np.asarray(coords), mu[:, :2]


def offsets(n, g):
    """Redraw from exactly the same post-channel RNG state at every amplitude."""
    check(n in (4, 6) and 0 <= g < 100, 'index')
    *_, rng = generated(n, n-1, g)
    state = rng.bit_generator.state
    values = []
    for a in LEVELS:
        rng.bit_generator.state = state
        values.append(rng.uniform(-a, a, (n, 2)))
    return np.stack(values)


def mechanical(coords, err):
    n = coords.shape[2]
    check(coords.shape == (2, 2, n, 2) and err.shape == (51, n, 2), 'dimensions')
    check((np.max(abs(err), axis=(1, 2)) <= LEVELS).all(), 'error amplitude')
    x = coords[None, ...] + err[:, None, None, :, :]
    sep = np.linalg.norm(x[..., :, None, :]-x[..., None, :, :], axis=-1)
    sep[..., np.arange(n), np.arange(n)] = np.inf
    margin = np.min(sep, axis=(-1, -2)) - .5
    room = np.min(np.array([2., n/2]) - abs(x), axis=(-1, -2))
    check(margin[0].min() >= -1e-6 and room[0].min() >= -1e-6, 'nominal position')
    return x, margin, room


def evaluate(n, g, coords, err, levels=None):
    """On the realized array, build the two beamformers using instantaneous CSI."""
    realized, margin, room = mechanical(coords, err)
    scene = scenario(n, n-1, g, 100.)
    if levels is None:
        levels = range(len(LEVELS))
    rates = np.zeros((len(levels), 2, 2, 1000))
    power, leakage = 0., 0.
    for a, k in enumerate(levels):
        for lane in range(2):
            for m, mode in enumerate(MODES):
                h = channel(realized[k, lane, m], scene)
                r, p, leak = mobile(h, 1., mode)
                check(r.shape == (1000,) and np.isfinite(r).all() and r.min() > 0, 'rate')
                power = max(power, float(abs(p-1).max()))
                if mode == 'ZF':
                    leakage = max(leakage, float(leak.max()))
                rates[a, lane, m] = r
    check(power < 1e-8 and leakage < 1e-9, 'power or ZF')
    return rates, power, leakage, margin, room


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('N', type=int, choices=(4, 6))
    ap.add_argument('geometry', type=int, choices=range(100), metavar='geometry')
    a = ap.parse_args()
    coords, base = nominal(HERE.parent, a.N, a.geometry)
    r, p, l, d, b = evaluate(a.N, a.geometry, coords, offsets(a.N, a.geometry))
    check(abs(r[0].mean(axis=-1)-base).max() < 1e-8, 'nominal rate')
    print(json.dumps(dict(levels=LEVELS, means=r.mean(axis=-1).tolist(),
                          power_error=p, zf_leakage=l, spacing_margin=d.tolist(), box_margin=b.tolist())))
