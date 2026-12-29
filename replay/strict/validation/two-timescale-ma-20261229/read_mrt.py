"""Numerical readings of visible strokes, with no interpolation over occlusion."""
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent


def measure(pixels):
    assert pixels.shape == (525, 675, 3)
    # Coordinates are zero-based pixel centers on the retained 675 x 525 render.
    # Skip the steep initial overlap and the frame. Above y=163 the legend is absent.
    # Dashed low-kappa strokes are below the entire legend.
    out = {}
    for rgb, prefix in [((219, 107, 0), 'actual_ergodic'), ((144, 151, 158), 'surrogate')]:
        mask = np.all(pixels == rgb, axis=-1)
        for k in (6, 100):
            rows = []
            for x in range(86, 657):
                lo, hi = (285, 408) if k == 6 else (16, 210 if x < 193 else 162)
                yr = np.where(mask[lo:hi, x])[0] + lo
                if not len(yr) or np.ptp(yr) > 7 or np.any(np.diff(yr) > 1):
                    continue
                rows.append([x, int(yr[0]), int(yr[-1])])
            out[prefix+'_kappa'+str(k)] = rows
    return out


def coordinate(data):
    x, top, bottom = np.asarray(data).T
    return 1 + (x-60.5)*599/597, 8 + (473-(top+bottom)/2)*12/462


def analysis(visible):
    values = []
    for key, data in visible.items():
        x, y = coordinate(data)
        assert len(x) >= 50 and (np.diff(x) > 0).all() and (y > 8).all() and (y < 20).all()
        k = int(key.split('kappa')[-1])
        raw = json.loads((ROOT/'fig03'/f'kappa-{k}.json').read_text('utf8'))
        for lane in ('python', 'matlab'):
            curve = np.asarray(raw[lane][key])
            for shift in (0, 1):
                gap = np.interp(x, np.arange(len(curve)) + shift, curve) - y
                values.append(dict(key=key, lane=lane, shift=shift, columns=len(x),
                    mean_abs=float(abs(gap).mean()), maximum_abs=float(abs(gap).max()),
                    rms=float(np.sqrt(np.mean(gap**2))), mean_signed=float(gap.mean())))
    return values


def check():
    q = json.loads((ROOT/'fig03'/'readings.json').read_text('utf8'))
    rows = analysis(q['strokes'])
    assert len(rows) == len(q['comparison']) == 16
    for a, b in zip(rows, q['comparison']):
        for key, v in a.items():
            assert v == b[key] if isinstance(v, str) else abs(v - b[key]) < 1e-10
    return rows


if __name__ == '__main__':
    for row in check():
        print(row)

