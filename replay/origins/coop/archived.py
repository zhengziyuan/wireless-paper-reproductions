"""Read a numeric variable from a trusted local workspace. Never runs a MATLAB script."""
import io
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat, whosmat

from geometry import Setup, links, need
from moments import Channel, norm2, square, inner


NAMES = ('W', 'phi', 'p_w_S', 'p_w_TTS', 'p_w_mr', 'p_w_mr_TTS')


def numeric(raw, names):
    allowed = {'double', 'single', 'uint8', 'uint16', 'int8', 'int16', 'int32', 'uint32'}
    rows = [k for k, shape, t in whosmat(io.BytesIO(raw)) if k in names and t in allowed]
    need(set(rows) == set(names) and len(rows) == len(names), 'expected numerical matrices')
    z = loadmat(io.BytesIO(raw), variable_names=rows)
    return {k: z[k].astype(complex if np.iscomplexobj(z[k]) else float) for k in rows}


def arrays(raw):
    s = numeric(raw[0], ['INIT_record'])['INIT_record']
    p, q = [numeric(x, ['plot_record'])['plot_record'] for x in raw[1:]]
    need(s.shape == (1, 48) and p.shape == q.shape == (18, 20, 5), 'historical shapes')
    out = []
    for z in (p, q):
        need(not np.any(z[:, 12:]), 'reserved axis columns')
        out.append(z[:, :12].transpose(2, 0, 1).tolist())
    return dict(initial=s.reshape(4, 12).tolist(), history=out)


def track(data, reference):
    """Expose the candidate blocks separately from the published comparison."""
    m = np.asarray(data['initial'])
    need(np.max(abs(m - m[0])) < 1e-10, 'same initialization for all ground factors')
    p, q = np.asarray(data['history'])
    need(p.shape == q.shape == (5, 18, 12), 'record dimensions')
    need(np.isfinite([p, q]).all(), 'finite coordinates')
    section = {k: np.array([z['reading'] for z in reference
                            if z['figure'] == 4 and z['method'] == k])
               for k in ('AP-NoRIS', 'AP-AO', 'MR-S-PA', 'MR-TTS-PA')}
    out = {'initial': {}, 'blocks': [], 'shared': []}
    old = m[0] - section['AP-NoRIS']
    out['initial'] = dict(values=m[0].tolist(), errors=old.tolist())
    for label, a, factors in [('A', p, [-10, 0, 10, 20]), ('B', q, [0, 10, 20])]:
        need(not np.any(a[len(factors):]), 'reserved slices')
        for i, candidate in enumerate(factors):
            r = a[i]
            b = dict(archive=label, index=i+1, hypothetical_ground_db=candidate,
                     filled_by_row=np.count_nonzero(r, axis=1).tolist(), comparisons=[])
            for n, method in enumerate(('AP-AO', 'MR-S-PA', 'MR-TTS-PA')):
                block = r[3*n:3*n+3]
                need(block.min() > 0, 'first nine rows filled')
                b['comparisons'].append(dict(method=method, mean=block.mean(axis=0).tolist(),
                    spread=np.ptp(block, axis=0).tolist(),
                    max_abs_by_row=np.max(abs(block-section[method]), axis=1).tolist(),
                    errors=(block.mean(axis=0)-section[method]).tolist()))
            out['blocks'].append(b)
    for i in range(3):
        delta = abs(p[i+1, [0, 3, 6]] - q[i, :9].reshape(3, 3, 12).mean(axis=1))
        out['shared'].append(dict(A=i+2, B=i+1, delta=delta.tolist()))
    return out


def measurements(raw):
    x = {}
    for key in NAMES:
        var = 'p_w' if key.startswith('p_w') else key
        x[key] = numeric(raw[key], [var])[var]
    ch = Channel(Setup(ground_db=0))
    base = Channel(ch.cfg, direct_only=True)
    W = x['W'].transpose(1, 2, 0)
    p = x['phi'].T
    need(W.shape == (3, 6, 16) and p.shape == (6, 25), 'workspace layout')
    no = base.moments(base.default)
    yes = ch.moments(p)
    d = dict(phase_error=float(np.max(abs(abs(p)-1))), rows=[])
    for key in ('W', 'p_w_S', 'p_w_TTS', 'p_w_mr', 'p_w_mr_TTS'):
        y = no if key.startswith('p_w_mr') or key == 'W' else yes
        if key == 'W':
            vals = no.active(W)
        else:
            vals = y.mr('TTS' in key).metrics(x[key])
        s, den, power, leakage = vals
        d['rows'].append(dict(array=key, sinr=(s/den).tolist(),
                              power=power.tolist(), gt=float(leakage)))
    return d


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    args = parser.parse_args()
    folder = args.directory
    paths = ['init_record0119', 'plot_record0119', 'plot_record0120']
    table = arrays([(folder/(k+'.mat')).read_bytes() for k in paths])
    obs = measurements({k: (folder/(k+'.mat')).read_bytes() for k in NAMES})
    print(json.dumps(dict(data=table, states=obs), allow_nan=False))
