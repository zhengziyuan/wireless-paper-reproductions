"""Reconstruct stored states and check power, GT interference and price bounds."""
from pathlib import Path
from collections import Counter
import json
import numpy as np

from geometry import Setup, need, links
from moments import Channel, norm2, square
from sweep import cases, mapping

HERE = Path(__file__).resolve().parent


def decode(r, channels, method):
    row = r['methods'][method]
    ch = channels[method.endswith('NoRIS')]
    phi = row.get('angles')
    if method.endswith('PA'):
        phi = r['methods']['AP-AO']['angles']
    if method.endswith('Route'):
        phi = r['methods']['AP-Route']['angles']
    phase = ch.default if phi is None else np.exp(1j*np.array(phi))
    x = ch.moments(phase)
    t = np.asarray(row['t'])
    rho = np.asarray(row['rho'])
    coeff = np.asarray(row['coeff'])
    need(t.shape == (ch.u,) and rho.shape == (ch.j+1,) and coeff.shape == (ch.j, ch.u),
         'saved point dimensions')
    need(min(t) >= 0 and abs(t.sum()-1.) < 1.e-9 and min(rho) >= 0 and abs(rho.sum()-1.) < 1.e-9
         and coeff.min() >= 0., 'price and allocation domains')
    return x, t/x.offset, rho, coeff


def independent(x, lam, rho, coeff, method):
    """Dense Gram-matrix contraction and conditional fourth moment."""
    ch, cfg, h = x.ch, x.ch.cfg, x.h
    ap = method.startswith('AP')
    tts = 'TTS' in method
    signal = np.zeros(ch.u)
    total = x.offset.copy()
    power = np.zeros(ch.j)
    leakage = 0.
    upper = 0.
    vectors = np.empty_like(h)
    for j in range(ch.j):
        Q = []
        diag4 = []
        for u in range(ch.u):
            U = ch.a[j, u, :, None]*ch.b[j, u, None, :]
            v = h[j, u]
            B = ch.rv * U @ U.conj().T
            f = ch.dv[j, u] + ch.av[j, u]*(norm2(ch.r[u])+ch.m*ch.rv)
            Q.append(np.outer(v, v.conj()) + B + f*np.eye(ch.n))
            if tts:
                q = np.vdot(v, v).real + np.trace(B).real
                q2 = (q*q + np.vdot(B, B).real + 2*np.vdot(v, B@v).real)
                w = U @ (ch.r[u]*x.phase[u])
                qf = q*f + ch.av[j, u]*ch.rv*(np.trace(B).real + 2*np.vdot(w, v).real)
                f2 = f*f + ch.av[j, u]**2 * ch.rv * (ch.m*ch.rv + 2*norm2(ch.r[u]))
                diag4.append(q2 + 2*(ch.n+1)*qf + ch.n*(ch.n+1)*f2)
        Q = np.asarray(Q)
        R = (np.einsum('u,uik->ik', lam, Q) + rho[0]*ch.psi[j]/cfg.limit
             + rho[1+j]*np.eye(ch.n)/cfg.power)
        if ap:
            v = np.linalg.solve(R, h[j].T).T
            v /= np.linalg.norm(v, axis=1)[:, None]
            vectors[j] = v*np.sqrt(coeff[j])[:, None]
        else:
            v = h[j]
            vectors[j] = v*np.sqrt(coeff[j])[:, None]
        for u, beam in enumerate(v):
            cov = Q[u] if tts else np.outer(beam, beam.conj())
            tx = np.trace(cov).real
            gt = np.vdot(cov, ch.psi[j]).real
            s = tx**2 if tts else abs(np.vdot(beam, h[j, u]))**2
            A = np.einsum('uik,ki->u', Q, cov).real
            if tts:
                A[u] = diag4[u]
            price = lam@A + rho[0]*gt/cfg.limit + rho[1+j]*tx/cfg.power
            upper = max(upper, lam[u]*s/price)
            signal[u] += coeff[j, u]*s
            total += coeff[j, u]*A
            power[j] += coeff[j, u]*tx
            leakage += coeff[j, u]*gt
    need(np.all(total > signal) and 0 < upper < 1., 'finite SINR')
    return signal/(total-signal), upper/(1-upper), power, leakage, vectors


def replay(r, make=Setup):
    cfg = make(**r['settings'])
    raw = links(cfg)
    channels = [Channel(cfg, flag, raw) for flag in (False, True)]
    checks = []
    for method, row in r['methods'].items():
        x, t, w, coeff = decode(r, channels, method)
        a, b, p, z, _ = independent(x, t, w, coeff, method)
        e = float(max(np.max(abs(a-row['sinr'])), abs(float(a.min())-row['value']),
                      abs(b-row['upper']), np.max(abs(p-row['power'])), abs(z-row['gt'])))
        need(e < 1.e-6, f'{method} replay residual {e}')
        rel = (b-a.min())/max(1., b)
        need(abs(rel-row['gap']) < 1.e-7, 'stored price gap')
        need(row['certified'] == (-1.e-9 <= row['gap'] <= 2.e-7), 'price status')
        need(a.min() > 0 and b >= a.min()-1.e-8 and z <= cfg.limit+1.e-8 and
             p.max() <= cfg.power+1.e-7, 'status or feasibility')
        ctrl = row.get('control', {})
        if 'winner' in ctrl:
            t = ctrl['trials']
            need([v['seed'] for v in t] == list(range(r['attempts'])), 'all starts')
            win = max(t, key=lambda v: (v['ok'], v['value']))
            need(win['seed'] == ctrl['winner'] and abs(win['value']-row['value']) < 1.e-8,
                 'multi-start selection')
        checks.append((method, e, (b-a.min())/max(1., b)))
    return checks


def iter_bank(lane='base', root=HERE):
    root = root/'results'/lane
    for f in sorted(root.glob('batch-*.json')):
        yield from json.loads(f.read_bytes())


def check_bank(lane='base', root=HERE):
    run = list(iter_bank(lane, root))
    grid = cases()
    need([r['id'] for r in run] == list(range(len(grid))), 'complete disjoint settings')
    checks = []
    for r, cfg in zip(run, grid):
        expected = {'AP-NoRIS', 'MR-TTS-NoRIS', 'AP-AO', 'AP-Joint', 'MR-TTS-PA',
                    'MR-TTS-TS', 'MR-TTS-Joint'}
        if not cfg.single:
            expected.update(('MR-S-NoRIS', 'MR-S-PA', 'MR-S-TS', 'MR-S-Joint',
                             'MR-S-Route', 'MR-TTS-Route', 'AP-Route'))
        need(set(r['methods']) == expected, 'complete methods')
        need(r['settings'] == dict(cfg.fields(), signed=lane == 'signed'), 'channel fields')
        checks.extend(replay(r))
    observed = Counter(g for g, k, key, idx, name in mapping() if name in run[idx]['methods'])
    need(sum(observed.values()) == 1128, 'figure observations')
    return dict(verified=len(checks), figures=sum(observed.values()),
                max_endpoint_delta=float(max(e[1] for e in checks)),
                max_relative_bound=float(max(e[2] for e in checks)))


if __name__ == '__main__':
    for lane in ('base', 'signed'):
        print(lane, check_bank(lane))
