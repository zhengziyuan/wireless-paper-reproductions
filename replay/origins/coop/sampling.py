"""Paired draws of every primitive Rician link. No samples enter the optimizer."""
import numpy as np

from geometry import Setup, links, need
from moments import Channel, norm2, square, inner, pairs
from replay import decode, independent

DRAWS = 1000
BLOCK = 50


def samples(ch, raw, count=DRAWS):
    j, u, n = ch.j, ch.u, ch.n
    m = ch.m
    rng = np.random.default_rng([3460068, 2026, j, n, m])
    need(count > 1, 'sample size')
    for off in range(0, count, BLOCK):
        q = min(count-off, BLOCK)
        def cn(*shape):
            x = rng.standard_normal((q, *shape, 2))
            return x.view(np.complex128)[..., 0]/np.sqrt(2.)
        d = ch.d + np.sqrt(ch.dv[..., None])*cn(j, u, n)
        t = ch.t + np.sqrt(ch.tv[:, None])*cn(j, n)
        r = ch.r + np.sqrt(ch.rv)*cn(u, m)
        direct = ch.gd + np.sqrt(raw['gain']['gn']/1001.)*cn(u)
        g = ch.gr + np.sqrt(raw['gain']['gr'][:, None]/1001.)*cn(u, m)
        a = cn(j, u, n, m)
        a *= np.sqrt(ch.av[..., None, None])
        a += ch.a[..., None]*ch.b[..., None, :]
        yield d, t, r, direct, g, a


def estimate(r, count=DRAWS, make=Setup):
    cfg = make(**r['settings'])
    raw = links(cfg)
    channels = [Channel(cfg, v, raw) for v in (False, True)]
    states = {}
    buf = {}
    for name in r['methods']:
        x, t, rho, coeff = decode(r, channels, name)
        ws = independent(x, t, rho, coeff, name)[-1]
        key = 'base' if name.endswith('NoRIS') else ('AP-AO' if name.endswith('PA') else name)
        if name.endswith('Route'):
            key = 'AP-Route'
        if 'TTS' in name:
            signal = np.sqrt(coeff)*x.mr(True).power
        else:
            signal = inner(x.h, ws)
        states[name] = (x, key, ws, coeff, signal)
        buf[name] = []
    for d, gt, ground, direct, geo, G in samples(channels[0], raw, count):
        cache = dict(base=(d, 1. + square(direct)))
        for name, (x, key, ws, coeff, _) in states.items():
            if key not in cache:
                v = x.phase*ground
                channel = d + np.einsum('bjuim,bum->bjui', G, v)
                interference = direct + np.einsum('bum,bum->bu', geo, v)
                cache[key] = (channel, 1. + square(interference))
            h, b = cache[key]
            beams = h*np.sqrt(coeff)[..., None] if 'TTS' in name else ws
            g = pairs(h, beams)
            z = g.diagonal(axis1=-2, axis2=-1)
            total = square(g).sum(axis=(1, 3)) + b
            leak = square(inner(gt[:, :, None, :], beams)).sum(axis=(1, 2))
            power = norm2(beams).sum(axis=-1)
            if power.ndim == 1:
                power = np.broadcast_to(power, (len(g), cfg.counts[0]))
            buf[name].append((z, total, leak, power))

    result = {}
    influence = {}
    for name, batches in buf.items():
        _, _, _, _, exact = states[name]
        z, total, leak, tx = [np.concatenate(a) for a in zip(*batches)]
        cross = norm2(z.mean(axis=0).T)
        unbiased = (count*cross - square(z).mean(axis=0).sum(axis=0))/(count-1)
        observed = unbiased/(total.mean(axis=0)-unbiased)
        need(np.isfinite(observed).all(), 'empirical denominator')
        gamma = np.array(r['methods'][name]['sinr'])
        s = square(exact).sum(axis=0)
        den = s/gamma
        h = 2*(z*exact.conj()).real.sum(axis=1)-s
        err = ((1.+gamma)*h-gamma*total)/den
        se = err.std(axis=0, ddof=1)/np.sqrt(count)
        influence[name] = err
        gt_se = leak.std(ddof=1)/np.sqrt(count)
        tx_se = tx.std(axis=0, ddof=1)/np.sqrt(count)
        result[name] = dict(sinr=observed.tolist(), se=se.tolist(),
                            gt=float(leak.mean()), gt_se=float(gt_se),
                            power=tx.mean(axis=0).tolist(), power_se=tx_se.tolist())
    for method in result:
        if method.endswith("NoRIS"):
            continue
        control = method.rsplit('-', 1)[0]+'-NoRIS'
        if control not in influence:
            # The separate aperture check retains only the two plotted methods.
            need(hasattr(cfg, 'antenna_rows'), 'matched direct reference')
            continue
        result[method]['paired_se'] = ((influence[method]-influence[control]).std(
            axis=0, ddof=1)/np.sqrt(count)).tolist()
    return result
