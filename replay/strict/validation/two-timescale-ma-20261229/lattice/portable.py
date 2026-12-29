"""Portable frozen primitives, objective comparisons and physical receiver checks."""
from functools import lru_cache
import hashlib
import json
import math
import numpy as np
from ranking import MODES, PAIRS, need, graph, operands, product, certify


def compress(sources):
    """Keep positive ordered pairs only after an exact conjugacy check."""
    w = sources['MRT']['waves']
    need(np.array_equal(w[[0,1,3]].conj(), w[[2,4,5]]), 'pair conjugates')
    z = sources['ZF']['waves']
    g = sources['ZF']['grid']
    need(np.array_equal(sources['MRT']['grid'], g), 'grid')
    need(np.array_equal(sources['MRT']['beta'], sources['ZF']['beta']), 'gain')
    d = sources['MRT']['D']
    axis = g[:d, 1]
    need(np.array_equal(g, [[x,y] for x in axis for y in axis]), 'axis order')
    waves = np.column_stack((w[[0,1,3]].T,z))
    return [axis.tolist(), list(sources['MRT']['beta']), list(sources['ZF']['scale']),
            np.stack((waves.real, waves.imag), axis=-1).reshape(d*d, 12).tolist()]


@lru_cache(maxsize=16)
def compatibility(axis):
    return graph(np.array([[x,y] for x in axis for y in axis]))


def decode(floats, mode):
    axis, beta, scale, pair = floats
    d = len(axis)
    need(mode in MODES and 3 <= d <= 9 and len(beta) == len(scale) == 3, 'frozen size')
    need(np.max(abs(np.asarray(axis)-np.linspace(-1.6,1.6,d))) < 2e-15, 'frozen axis')
    need(0 < min(beta) and np.max(abs(np.asarray(scale)-math.sqrt(100/101))) < 1e-15, 'frozen gain')
    x = np.asarray(pair)
    need(x.shape == (d*d, 12) and np.isfinite(x).all(), 'packed shape')
    y = x[:,0::2]+1j*x[:,1::2]
    need(abs(abs(y)-1).max() < 1e-14, 'unit modulus')
    a, b, c = y[:,:3].T
    waves = np.stack([a,b,a.conj(),c,b.conj(),c.conj()]) if mode == 'MRT' else y[:,3:]
    grid = np.array([[x,y] for x in axis for y in axis])
    u = dict(D=d, grid=grid, beta=beta, scale=scale, mode=mode, waves=waves)
    return operands(u, compatibility(tuple(axis)))


def record_digest(ratio):
    data = [str(ratio.numerator), str(ratio.denominator)]
    return hashlib.sha256(json.dumps(data, separators=(',',':')).encode()).hexdigest()


def audit(floats, saved, other=None, full=False):
    """Compare two index sets using one implementation's exact operands."""
    out = {}
    for mode in MODES:
        s = saved[mode]
        ix = s['winner']
        o = decode(floats, mode)
        need(np.array_equal(o['grid'][ix], s['physical_x']), 'geometry identity')
        target = product(o, ix, mode)
        need(record_digest(target) == s['product_sha256'], 'exact product identity')
        need(abs(math.log2(float(target))-s['statistical']) < 1e-12, 'display logarithm')
        comp = {}
        if other is not None:
            second = product(o, other[mode]['winner'], mode)
            need(second <= target, 'other choice beats the reported maximum')
            comp = dict(equal=second == target, gap=math.log1p(float((target-second)/second))/math.log(2))
        if full:
            a = certify(o, mode, None if s.get('fresh_grid') else ix)
            need(ix == a['winner'], 'canonical winner')
            need(a['product_sha256']==s['product_sha256'] and s['feasible']==a['feasible'], 'certificate')
            for key in ('upper_sha256','exact','ties','integer_threshold'):
                need(key not in s or s[key] == a[key], 'integer bound record')
            comp.update({k:a[k] for k in ('exact','ties','upper_sha256','integer_threshold')})
        out[mode] = comp
    return out
