"""Dense finite-distance MR powers in a one-user lifted coordinate system."""
from pathlib import Path
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
FINISH = HERE.parent
POOL = FINISH.parent
sys.path.insert(0, str(POOL))
from transfer import AP, STAT, FAST, bank, channels, load
from quadratic import edge, require, sym

ALPHA = 1.-1.e-7


def source(witness=True):
    """Only the physical settings and matched-direction feasible endpoints."""
    cfgs = bank()
    data = {}
    if witness:
        data = load(POOL)
        seen = set()
        for file in sorted((FINISH/'states').glob('angles-*.json')):
            for item in json.loads(file.read_bytes()):
                method = item['method']
                if method != AP:
                    key = item['case']
                    require((key, method) not in seen, 'duplicate update')
                    seen.add((key, method))
                    data[key]['methods'][method] = item['methods'][method]
    labels = [(key, m) for key, cfg in cfgs.items()
              for m in ([FAST] if cfg.single else [FAST, STAT])]
    require(len(labels) == 336, 'physical grid')
    return cfgs, data, labels


def sandwich(h, c):
    return sym(h.conj().T @ c @ h)


def covtrace(a, b):
    return float(np.vdot(a, b).real)


def vector(h):
    return np.outer(h, h.conj())


class Term:
    """One satellite j, one intended user k, six normalized user costs."""
    def __init__(self, state, j, k):
        self.j, self.k = j, k
        ch = state.ch
        self.ch = ch
        fast = state.fast
        sig = int(fast)
        n = ch.n
        H = state.all_h[j]
        C = ch.cov[j]
        h = H[k]
        self.h = h
        e = state.e
        self.q = sym(h.conj().T @ h)+sig*ch.trc[j, k]*e
        high = edge(self.q)[0]
        low = -edge(-self.q)[0]
        require(high > low > 0., 'positive beam norm')
        self.span = (low, high)
        v = sandwich(h, C[k])
        if fast:
            path = h.copy()
            path[:, 0] = 0.
            corr = ch.trb[j, k]*e+2.*sym(h.conj().T @ path)
            v = 2.*v+2.*(n+1)*ch.av[j, k]*ch.rv*corr
            v += (covtrace(C[k], C[k])+n*(n+1)*ch.var_noise[j, k])*e
        self.variance = v


class Setting:
    """Lower witness by direct evaluation. The bound uses no lower value."""
    def __init__(self, cfg, method):
        require(method in (STAT, FAST), method)
        self.ch = ch = channels(cfg)[0]
        self.fast = fast = method == FAST
        self.method = method
        self.e = np.diag([1.]+[0.]*ch.m)
        scaling = np.sqrt(ch.m)
        self.all_h = np.concatenate((ch.d[..., None], scaling*ch.J), axis=-1)
        self.geo = np.stack([vector(np.r_[ch.gd[k], scaling*ch.g[k]].conj())+
                             (1.+ch.gv[k])*self.e for k in range(ch.u)])
        self.eta = 1.+ch.gv+np.maximum(0., abs(ch.gd)-abs(ch.g).sum(axis=1))**2
        self.terms = [Term(self, j, k) for j in range(ch.j) for k in range(ch.u)]

    def witness(self, rec):
        """Feasible floor evaluated separately, never a solver initialization."""
        ch, cfg = self.ch, self.ch.cfg
        z = np.exp(1j*np.asarray(rec['angles']))
        mr = ch.moments(z).mr(self.fast)
        d = np.asarray(rec['coeff'])
        s, den, p, gt = mr.metrics(d)
        g = s/den
        require(np.max(abs(g-rec['sinr'])) < 1.e-8 and max(p) <= cfg.power+1.e-8
                and gt <= cfg.limit+1.e-9 and d.min() >= 0., 'replay choice')
        s1, d1, p1, gt1 = mr.metrics(ALPHA*d)
        mW, mGT = float(cfg.power-max(p1)), float(cfg.limit-gt1)
        low = float(min(s1/d1))
        require(min(mW, mGT) > 0. and low > 0., 'strict lower witness')
        return dict(nominal=float(min(g)), lower=low, watts=mW, gt=mGT)
