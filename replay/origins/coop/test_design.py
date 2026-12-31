"""Fast model, bound, finite-difference, data and tamper checks."""
import copy
import json
import itertools
from pathlib import Path
from types import SimpleNamespace
import unittest

import numpy as np

from geometry import Setup, links, geo_pattern
from sweep import cases, mapping
from moments import Channel, MR, norm2
from diagnostics import compare_gradients
from power import Problem, solve, TOL
from replay import HERE, replay, iter_bank, check_bank
from historical_terms import trace_tts


def fourth_quadrature():
    # Each discrete variable has the moments of a unit proper complex Gaussian
    # through bidegree (2,2). The five primitive variables are independent.
    levels = np.sqrt(2.)*np.array([0., 1., -1., 1j, -1j])
    weights = np.array([.5, .125, .125, .125, .125])
    q = np.array(list(itertools.product(range(5), repeat=5)))
    Z = levels[q]
    w = weights[q].prod(axis=1)
    d = np.array([.82+.03j, -.2-.4j])
    G = np.array([-.27+.4j, .61+.09j])
    r, phi = .65-.33j, np.exp(-.83j)
    dv, av, rv = .5, .27, .42
    h = (d + np.sqrt(dv)*Z[:, :2] +
         (G + np.sqrt(av)*Z[:, 2:4])*phi*(r+np.sqrt(rv)*Z[:, 4:5]))
    m = np.sum(w*norm2(h))
    var = np.sum(w*(norm2(h)-m)**2)
    f = dv+av*(rv+abs(r)**2)
    c = SimpleNamespace(n=2, u=1, a=G[None, None, :],
                        t=d[None, :], tv=np.array([.2]), rank=rv,
                        white=np.array([[f]]), trb=np.array([[rv*norm2(G)]]),
                        av=np.array([[av]]), rv=rv, var_noise=av*av*rv*(rv+2*abs(r)**2),
                        leak_const=0., trace_const=0.)
    c.trc = c.trb+2*f
    path = G[None, None, :]*phi*r
    model = MR(SimpleNamespace(ch=c, path=path, h=d+path), True)
    return float(model.power[0, 0]-m), float(model.intf[0, 0, 0]-var)


class DesignTests(unittest.TestCase):
    def test_dense_quadrature(self):
        self.assertLess(max(abs(x) for x in fourth_quadrature()), 1.e-11)

    def test_direct_limit(self):
        cfg = Setup(leo_db=0)
        c = Channel(cfg, True)
        s = c.moments(c.default)
        var = c.dv
        q = norm2(c.d)
        m = s.mr(True)
        u = np.arange(c.u)
        actual = m.intf[:, u, u]
        np.testing.assert_allclose(actual, 2*var*q + c.n*var**2, rtol=1.e-12)
        np.testing.assert_allclose(actual - trace_tts(s).intf[:, u, u], var*q, rtol=1.e-12)

    def test_angle_branch(self):
        a = links(Setup())
        b = links(Setup(signed=True))
        np.testing.assert_allclose(a['gain']['nn'], b['gain']['nn'])
        self.assertGreater(np.max(abs(a['d']-b['d'])), .1)
        self.assertEqual(geo_pattern(0.), 1.)

    def test_fixed_power(self):
        ch = Channel(Setup(leo_db=10))
        s = ch.moments(ch.default)
        for mr in (None, s.mr(False), s.mr(True)):
            v = solve(Problem(s, mr))
            self.assertTrue(v['certified'])
            self.assertLess(v['gap'], TOL)
            self.assertLessEqual(v['gt'], ch.cfg.limit+1.e-8)
            self.assertLessEqual(max(v['power']), ch.cfg.power+1.e-7)

    def test_price_support(self):
        # Any two normalized nonnegative price vectors bound an achieved
        # common SINR. The analytic adaptive directions must dominate
        # arbitrary directions on each satellite for those same prices.
        ch = Channel(Setup(leo_db=10))
        rng = np.random.default_rng(2209)
        state = ch.moments(np.exp(1j*rng.uniform(size=ch.default.shape)))
        p = Problem(state)
        z = solve(p)
        xi = z['value']/(1.+z['value'])
        for _ in range(4):
            t = rng.dirichlet(np.ones(ch.u))
            rho = rng.dirichlet(np.ones(1+ch.j))
            bound = p.matrix(t, rho).fractions(t, rho)[0].reshape(ch.j, ch.u)
            self.assertLessEqual(xi, bound.max()+1.e-10)
            for j in range(ch.j):
                m = state.h[j]
                Q = ch.cov[j] + m[:, :, None]*m[:, None, :].conj()
                v = rng.normal(size=(9, ch.n)) + 1j*rng.normal(size=(9, ch.n))
                a = np.einsum('ki,uij,kj->ku', v.conj(), Q, v).real
                gt = np.einsum('ki,ij,kj->k', v.conj(), ch.psi[j], v).real
                den = (a@(t/state.offset) + rho[0]*gt/ch.cfg.limit +
                       rho[1+j]*norm2(v)/ch.cfg.power)
                num = abs(v.conj()@m.T)**2*(t/state.offset)
                self.assertLessEqual(float(np.max(num/den[:, None]-bound[j])), 1.e-10)

    def test_direct_phase_invariance(self):
        ch = Channel(Setup(leo_db=0), True)
        a = ch.moments(ch.default)
        b = ch.moments(-1j*ch.default)
        np.testing.assert_array_equal(a.h, b.h)
        np.testing.assert_array_equal(a.offset, b.offset)
        np.testing.assert_array_equal(a.mr(True).intf, b.mr(True).intf)

    def test_phase_derivatives(self):
        for row in compare_gradients():
            self.assertLess(row['fixed'], 1.e-7)
            self.assertLess(row['envelope'], 2.e-4)

    def test_grid(self):
        self.assertEqual(len(cases()), 157)
        self.assertEqual(len({(g, k, method) for g, k, method, _, _ in mapping()}), 1128)

    def test_saved_values(self):
        for lane in ('base', 'signed'):
            info = check_bank(lane)
            self.assertEqual(info['figures'], 1128)
            self.assertLess(info['max_endpoint_delta'], 1.e-6)

    def test_tampered_power(self):
        q = next(iter_bank())
        row = copy.deepcopy(q)
        row['methods']['AP-AO']['coeff'][0][0] += 10.
        with self.assertRaises(ValueError):
            replay(row)


if __name__ == '__main__':
    unittest.main()
