"""Small deterministic tests, no archived results required."""
import unittest
import numpy as np
from freeze_sign import (capture, channel, seeds, maxabs, passes, source, THRESHOLD,
                         FACE_EPS, pending, direction, commands, record)
from power_face import RESERVE
from probe_sign import probes, physical_check


class TestResume(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cfg, _, _ = source(False)
        cls.fields = [channel(cfg[key]) for key in ('M035', 'M064', 'S094')]
        cls.points = []
        for f in cls.fields:
            angles = next(seeds(f.ch)) + .034 * np.cos(np.arange(150) + .2)
            cls.points.append(capture(f, angles))

    def test_real_angles(self):
        for f, cmd in zip(self.fields, self.points):
            self.assertLess(cmd['gradient_error'], 1.e-8)
            checks = list(probes(f, cmd))
            self.assertEqual(len(checks), 2)
            for q in checks:
                self.assertFalse(q['switched'])
                self.assertLess(q['half_error'], 3.e-7 + q['inner_width'])

    def test_six_users_and_resource_units(self):
        for f, cmd in zip(self.fields, self.points):
            p = np.array(cmd['coeff'])
            v = np.exp(1j * np.array(cmd['angles']))
            s, d, watts, gt = f.ch.moments(v).mr(True).metrics(RESERVE * p)
            self.assertLess(maxabs(s / d - cmd['sinr']), 2.e-8)
            self.assertLess(maxabs(watts - cmd['watts']), 1.e-9)
            self.assertLess(abs(gt - cmd['gt']), 1.e-10)
            self.assertLess(physical_check(f, cmd), 2.e-8)
            self.assertGreater(min(cmd['margin_W'], cmd['margin_GT']), 0.)
            self.assertGreater(cmd['dual'] + 1.e-9, max(cmd['near'], cmd['lower']))

    def test_price_for_unselected_streams(self):
        for f, cmd in zip(self.fields, self.points):
            raw = f.at(cmd['angles'])
            weights = np.asarray(cmd['a'])
            p = np.asarray(cmd['coeff']).ravel()
            v = raw.D.T @ weights
            d = raw.B.T @ weights + raw.R.T @ np.array(cmd['price']) * (weights @ raw.eta)
            self.assertTrue(np.all(d > 0.))
            self.assertLessEqual(max(v / d), cmd['dual'] + 1.e-10)
            self.assertLess(maxabs((v / d - cmd['beta'])[p * raw.q.ravel() > FACE_EPS]), 5.e-8)

    def test_unwrapped_signs(self):
        for f in self.fields:
            c = f.ch
            angles = list(seeds(c))
            self.assertEqual(len(angles), 64)
            x = f.at(angles[0])
            self.assertLess(maxabs(x.D - f.at(angles[0] + 2*np.pi).D), 1.e-10)
            for i in range(6):
                expected = np.ones((6, 25))
                expected[i] = -1.
                z = np.exp(1j * (angles[1 << i] - angles[0])).reshape(6, -1)
                self.assertLess(maxabs(z - expected), 1.e-12)
            self.assertAlmostEqual(np.linalg.norm(direction(len(angles[0]))), 1.)

    def test_status_is_not_a_gradient(self):
        ok = dict(regular=True, grad=THRESHOLD, legacy=THRESHOLD, gradient_error=0.,
                  nominal=1., dual=1.)
        bad = dict(ok, grad=np.nextafter(THRESHOLD, np.inf))
        self.assertTrue(passes(ok))
        self.assertFalse(passes(bad))
        self.assertFalse(passes(dict(ok, regular=False)))
        self.assertFalse(passes(dict(ok, dual=1.000001)))
        runs = [dict(mask=0, status=1, returned=ok, trial=None),
                dict(mask=2, status=0, returned=bad, trial=None),
                dict(mask=4, status=2, returned=ok, trial=bad)]
        self.assertEqual([(k, name) for k, name, _ in pending(dict(runs=runs))],
                         [(2, 'returned'), (4, 'trial')])
        self.assertEqual(len(list(commands(runs[0]))), 1)
        self.assertIs(record(runs[2]), bad)

    def test_reserve_and_negative_coefficients(self):
        for f, cmd in zip(self.fields, self.points):
            raw = f.at(cmd['angles'])
            p = np.asarray(cmd['coeff'])
            with self.assertRaises(ValueError):
                raw.physical(p * 2.)
            with self.assertRaises(ValueError):
                raw.physical(-p)


if __name__ == '__main__':
    unittest.main()
