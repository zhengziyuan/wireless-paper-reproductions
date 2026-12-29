"""Numerical identities and replay tests. Run with the normal Python interpreter."""
import unittest
import numpy as np

from physics import channel, herm, mobile, scenario, fixed_positions, waterfill, multiplier
from coordinates import certificate
from trajectories import check as convergence_test
from check_power import check as power_test
from read_mrt import check as measured_test
from missing5 import check as missing_test, replay, records
from region_example import check as region_test


class TwoTimescaleTests(unittest.TestCase):
    def test_01_convergence(self):
        self.assertEqual(len(convergence_test()), 32)

    def test_02_readings(self):
        rows = measured_test()
        self.assertEqual(sum(x['columns'] for x in rows if x['lane'] == 'python' and x['shift'] == 0), 1877)

    def test_03_five_and_six(self):
        self.assertEqual(len(power_test()), 180)

    def test_04_physics(self):
        q = missing_test()
        self.assertEqual((q['cases'], q['coordinate_steps'], q['rates_compared']),
                         (392, 2424168, 3920000))
        for k in ['first_stop_misses', 'source_certificate_misses', 'tangent_gap_misses',
                  'primal_misses', 'mean_misses', 'sample_vector_misses', 'qt_unconverged']:
            self.assertEqual(q[k], 0)
        self.assertLess(q['max_objective_error'], 1e-8)
        self.assertGreaterEqual(q['min_lower_slack'], -1e-6)
        self.assertLessEqual(q['max_gap_ratio'], 1)
        self.assertLessEqual(q['max_primal_ratio'], 1)
        self.assertLessEqual(q['qt_worst_power'], 1e-9)
        self.assertLessEqual(q['worst_mobile_power'], 1e-9)

    def test_05_endpoints(self):
        q = records()
        for i in (0, -1):
            self.assertTrue(max(max(v) for v in replay(q[i]).values()) <= 1e-9)

    def test_06_full_region_example(self):
        report = region_test()
        for lang in ('python', 'matlab'):
            self.assertEqual([report[lang][m]['sweeps'] for m in ('MRT', 'ZF')], [49, 146])

    def test_07_multiplier(self):
        q = np.asarray([[1., 2.], [1., 2.], [0., 1.]])
        w = np.asarray([[0.04, 0.04], [4., 0.], [1., 0.]])
        np.testing.assert_allclose(multiplier(q, w, 1), [0., 1., 1.], atol=1e-12)

    def test_08_single_user(self):
        h = channel(fixed_positions(6), scenario(6, 1, 0, 6.))
        reference = np.log2(1+(abs(h)**2).sum(axis=(1, 2)))
        for kind in ('MRT', 'ZF'):
            rate, power, leak = mobile(h, 1, kind)
            np.testing.assert_allclose(rate, reference, rtol=1e-12)
            np.testing.assert_allclose(power, 1., rtol=1e-12)
            np.testing.assert_array_equal(leak, 0)
        np.testing.assert_allclose(waterfill(h, 1), reference, rtol=1e-12)

    def test_09_geometric_certificate(self):
        t = fixed_positions(4)[None]
        row = np.array([0])
        g = np.array([[-1., 0.]])
        outside, tol, gap = certificate(t, row, np.array([[-1., 0.]]), g, np.ones(2))
        self.assertGreater(outside[0], tol[0])
        _, _, gap = certificate(t, row, np.zeros((1, 2)), g, np.ones(2))
        self.assertAlmostEqual(gap[0], .75)

    def test_10_qr_effective_gain(self):
        h = channel(fixed_positions(6), scenario(6, 5, 8, 100.))
        cost = np.linalg.inv(herm(h) @ h).diagonal(axis1=1, axis2=2).real
        target = np.log2(1+0.2/cost).sum(axis=1)
        rate, _, leak = mobile(h, 1, 'ZF')
        np.testing.assert_allclose(rate, target, rtol=1e-10)
        self.assertLess(max(leak), 1e-12)


if __name__ == '__main__':
    unittest.main()
