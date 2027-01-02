"""Small analytical controls and the full offline audit."""
import unittest
import numpy as np

from mis_audit import direct, verify, links, CONFIG
from mis_upper import audit, STEPS


def aligned(moving):
    # Both directions illuminate a horizontal pair identically. Sliding the
    # unit cell from left to right changes a coherent sum into a null.
    alpha = np.pi/(2*np.sqrt(2))
    return dict(first=[1, 2], second=[1, 1] if moving else [0, 0], users=2,
                phi=[[0., -1.] if moving else [1., 0.], [np.cos(alpha), -np.sin(alpha)]],
                theta=[0., 1.] if moving else [], score=.04, per_user=[.04, .04],
                certificate=dict(schedule=[0, 0], multipliers=[.5, .5],
                                 gradient=0., slack=0., last=2., passed=True))


class IndependentTests(unittest.TestCase):
    config = CONFIG

    def test_horizontal_pair(self):
        for moving in (False, True):
            check = direct(aligned(moving))
            self.assertEqual(check['power_tests'], 4 if moving else 2)
            self.assertLess(max(check['errors']), 1.e-12)

    def test_false_claims(self):
        q = aligned(True)
        q['certificate']['schedule'][0] = 1
        with self.assertRaises(ValueError):
            direct(q)
        q = aligned(False)
        q['certificate']['multipliers'] = [1., 1.]
        with self.assertRaises(ValueError):
            direct(q)
        q = aligned(False)
        q['score'] += .001
        with self.assertRaises(ValueError):
            direct(q)

    def test_stationary_bound(self):
        q = aligned(False)
        witness = dict(user_weights=[.5, .5], diagonal=[1., 1.], step=0,
                       steps=STEPS, uniform=.04, upper=.04)
        self.assertLess(abs(audit(q, witness)), 1.e-12)
        with self.assertRaises(ValueError):
            audit(q, dict(witness, upper=.03))

    def test_axes_and_total(self):
        q = dict(first=[8, 7], second=[2, 4], K=16, figure=10, SMS_elements=64)
        self.assertEqual(links(q, False), ('8x7-2x4-16', '8x7-0x0-16', '8x8-0x0-16'))
        self.assertEqual(links(q, True), ('7x8-4x2-16', '7x8-0x0-16', '8x8-0x0-16'))

    def test_bank(self):
        groups = verify(config=self.config)
        self.assertEqual(sum(q['items'] for q in groups.values()), 859)


if __name__ == '__main__':
    unittest.main()
