"""Accepted-iteration resume tests; synthetic objective, no paper results."""
import copy
import unittest
from unittest.mock import patch

import numpy as np
import rgd_spectral_controls as rgd


class Interrupted(Exception):
    pass


def evaluator(weights):
    # The free-variable names match the original criterion evaluator ABI.
    x = np.asarray(weights, dtype=np.complex128)
    P = 1.0
    def fg(z):
        return float(np.real(np.vdot(x, z)) + 0 * P), 1j*z*np.imag(np.conj(z)*x)
    return fg


def exact_increment(x, old, new, P):
    return float(np.real(np.vdot(x, new-old)) + 0 * P)


class ResumeTests(unittest.TestCase):
    def setUp(self):
        self.phi = np.exp(1j*np.array([2.6, -2.4, 1.2]))
        self.fg = evaluator([1.0, 2.0, 0.7])
        self.settings = {'rgd_max_iterations': 100, 'gradient_tolerance': 1e-5}
        self.patch = patch.object(rgd, 'criterion_increment', exact_increment)
        self.patch.start()
        self.addCleanup(self.patch.stop)

    def _interrupted(self, accepted):
        saved = []
        def hook(state):
            if state['next_iteration'] == accepted:
                saved.append(state)
                raise Interrupted
        with self.assertRaises(Interrupted):
            rgd.phase_rgd(self.phi, self.fg, self.settings,
                          iteration_hook=hook, checkpoint_context='synthetic-context')
        return saved[0]

    def test_resumed_trajectory_matches_uninterrupted_at_multiple_boundaries(self):
        expected_phi, expected_history, expected_stop = rgd.phase_rgd(self.phi, self.fg, self.settings)
        self.assertGreater(len(expected_history), 5)
        for boundary in (1, 2, 4):
            with self.subTest(boundary=boundary):
                state = self._interrupted(boundary)
                phi, history, stop = rgd.phase_rgd(self.phi, self.fg, self.settings,
                    resume_state=state, checkpoint_context='synthetic-context')
                np.testing.assert_array_equal(phi, expected_phi)
                self.assertEqual(history, expected_history)
                self.assertEqual(stop, expected_stop)

    def test_context_and_stopping_contract_are_required(self):
        state = self._interrupted(2)
        for context, settings in [('other', self.settings),
                                  ('synthetic-context', dict(self.settings, rgd_max_iterations=99)),
                                  ('synthetic-context', dict(self.settings, gradient_tolerance=1e-8))]:
            with self.subTest(context=context, settings=settings), self.assertRaises(ValueError):
                rgd.phase_rgd(self.phi, self.fg, settings, resume_state=state, checkpoint_context=context)
        with self.assertRaises(ValueError):
            rgd.phase_rgd(self.phi, self.fg, self.settings, resume_state=state)

    def test_bad_or_incomplete_state_is_rejected(self):
        original = self._interrupted(2)
        mutations = [lambda s: s.update(next_iteration=True),
                     lambda s: s.update(history=s['history'][:-1]),
                     lambda s: s.update(seed=float('nan')),
                     lambda s: s.update(gradient=np.array([1.0])),
                     lambda s: s['phi'].__setitem__(0, complex(float('nan'), 0)),
                     lambda s: s.update(backtracks=-1)]
        for mutate in mutations:
            state = copy.deepcopy(original); mutate(state)
            with self.subTest(mutation=mutate), self.assertRaises(ValueError):
                rgd.phase_rgd(self.phi, self.fg, self.settings,
                              resume_state=state, checkpoint_context='synthetic-context')

    def test_snapshots_do_not_alias_the_live_iteration(self):
        states=[]
        rgd.phase_rgd(self.phi, self.fg, self.settings, iteration_hook=states.append,
                      checkpoint_context='synthetic-context')
        self.assertGreater(len(states), 2)
        before=states[1]['phi'].copy(); states[0]['phi'][:]=0
        np.testing.assert_array_equal(states[1]['phi'],before)


if __name__ == '__main__':
    unittest.main()
