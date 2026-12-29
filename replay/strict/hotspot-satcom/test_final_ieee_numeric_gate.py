"""Synthetic numerical-domain checks; no solver or paper-result assertion."""
import copy
import math
import unittest
from final_ieee_numeric_gate import gate_numerical_start


def row():
    return {'start_id': 0, 'scheme': 'AO', 'executed': True,
            'checks': {'physical_constraint_pass': True},
            'original_checks_before_phase': {'physical_constraint_pass': True},
            'final_state': {'W': {'real': [[0.0]*16 for _ in range(16)],
                                  'imag': [[0.0]*16 for _ in range(16)]}},
            'evaluation': {'total_power': 0.0, 'sinr': [0.0]*16, 'hu_sum_rate': 0.0}}


def gate(value, noise=1.0):
    return gate_numerical_start(value, noise=noise, n=16, j=16)


class NumericGateTests(unittest.TestCase):
    def test_finite_shape_pass_is_only_conditional(self):
        original = row(); checked = gate(original)
        self.assertTrue(checked['checks']['physical_constraint_pass'])
        self.assertFalse(checked['conditional_numerical_assessment']['independent_power_sinr_or_reference_verification'])
        self.assertNotIn('conditional_numerical_assessment', original)

    def test_infinite_sinr_rejected_while_original_preserved(self):
        original = row(); original['evaluation']['sinr'][3] = math.inf
        checked = gate(original)
        self.assertFalse(checked['checks']['physical_constraint_pass'])
        self.assertTrue(checked['original_checks_before_phase']['physical_constraint_pass'])
        self.assertFalse(checked['conditional_numerical_assessment']['checks']['sinr_finite_nonnegative_and_shape'])

    def test_each_nonfinite_or_negative_scalar_rejected(self):
        for key in ('total_power', 'hu_sum_rate'):
            for value in (-1.0, math.inf, math.nan, True):
                original = row(); original['evaluation'][key] = value
                self.assertFalse(gate(original)['checks']['physical_constraint_pass'])
        for noise in (0.0, -1.0, math.inf, math.nan, True):
            self.assertFalse(gate(row(), noise)['checks']['physical_constraint_pass'])

    def test_malformed_and_nonfinite_beam(self):
        for value in ([[0.0]*16]*15, [[0.0]*15]*16, [[math.inf]*16]*16):
            original = row(); original['final_state']['W']['real'] = value
            self.assertFalse(gate(original)['checks']['physical_constraint_pass'])

    def test_missing_evidence_is_unknown_and_failure_dominates(self):
        original = row(); del original['evaluation']['sinr']
        self.assertIsNone(gate(original)['checks']['physical_constraint_pass'])
        original['evaluation']['total_power'] = math.inf
        self.assertFalse(gate(original)['checks']['physical_constraint_pass'])
        self.assertIsNone(gate(row(), None)['checks']['physical_constraint_pass'])

    def test_bad_sinr_shape_or_negative_is_not_valid(self):
        for sinr in ([1.0]*15, [1.0]*15+[-0.1], 'invalid'):
            original = row(); original['evaluation']['sinr'] = sinr
            self.assertFalse(gate(original)['checks']['physical_constraint_pass'])
        original = row(); original['evaluation']['sinr'][15] = None
        self.assertIsNone(gate(original)['checks']['physical_constraint_pass'])

    def test_known_phase_failure_and_unknown_are_not_promoted(self):
        original = row(); original['checks']['physical_constraint_pass'] = False
        self.assertFalse(gate(original)['checks']['physical_constraint_pass'])
        original['checks']['physical_constraint_pass'] = None
        self.assertIsNone(gate(original)['checks']['physical_constraint_pass'])


if __name__ == '__main__': unittest.main()
