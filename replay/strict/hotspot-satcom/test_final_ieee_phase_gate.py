"""Synthetic phase-gate integration cases; no optimization or paper claim."""
import copy
import math
import unittest
from final_ieee_phase_gate import gate_start, validate_tolerance


def row(scheme='AO'):
    return {'start_id': 1, 'scheme': scheme, 'executed': True,
            'checks': {'physical_constraint_pass': True, 'convergence_pass': True},
            'final_state': {'no_ris': scheme == 'NoRIS',
                            'phi': {'real': [1.0]*25, 'imag': [0.0]*25}}}


class PhaseGateTests(unittest.TestCase):
    def test_valid_phase_and_original_are_preserved(self):
        original = row(); result = gate_start(original, 'AO', 1, 1e-12)
        self.assertTrue(result['checks']['physical_constraint_pass'])
        self.assertTrue(result['original_checks_before_phase']['physical_constraint_pass'])
        self.assertFalse(result['conditional_phase_assessment']['power_or_sinr_independently_verified'])
        self.assertNotIn('conditional_phase_assessment', original)

    def test_nonunit_and_nonfinite_are_known_failures(self):
        for value in (2.0, float('nan')):
            r = row(); r['final_state']['phi']['real'][0] = value
            result = gate_start(r, 'AO', 1, 1e-12)
            self.assertIs(result['checks']['physical_constraint_pass'], False)
            self.assertIs(result['original_checks_before_phase']['physical_constraint_pass'], True)

    def test_missing_phase_unknown_and_not_pass(self):
        r = row(); del r['final_state']['phi']
        result = gate_start(r, 'AO', 1, 1e-12)
        self.assertIsNone(result['checks']['physical_constraint_pass'])
        self.assertEqual(result['conditional_phase_assessment']['phase']['status'], 'missing')

    def test_no_ris_and_incorrect_identity(self):
        r = row('NoRIS'); del r['final_state']['phi']
        self.assertTrue(gate_start(r, 'NoRIS', 1, 0)['checks']['physical_constraint_pass'])
        self.assertFalse(gate_start(r, 'AO', 1, 0)['checks']['physical_constraint_pass'])
        self.assertFalse(gate_start(r, 'NoRIS', 0, 0)['checks']['physical_constraint_pass'])

    def test_cached_reassessment_uses_original_not_mutated_check(self):
        r = row(); r['final_state']['phi']['real'][0] = 1.0001
        first = gate_start(r, 'AO', 1, 0)
        second = gate_start(first, 'AO', 1, 1e-3)
        self.assertFalse(first['checks']['physical_constraint_pass'])
        self.assertTrue(second['checks']['physical_constraint_pass'])
        self.assertTrue(second['original_checks_before_phase']['physical_constraint_pass'])

    def test_original_failure_and_missing_original_are_not_promoted(self):
        r = row(); r['checks']['physical_constraint_pass'] = False
        self.assertFalse(gate_start(r, 'AO', 1, 1e-12)['checks']['physical_constraint_pass'])
        del r['checks']['physical_constraint_pass']
        self.assertIsNone(gate_start(r, 'AO', 1, 1e-12)['checks']['physical_constraint_pass'])

    def test_no_implicit_or_invalid_tolerance(self):
        for value in (None, True, -1, math.nan, math.inf, '1e-12', 10**400):
            with self.assertRaises(ValueError): validate_tolerance(value)
        self.assertEqual(validate_tolerance(0), 0.0)


if __name__ == '__main__': unittest.main()
