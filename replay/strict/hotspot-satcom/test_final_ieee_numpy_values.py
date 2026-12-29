"""Real NumPy domain/serialization checks; never invoke a scientific solver."""
import copy
import json
import math
import unittest

import numpy as np
from final_ieee_numeric_gate import gate_numerical_start
from final_ieee_receipt_values import receipt_envelope
from test_final_ieee_entry_phase_integration import load_entry


def numerical_json(value):
    if isinstance(value, np.ndarray): return value.tolist()
    if isinstance(value, np.generic): return value.item()
    raise TypeError(type(value).__name__)


def check_scalar_tag(test, value, tag):
    test.assertEqual(tag['dtype'], value.dtype.str)
    test.assertEqual(bytes.fromhex(tag['bytes_hex']), value.tobytes())
    restored = np.frombuffer(bytes.fromhex(tag['bytes_hex']), dtype=np.dtype(tag['dtype']))[0]
    test.assertEqual(restored.tobytes(), value.tobytes())


class RealNumpyValues(unittest.TestCase):
    def test_nonfinite_ndarray_bytes_roundtrip_float_types(self):
        for dtype in (np.float32, np.float64, np.longdouble):
            source = np.array([[np.nan, np.inf], [-np.inf, np.nan]], dtype=dtype)
            envelope = receipt_envelope({'evidence': {'sinr': source}}, default=numerical_json)
            restored_json = json.loads(json.dumps(envelope, allow_nan=False))
            self.assertEqual(restored_json['nonfinite_value_encoding']['tagged_values'], 4)
            for r in range(2):
                for c in range(2):
                    check_scalar_tag(self, source[r, c], restored_json['evidence']['sinr'][r][c]['nonfinite_numpy_float'])

    def test_nan_payloads_do_not_canonicalize(self):
        for uint, floating, bits in ((np.uint32, np.float32, 0x7fc01234),
                                     (np.uint64, np.float64, 0x7ff8000000001234)):
            value = np.array([bits], dtype=uint).view(floating)[0]
            self.assertTrue(np.isnan(value))
            envelope = receipt_envelope({'nan': value}, default=numerical_json)
            check_scalar_tag(self, value, envelope['nan']['nonfinite_numpy_float'])

    def test_mixed_finite_and_nonfinite_ndarray(self):
        value = np.array([[1.5, np.inf], [0, -np.inf]], dtype=np.float32)
        envelope = receipt_envelope({'matrix': value}, default=numerical_json)
        self.assertEqual(envelope['matrix'][0][0], 1.5)
        self.assertEqual(envelope['matrix'][1][0], 0.0)
        check_scalar_tag(self, value[0, 1], envelope['matrix'][0][1]['nonfinite_numpy_float'])
        check_scalar_tag(self, value[1, 1], envelope['matrix'][1][1]['nonfinite_numpy_float'])
        json.dumps(envelope, allow_nan=False)

    def test_longdouble_finite_conversion_is_exact_or_rejected(self):
        values = np.array([np.longdouble(0), np.longdouble(1), np.longdouble(np.inf)], dtype=np.longdouble)
        envelope = receipt_envelope({'values': values}, default=numerical_json)
        self.assertEqual(envelope['values'][0:2], [0.0, 1.0])
        check_scalar_tag(self, values[2], envelope['values'][2]['nonfinite_numpy_float'])
        extra = np.nextafter(np.longdouble(1), np.longdouble(2))
        if np.longdouble(float(extra)) != extra:
            with self.assertRaisesRegex(TypeError, 'represented losslessly'):
                receipt_envelope({'extra': extra}, default=numerical_json)
        else:
            self.assertEqual(receipt_envelope({'extra': extra}, default=numerical_json)['extra'], float(extra))

    def test_numpy_sinr_nonfinite_is_failed_and_original_is_retained(self):
        w = {'real': np.zeros((16, 16)).tolist(), 'imag': np.zeros((16, 16)).tolist()}
        for dtype in (np.float32, np.float64, np.longdouble):
            sinr = np.zeros(16, dtype=dtype); sinr[4] = np.inf
            record = {'checks': {'physical_constraint_pass': True},
                      'original_checks_before_phase': {'physical_constraint_pass': True},
                      'final_state': {'W': w},
                      'evaluation': {'sinr': sinr, 'total_power': 0.0, 'hu_sum_rate': 0.0}}
            checked = gate_numerical_start(record, noise=1.0, n=16, j=16)
            self.assertFalse(checked['checks']['physical_constraint_pass'])
            self.assertTrue(checked['original_checks_before_phase']['physical_constraint_pass'])
            envelope = receipt_envelope({'actual_start': checked}, default=numerical_json)
            tag = envelope['actual_start']['evaluation']['sinr'][4]['nonfinite_numpy_float']
            check_scalar_tag(self, sinr[4], tag)
            self.assertTrue(np.isinf(record['evaluation']['sinr'][4]))
            entry = load_entry()
            with self.assertRaisesRegex(RuntimeError, 'cannot be resumed'):
                entry.reject_failed_nonfinite_checkpoint(envelope)

    def test_numpy_finite_and_missing_remain_distinct(self):
        w = {'real': np.zeros((16, 16)).tolist(), 'imag': np.zeros((16, 16)).tolist()}
        for dtype in (np.float32, np.float64, np.longdouble):
            record = {'checks': {'physical_constraint_pass': True}, 'final_state': {'W': w},
                      'evaluation': {'sinr': np.zeros(16, dtype=dtype),
                                     'total_power': dtype(0), 'hu_sum_rate': dtype(0)}}
            self.assertTrue(gate_numerical_start(record, noise=dtype(1), n=16, j=16)['checks']['physical_constraint_pass'])
            del record['evaluation']['sinr']
            self.assertIsNone(gate_numerical_start(record, noise=dtype(1), n=16, j=16)['checks']['physical_constraint_pass'])


if __name__ == '__main__': unittest.main()
