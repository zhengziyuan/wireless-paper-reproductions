"""Strict-JSON nonfinite evidence tests; fake NumPy protocol is not NumPy QA."""
import copy
import json
import math
import struct
import unittest
from final_ieee_receipt_values import receipt_envelope


class FakeDtype:
    kind = 'f'
    str = '<f4'


class FakeNumpyFloat:
    __module__ = 'numpy'
    dtype = FakeDtype()
    shape = ()
    def __init__(self, bits): self.bits = bits
    def __float__(self): return math.inf
    def tobytes(self): return bytes.fromhex(self.bits)


class FakeNumpyArray:
    __module__ = 'numpy'
    dtype = FakeDtype()
    shape = (2,)
    def __init__(self, items): self.items = items
    def __iter__(self): return iter(self.items)


class ReceiptValueTests(unittest.TestCase):
    def test_native_float_bits_and_nested_structures(self):
        value = {'a': [1.0, math.inf, {'b': -math.inf, 'c': math.nan}]}
        encoded = receipt_envelope(value)
        json.dumps(encoded, allow_nan=False)
        self.assertEqual(encoded['nonfinite_value_encoding']['tagged_values'], 3)
        for original, tag in zip((math.inf, -math.inf), (encoded['a'][1], encoded['a'][2]['b'])):
            self.assertEqual(struct.unpack('>d', bytes.fromhex(tag['nonfinite_binary64_be_hex']))[0], original)
        self.assertTrue(math.isnan(struct.unpack('>d', bytes.fromhex(encoded['a'][2]['c']['nonfinite_binary64_be_hex']))[0]))
        self.assertTrue(math.isinf(value['a'][1]))

    def test_fake_numpy_protocol_preserves_type_and_bytes(self):
        array = FakeNumpyArray([FakeNumpyFloat('0000807f'), FakeNumpyFloat('0100c07f')])
        encoded = receipt_envelope({'sinr': array}, default=lambda x: x)
        json.dumps(encoded, allow_nan=False)
        self.assertEqual(encoded['nonfinite_value_encoding']['tagged_values'], 2)
        self.assertEqual(encoded['sinr'][0]['nonfinite_numpy_float'], {'dtype': '<f4', 'bytes_hex': '0000807f'})
        self.assertEqual(encoded['sinr'][1]['nonfinite_numpy_float']['bytes_hex'], '0100c07f')

    def test_regular_data_unmodified_and_no_marker(self):
        original = {'a': [0, 1.2, True, None, {'b': 'ok'}]}
        encoded = receipt_envelope(original)
        self.assertEqual(encoded, original)
        self.assertIsNot(encoded, original)

    def test_reserved_marker_cannot_be_overwritten(self):
        with self.assertRaises(ValueError): receipt_envelope({'nonfinite_value_encoding': {}})


if __name__ == '__main__': unittest.main()
