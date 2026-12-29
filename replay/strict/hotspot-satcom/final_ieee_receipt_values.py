"""Encode nonfinite float evidence into explicit byte tags for strict JSON.

This changes serialization only. It does not make a failed state usable as a
solver checkpoint or establish numerical validity. The caller retains the
unmodified in-memory record for selection and any subsequent computation.
"""
import math
import struct


def receipt_value(value, *, default=None):
    """Return an isolated JSON value and count of tagged nonfinite floats."""
    def convert(item):
        if item is None or type(item) in (bool, int, str):
            return item, 0
        if type(item) is float:
            if math.isfinite(item):
                return item, 0
            return {'nonfinite_binary64_be_hex': struct.pack('>d', item).hex()}, 1
        # NumPy arrays and scalars are traversed before the generic converter
        # so nonfinite scalar bytes are not silently widened or canonicalized.
        if type(item).__module__.split('.')[0] == 'numpy':
            dtype = getattr(item, 'dtype', None)
            shape = getattr(item, 'shape', None)
            if dtype is None or shape is None:
                raise TypeError('NumPy value lacks dtype or shape')
            if len(shape):
                return convert(list(item))
            if getattr(dtype, 'kind', None) == 'f':
                if not math.isfinite(item):
                    return {'nonfinite_numpy_float': {'dtype': dtype.str,
                            'bytes_hex': item.tobytes().hex()}}, 1
            if default is None:
                raise TypeError('NumPy conversion requires a default converter')
            converted = default(item)
            if type(converted).__module__.split('.')[0] == 'numpy':
                # In particular, longdouble.item() may return another NumPy
                # longdouble indefinitely. A plain JSON number is permitted
                # only when binary64 conversion provably preserves the value.
                if getattr(dtype, 'kind', None) == 'f':
                    binary64 = float(item)
                    if math.isfinite(binary64) and item == binary64:
                        return binary64, 0
                raise TypeError('finite NumPy scalar cannot be represented losslessly in JSON binary64')
            return convert(converted)
        if isinstance(item, dict):
            out, count = {}, 0
            for key, member in item.items():
                if not isinstance(key, str):
                    raise TypeError('receipt object keys must be strings')
                out[key], found = convert(member)
                count += found
            return out, count
        if isinstance(item, (list, tuple)):
            out, count = [], 0
            for member in item:
                encoded, found = convert(member)
                out.append(encoded)
                count += found
            return out, count
        if default is None:
            raise TypeError(type(item).__name__)
        converted = default(item)
        if converted is item:
            raise TypeError('receipt conversion returned the original value')
        return convert(converted)

    return convert(value)


def receipt_envelope(value, *, default=None):
    """Keep existing receipt fields; add an encoding declaration when needed."""
    if not isinstance(value, dict):
        raise TypeError('receipt root must be an object')
    if 'nonfinite_value_encoding' in value:
        raise ValueError('reserved receipt field already present')
    encoded, count = receipt_value(value, default=default)
    if count:
        encoded['nonfinite_value_encoding'] = {
            'representation': 'Python float big-endian binary64 bits; NumPy scalar dtype and native bytes',
            'tags': ['nonfinite_binary64_be_hex', 'nonfinite_numpy_float'],
            'tagged_values': count,
            'encoded_values_do_not_certify_a_valid_scientific_result': True,
        }
    return encoded
