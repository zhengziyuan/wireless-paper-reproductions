"""Recover one binary64 path gain from an archived exact Eq. 39 product.

A prior D=3 numerical record is sufficient. No paper ordinate or D=8
target enters this identity. Higher D products are held out for checks.
"""
from fractions import Fraction as F
import math
from ranking import frac, product, need


def factors(zf, ix):
    # product = prod(1 + beta_i * c_i). Preserve the same Gramian and
    # isolate each known factor by zeroing the other two powers.
    out = []
    for user in range(3):
        u = dict(zf)
        u['eta'] = [F(int(j == user), 3)/frac(1e-11) for j in range(3)]
        out.append(product(u, ix, 'ZF')-1)
    need(min(out) > 0, 'ZF coefficient')
    return out


def decode_one(current, multipliers, exact):
    need(len(current) == len(multipliers) == 3, 'N4 M3')
    observed = list(map(frac, current))
    possible = []
    for j in range(3):
        rest = math.prod(1+observed[k]*multipliers[k] for k in range(3) if k != j)
        value = (exact/rest-1)/multipliers[j]
        if value > 0 and value != observed[j] and frac(value) == value:
            possible.append((j, value))
    need(len(possible) == 1, 'no unique lossless single-gain decoding')
    j, value = possible[0]
    step = (value-observed[j])/frac(math.ulp(float(observed[j])))
    need(step.denominator == 1 and abs(step) <= 8, 'unexpected platform change')
    result = observed.copy()
    result[j] = value
    need(math.prod(1+x*y for x, y in zip(result, multipliers, strict=True)) == exact,
         'D3 exact product')
    return j, list(map(float, result)), int(step)
