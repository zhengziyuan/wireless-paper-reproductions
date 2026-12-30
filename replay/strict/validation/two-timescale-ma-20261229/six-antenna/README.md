# Six antennas · Dense checks and the continuous benchmark

[Results](summary.json) · [Full grids](../sets/README.md) · [Finite-sample assignments](../finite/README.md) · [Ranking proof](EXACT.md)

![Discrete and continuous comparisons](comparison.svg)

## First two grids in Figure 20

For each of the 100 user geometries, Python and MATLAB rank all 84 sets at D = 3 and 8,008 sets at D = 4. Each receiver and language covers 809,200 sets. The objective for choosing a set is statistical. At its chosen locations each method then evaluates 1,000 actual scattering draws. The table reports means across the 100 geometries, in bit/s/Hz.

| Receiver | D | Python | MATLAB | Paper | Same winning set |
|---|---:|---:|---:|---:|---:|
| MRT | 3 | 10.832148 | 10.831829 | 11.368528 | 81 of 100 |
| MRT | 4 | 13.108037 | 13.108646 | 11.936111 | 83 of 100 |
| ZF | 3 | 28.216209 | 28.215708 | 29.580000 | 96 of 100 |
| ZF | 4 | 31.131077 | 31.131563 | 33.825370 | 87 of 100 |

The largest statistical loss from evaluating either language's choice under the other's stored model is below 1.14 × 10⁻¹⁴ bit/s/Hz. Those choices can nevertheless change one rate by 18.549022 on the same scattering draw. If the set agrees, the largest paired rate difference is below 1.49 × 10⁻¹¹.

## Continuous design

The reference rectangle is $[-1.6,1.6]\times[-1.6,2.4]$ in wavelengths. We checked every stored step from the six-antenna κ = 100 case in Figure 7. A supported maximum in the larger feasible polygon is also valid on its subset if every iterate remains admissible there. Each transfer requires the complete path and a fresh feasibility and optimality check under the smaller limits. A feasible terminal array alone would be insufficient.

In each language 196 of the 200 receiver designs meet this test. Geometry 30 with MRT and geometries 34, 72 and 95 with ZF require a new constrained design. The [continuous records](continuous.json) include 288,510 coordinate updates per language. The longest design takes 3,352 full sweeps. The largest paired sample discrepancy is 7.406087 × 10⁻⁶ at geometry 41 with MRT. It also appears at zero amplitude in the [location-error control](../models/POSITIONS.md).

| Receiver | Python and MATLAB at six decimals | Paper | Difference |
|---|---:|---:|---:|
| MRT | 14.818619 | 21.052444 | −6.233825 |
| ZF | 28.865767 | 35.234056 | −6.368288 |

Both continuous lines and all grid comparisons retain the original source axes and receiver definitions. The rates disagree with the paper.

## Local check

```sh
python -B test_six.py
python -B report_six.py --ordinal 0 --complete
```

Ordinals 0–99 refer to the first grid and 100–199 to the second. The exact fractions are derived independently from the stored binary64 primitives. Native arithmetic uses [exact_six.m](exact_six.m).
