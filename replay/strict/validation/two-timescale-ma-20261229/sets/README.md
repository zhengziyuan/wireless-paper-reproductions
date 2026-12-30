# Movable antennas · Full statistical searches for Figures 19 and 20

[Figure 19 numbers](fig19/summary.json) · [Figure 20 numbers](fig20/summary.json) · [Enumeration and error analysis](PROOF.md) · [Ordered experiment](../finite/README.md) · [Source axes](../models/README.md)

**两幅图都要分清选位置和算速率。** 先对论文的统计目标在网格上排序，再在入选位置用同一组 1,000 个散射样本计算实际速率。这个目标忽略了有限样本中的天线次序。即使理论分数几乎相同，两个位置集合在某一次信道上的速率也可能相差很大。另附第 0 组几何、3 × 3 网格上所有有序放置的直接比较。

## What each point means

Both arrays serve one fewer user than the number of antennas, at 1 W and a Rician factor of 100. D equally spaced points on each axis include both endpoints. The four-antenna square spans −1.6 to 1.6 wavelengths. The six-antenna rectangle extends its upper y limit to 2.4. All unordered sets must have a separation of at least 0.5 wavelengths. The grids on different axes have the same number of points even in the rectangular region.

Each D uses the same 100 user geometries. Each selected set is evaluated in increasing grid-index order. Reported standard errors use the 100 geometry means. The same continuous designs appear for every D. See the separate checks of the [four-antenna benchmark](../lattice/README.md) and [six-antenna benchmark](../six-antenna/README.md).

## How the search is checked

The [original Figure 19 prefix](../lattice/README.md) supplies 700 Python and 208 MATLAB outcomes. For Figure 20 both implementations start with [two dense grids](../six-antenna/EXACT.md). Later cases share the enumeration and screening code in [sets.c](sets.c). The helper groups translations and central inversions. It retains every shape that can still win, and checks the total population **with multiplicity** against an independent count. The reported search population is the number of feasible sets covered. Only the surviving shapes need all their translated sets to be scored exactly.

Each language generates its own numerical operands. The helper keeps their scores and shortlists separate. Python compares dyadic ratios and MATLAB independently compares integer products. The exact comparison uses the actual binary64 inputs of the corresponding implementation. A difference in a phase factor can change the winner in a near tie. The released product digests and alternative-set costs let the reader check this effect without assigning either implementation priority. A fresh physical evaluation also checks all 1,000 draws, power and ZF leakage.

When a grid includes all sites of a smaller grid, the maximum statistical objective cannot decrease in exact real arithmetic. The code verifies this ordering to 10⁻⁸ for every nested pair. The achieved sample mean can decrease. The `nested` entries retain how often this occurs and the largest decrease. When one grid is not a subset of another, the monotonicity argument does not apply.


## Figure 19 · 4 antennas

![Grid means, continuous designs and paired choices](fig19/comparison.svg)

The search covers **79,442,370,400 feasible sets** for each language and receiver across D = 3–18. The final grid contains 319,433,884 feasible sets per geometry. The 3,200,000 channel evaluations per language below include the selected grid designs only.

| Receiver | Language | Mean at D = 3 | Mean at D = 18 | Largest grid gap | Continuous mean | Continuous minus paper |
|---|---|---:|---:|---:|---:|---:|
| MRT | Python | 10.680881 | 17.696566 | 1.393983 | 15.106067 | -2.660373 |
| MRT | MATLAB | 10.680456 | 17.690298 | 1.389217 | 15.106067 | -2.660373 |
| ZF | Python | 20.332150 | 21.349457 | 2.191599 | 20.927367 | -2.177138 |
| ZF | MATLAB | 20.332174 | 21.350144 | 2.191623 | 20.927367 | -2.177138 |

All rates and differences are in bit/s/Hz. The largest grid gap is an absolute deviation from the published enumeration curve. Continuous results use the source SCA reference line. The paper’s original scattering arrays and tie policy are unavailable.

| Receiver | Identical sets | Translated | Inverted and shifted | Other | Largest statistical cost | Largest draw difference | On identical sets |
|---|---:|---:|---:|---:|---:|---:|---:|
| MRT | 588 | 814 | 198 | 0 | 6.39e-14 | 10.064420 | 9.24e-14 |
| ZF | 643 | 759 | 198 | 0 | 4.15e-15 | 4.838981 | 2.10e-13 |

For the 1,900 nested grid and geometry pairs, the realized mean falls by more than 10⁻⁸ on 18 Python and 23 MATLAB cases under MRT. The corresponding ZF counts are 65 and 51.

## Figure 20 · 6 antennas

![Grid means, continuous designs and paired choices](fig20/comparison.svg)

The search covers **839,137,973,600 feasible sets** for each language and receiver across D = 3–12. The final grid contains 5,042,436,754 feasible sets per geometry. The 2,000,000 channel evaluations per language below include the selected grid designs only.

| Receiver | Language | Mean at D = 3 | Mean at D = 12 | Largest grid gap | Continuous mean | Continuous minus paper |
|---|---|---:|---:|---:|---:|---:|
| MRT | Python | 10.832148 | 20.053255 | 3.005724 | 14.818619 | -6.233825 |
| MRT | MATLAB | 10.831829 | 20.051196 | 3.004467 | 14.818619 | -6.233825 |
| ZF | Python | 28.216209 | 33.632035 | 2.840059 | 28.865767 | -6.368288 |
| ZF | MATLAB | 28.215708 | 33.632495 | 2.839930 | 28.865767 | -6.368288 |

All rates and differences are in bit/s/Hz. The largest grid gap is an absolute deviation from the published enumeration curve. Continuous results use the source SCA reference line. The paper’s original scattering arrays and tie policy are unavailable.

| Receiver | Identical sets | Translated | Inverted and shifted | Other | Largest statistical cost | Largest draw difference | On identical sets |
|---|---:|---:|---:|---:|---:|---:|---:|
| MRT | 514 | 352 | 134 | 0 | 5.26e-14 | 8.157589 | 6.75e-14 |
| ZF | 666 | 199 | 135 | 0 | 6.71e-15 | 18.549021 | 1.48e-11 |

For the 800 nested grid and geometry pairs, the realized mean falls by more than 10⁻⁸ on 3 Python and 2 MATLAB cases under MRT. The corresponding ZF counts are 1 and 3.

## Why the two implementations can pick different locations

Of the 5,200 pairs of winners, 2,411 sets are identical, 2,124 differ by a translation and 665 by central inversion followed by a possible translation. **Every disagreement preserves the ideal statistical symmetry.** The [geometry audit](symmetries.json) tests integer coordinates, before any conversion to wavelengths. It checks equality first, then translation, then inversion. The largest statistical cost in the tables is the loss from replacing one winning set with the other in the same numerical model. The last column restricts the draw comparison to identical sets.

The largest difference across implementations in a 1,000-draw mean for one geometry is 0.186799 bit/s/Hz. The statistical score itself differs more substantially from a sample mean. Taking the larger value across implementations, the maximum absolute gap between the average statistical score and the average realized rate at a single grid resolution is 0.345497 bit/s/Hz for four-antenna MRT and 5.843082 for four-antenna ZF, rounded to six decimals. With six antennas it is 0.254065 and 12.296413 respectively. The statistical approximations select locations. They do not predict the plotted ordinate exactly.

See the [ordered experiment](../finite/README.md) for a direct check of the sample optimum. Only the first geometry on each 3 × 3 grid was searched over all antenna orders with all channel draws. For other geometries and resolutions the search certifies the statistical winner subject to the [screening assumptions](PROOF.md). There is no claim of finite-sample optimality there.

## Replay

The offline checks reconstruct the comparisons and exercise the exact winner checks and independent receivers at selected geometries. No compiled helper is needed for them.

```sh
python -B test_sets.py
python -B symmetries.py
python -B grid_data.py 4 18 0
python -B grid_data.py 6 12 0
```

To repeat the search over all feasible sets for one geometry, compile the shared screening helper on an x86-64 machine with AVX2. For example, from this folder on Linux with Clang, choose new output paths.

```sh
clang -O3 -mavx2 -ffp-contract=off -fno-fast-math -fPIC -shared sets.c -o /tmp/sets.so
python -B grid_data.py 4 18 0 --library /tmp/sets.so
python -B prepare_case.py 6 5 0 /tmp/grid.json --library /tmp/sets.so
```

The first command writes a local library. The second recovers both sets of operands, runs the shared screen and checks both winning sets and tie counts with exact Python arithmetic. The third prepares the native finish for one geometry. Rates use the original one thousand draws. In MATLAB use

```matlab
result = replay_case('/tmp/grid.json')
```

The MATLAB routine checks the digest of its locally computed operands before using the shortlist. The first argument to [grid_model.m](grid_model.m) is the `job` member of that JSON object. If a different math library changes the operands, save the second return value of `grid_model` as plain hexadecimal text. Re-run `prepare_case.py` with `--wire` and its filename, writing to a fresh destination, before repeating the native check. Inspect `same_operands` to distinguish this local experiment from the released result.

The paired records begin at zero-based ordinal 208 for four antennas and 200 for six. Each ordinal is `100 × (D − 3) + geometry`. The `models-` files contain lossless corrections against the anchors in [models.py](models.py). There are up to twenty cases per four-antenna file and ten per six-antenna file.
