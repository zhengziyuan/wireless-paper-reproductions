
# Figure 19 · Statistical design on a finite grid

This page documents the first set of recovered results. The [complete statistical rankings](../sets/README.md) include these cases, the remaining four-antenna grids and Figure 20. The [ordered comparisons](../finite/README.md) now cover both array sizes in both languages.

[Checks and source differences](summary.json) · [Why the bounds work](INTEGER.md) · [Ordered sample control](ordered.json) · [Reference axes](../models/README.md) · [Coverage](../../../../coverage/README.md)

**原文的搜索目标未能还原。** 这里先按统计公式排名，选定阵列后用固定的 1,000 个样本评价。Python 的 D = 3–9 共 700 组已核验，MATLAB 在 D = 3、4 各 100 组，D = 5 仅有前 8 组。每组都能复算所有可行四点集的排序。另用已有的 D = 3 第 0 组实验核对全部 3,024 种有序排列，证实按统计目标选出的阵列与按固定样本均值选出的阵列有差异。

![Grid means and paired geometry differences](comparison.svg)

## What was measured

For N = 4, M = 3, use a square from −1.6 to +1.6 wavelengths on each axis, 0.5 minimum separation, 1 W and linear κ = 100. D counts points on each axis including both endpoints. The same geometry and ordered block of 1,000 complex scattering draws recur across D. Each complete plotted mean averages 100 geometries. The reported standard error is across those 100 means. The author inputs and the exact historical ranking protocol are unavailable.

| Check | Python | MATLAB |
|---|---:|---:|
| Grid settings with 100 geometries | 7 of 16 | 2 of 16 |
| Geometries with two confirmed grid choices | 700 of 1,600 | 208 of 1,600 |
| Feasible four-sets covered per scheme | 199,038,800 | 295,800 |
| MRT and ZF sample rates checked at grid winners | 1,400,000 | 416,000 |
| Largest per-draw error at the same array | 2.07 × 10⁻¹³ | 1.21 × 10⁻¹³ |
| Largest difference of a complete grid mean from the article | 2.191599 | 2.191623 |
| Extra coordinate checks on continuous designs | 123,952 | 123,952 |

All rate differences are in bit/s/Hz. The reconstructed continuous SCA comparators are 2.660373 below the source for MRT and 2.177138 below for ZF. Each comparator uses the entire 100-geometry population once. There are 200,000 continuous-array rates per implementation. The fixed-array reference digests at the same geometry match [the three Figure 10 checks](../AREA.md#figure-10) for all 300,000 stored rates per language. The comparison excludes incomplete settings from the maximum and from the lines.

## Why different coordinates can have almost equal objectives

We verified the global maximum of each implementation's frozen statistical model over all feasible four-sets. There are 208 shared geometries. For each method the languages choose different sets on 41 of them. Evaluating either choice on the other model costs at most 3.89 × 10⁻¹⁴ bit/s/Hz in statistical objective. Small differences in the stored phasors and input rounding can matter when candidates are this close.

The same scattering rows remain tied to the same antenna indices when evaluating the selected arrays. The largest differences between the resulting geometry means are 0.186799 for MRT and 0.022826 for ZF. The largest individual draw difference is 10.064420. When the indices agree, the rate difference at any draw is at most 2.10 × 10⁻¹³. No indices were swapped to bring the curves closer.

The historical Python experiment for D = 3, geometry 0 also searched the **ordered** finite-sample objective. All 9 × 8 × 7 × 6 placements were independently evaluated on the same 1,000 draws for both methods. The ranking formula changes the decision.

| Scheme | Choice by statistical objective | Its sample mean | Choice by sample mean | Its sample mean |
|---|---|---:|---|---:|
| MRT | 0, 2, 3, 5 | 12.911371 | 6, 8, 3, 5 | 13.045365 |
| ZF | 0, 2, 3, 5 | 21.917883 | 0, 3, 5, 2 | 21.944776 |

For ZF these are different permutations of one set. This control applies only to the indicated geometry. It cannot establish a fixed-sample optimum for the other cases.

## Provenance and recovery

* The older Python producer closed 649 records. Its independent checker accepted 500. It rejected 149 when some cuts had zero feasible completions. Six had later evidence accepting the exact count zero. For the other 143, including a previous timeout, a separate exhaustive partition covers 103,634,484 feasible sets per method. The earlier negative decisions remain part of the history.
* Two path gains on this machine differed from those used in the older Python run. At geometry indices 50 and 78 the second gain differs by two and one binary64 spacings, respectively. [The decoder](old_gain.py) isolates the missing factor algebraically from the exact, already closed D = 3 ZF product. It accepts only a unique lossless one-coordinate solution. [The evidence](gains.json) keeps both inputs. All operand identities and exact products matched across D = 3–8 and both methods, including the held-out D = 8 records. No article value was used.
* In the interrupted D = 9 geometry 49, the MRT result had closed and the ZF search was incomplete. We preserved the MRT samples and checked the partial ZF incumbent independently against every feasible set. It remained the winner. The remaining 50 geometries were solved with the same statistical objective. Final sample evaluation used the original receiver equations and an independent QR calculation.
* The 208 MATLAB histories terminate before the next interrupted case at D = 5, geometry 8. All 208 have native statistical and sample records. Independent verification of those records runs in Python. The package contains rounded inputs for the separate models, so checking these results requires no MATLAB installation. Each of the 908 grid rows has a second exact ranking check on the archived model.

## Run from here

Use the [replay dependencies](../../../../README.md). The default tests cover every summary, a complete rational enumeration of the smallest grid, examples from both models, the recovery boundary, negative controls and selected full-size sample checks.

```sh
python -B test_lattice.py
python -B chart.py
python -B panel.py --ordinal 100
python -B panel.py --all
python -B ordered.py --all-draws
python -B solve.py 9 49 --frozen
```

`panel.py --all` recomputes both rankings at every stored geometry and evaluates each winner on all 1,000 channel draws. `ordered.py --all-draws` performs the separate 6,048,000-rate check. `solve.py` can regenerate a model from the disclosed random input without `--frozen`. Library and machine differences can affect which nearly equal array wins. For a deterministic replay, use the frozen values.

All indices start at zero. The ordinal is `100 × (D − 3) + geometry`. Each `points-NNN.json` page contains 20 ordered records of indices, diagnostics and receiver means. Each `waves-NNN.json` page holds matching primitive arrays. The four fields per language are the axis, path gains, Rician amplitude factors and one row per grid point. Each row gives real and imaginary parts for MRT user pairs (0,1), (0,2), (1,2) followed by the three ZF line-of-sight phasors. A full test reconstructs the complex arrays, candidate bounds and exact products. Unordered quadruples always have increasing indices. In `ordered.json` the rows follow lexicographic permutations of four indices from 0 through 8.
