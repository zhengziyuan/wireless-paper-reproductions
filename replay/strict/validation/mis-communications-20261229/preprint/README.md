# What can the two layers achieve?

**在文中给定的行列坐标下，预印本图 9 有 8 个读数、图 10 有 11 个读数高于计算上界。** 图 10 最左端的三个一维阵列读数都是约 40.96。逐一考察所有合法位移对，两名用户的最优值分别是 35.62844、25.50436、19.38052。若把行列互换，两端用户的相位响应完全相同，三者都可以达到 40.96。这能解释部分图文差异，尚不能确定作者程序中的坐标约定。

[Preprint v1, pages 10–12](https://arxiv.org/pdf/2412.19071v1#page=10) · [Derivation](PROOF.md) · [Source readings](references.json) · [Numerical checks](assessment.json) · [Journal-version records](../README.md)

The first preprint numbers these five figures 6 through 10. The project's journal catalogue numbers the associated settings 7 through 11. We keep the preprint readings separate. In particular, later captions, curves and experimental settings could have changed. The horizontal axis in the heatmaps is the number of columns of MS 2, and the vertical axis is its number of rows, increasing from the bottom. All powers here are linear SNR. Figure 10's axis says SNR while its caption says SINR. The model uses one scheduled direction at a time.

## Two users at −60° and +60°

For a particular pair of placements, each moving element connects two sites. These connections form paths. A phase product on each path constrains the two fields, leaving a single relative angle to maximize. The [proof](PROOF.md) gives both the upper bound and the phases that attain it. The two programs checked 17,033 ordered offset pairs over nine layouts, including equal offsets and every allowed last position. They agree within 1.14 × 10⁻¹³. A direct evaluation of the [feasible phases](two.json) also checks 722 powers against [MATLAB](two-native.json), with maximum difference below 7.11 × 10⁻¹⁴.

| MS 1 | MS 2 | Legal offsets | v1 Fig. 10 | Attainable maximum | After swapping axes |
|---|---|---:|---:|---:|---:|
| 1 × 64 | 1 × 36 | 29 | 40.96005 | 35.62844 | 40.96000 |
| 1 × 64 | 1 × 16 | 49 | 40.96005 | 25.50436 | 40.96000 |
| 1 × 64 | 1 × 4 | 61 | 40.96005 | 19.38052 | 40.96000 |
| 8 × 8 | 6 × 6 | 9 | 36.71473 | 37.89734 | Same layout |
| 8 × 8 | 4 × 4 | 25 | 27.80481 | 28.71250 | Same layout |
| 8 × 8 | 2 × 2 | 49 | 20.64332 | 20.64329 | Same layout |

The 0.00005 difference at 40.96 is within the graphic precision of 0.000151. With a single column, the response depends only on the cosine of the azimuth. Both extreme users then see the same phases. A stationary beam reaches the coherent limit of 0.01 × 64². This interpretation also accounts for the need to exchange axes in the two-element case. Conclusions about author intent would require the original code or an explicit coordinate convention.

![Comparison with two-user and weighted power bounds](model.svg)

The independent optimization records use the **printed 1 × 64 geometry**. They are left intact. The 6,000 MIS starts at the first setting have a highest score of 35.624058, which is 0.004382 below the maximum. That start, 4,869, missed an earlier stop. The best start passing all recorded stops is 1,534 at 34.774462. The next setting has 1,726 MIS starts, with a highest score of 25.482643 and a best passing score of 25.412625. The common stationary maximum is 16.861003. All 15,452 recorded MIS and SMS scores respect the bounds. These two-user calculations add no optimizer starts.

## More users and the element budget

The [124 normalized weight pairs](weights.json) apply to the stationary phase vector. Each gives a checkable inequality for all phases. A translation can alter at most N sites. For a full-size second layer the field is again stationary. A direct singular value check agrees with [native eigenvalues](native-limits.json) within 7.11 × 10⁻¹⁴. The auxiliary search for weights reached its iteration limit in 280 of 620 stages. Its optimality is unnecessary for the inequality. We report the original exits.

* **Figure 9.** All eight excesses occur at full overlap in scheme 2. They involve 4 × 8 and 5 × 10 at K = 8, 16 and 32, and 6 × 12 at K = 16 and 32. For example, 7.45102 at 6 × 12 and K = 16 exceeds 6.12715. Swapping rows and columns leaves all 108 readings below the resulting ceilings. This is a necessary test. It does not supply the optimizing phases.
* **Figure 10.** The eleven excesses involve the one-dimensional curves. They cover all eight K values with four moving elements, K = 2 and 4 with sixteen, and K = 2 with thirty-six. The three square designs stay within the bounds. At K greater than two, feasibility below the bound is unresolved.
* **Figure 8.** The full-size cell in each heatmap is 1.00. At M = 36, 64 and 100 respectively, 0, 26 and 52 cells increase by more than the printed rounding interval across at least one of the two successive changes of K. A trend averaged over a heatmap need not hold at each cell.

## Does the same setting have a common reference value?

For 8 × 8 with square MS 2, divide the absolute reading in Figure 10 by the gain in Figure 8. A shared MIS result and shared normalization would imply the same stationary reference at fixed K. The intervals include both coordinate and two-decimal label rounding.

| K | Fig. 9, N = 0 | Implied by 6 × 6 | Implied by 4 × 4 | Implied by 2 × 2 |
|---|---:|---:|---:|---:|
| 8 | 5.9592 | 6.350–6.379 | 6.086–6.117 | 5.973–6.012 |
| 16 | 5.3620 | 6.411–6.446 | 5.658–5.689 | 5.299–5.332 |

The intervals in either row are disjoint. Different initializations or separately obtained local optima could produce different readings. We do not use these ratios as simulation inputs. The maximum plotted improvement over the N = 0 point in Figure 9 is about 50.24% at total 64 and K = 16. The peak at total 144 and K = 8 occurs at N = 24. Eight other peaks occur at the first positive N.

## Beam patterns and replay

Figure 6 matches the corrected two-element design at all 1,080 angular ordinates within the predeclared 10⁻⁵. Figure 7 has 1,435 of 1,800 differences beyond that threshold per language. Only the stationary curve is fully within tolerance. All five Figure 7 traces agree with the later stored numerical readings within 5.03 × 10⁻⁷.

Run from this folder. The first two commands work offline. The third regenerates every pair bound. The last command takes an independently obtained copy of the versioned preprint.

```sh
python -B test_panels.py
python -B panels.py
python -B pair_users.py --rebuild
python -B read_axes.py path/to/2412.19071v1.pdf
```

The optional PDF reader needs `pypdf`. It verifies the document digest, page and form order, tick values, stroke colors, dashes and abscissas. The allowance for a line ordinate is 0.01 form units converted to axis units. The beam comparison retains the prior 10⁻⁵ criterion. The [source reader](read_axes.py) extracts 2,880 angular ordinates, 600 printed heatmap cells, 108 allocations and 48 user settings.

```matlab
pairs = two_directions();
bounds = weighted_limits();
```

[Tests](test_panels.py) cover coincident offsets, an overlapping chain, a uniform angle grid, a numerical gradient check and corrupted inputs. The exact two-user witnesses and the bounds supplement the [existing optimization runs](../README.md#unfinished-scans). They cannot establish convergence of the unobserved starts or restore unavailable measurements.
