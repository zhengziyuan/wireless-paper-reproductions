# Ordered placements on one fixed draw bank

[Four-antenna results](summary-4.json) · [Six-antenna results](summary-6.json) · [Python](assignments.py) · [MATLAB](finite_arrays.m)

**给定第 0 组几何和 1,000 个散射样本，交换两根天线的位置也可能改变样本平均速率。** 本目录枚举 3 × 3 网格的全部有序放置，用来区分固定样本最优与统计目标最优。只有这一组做了有序穷举。

Both arrays use κ = 100, a 1 W budget and one fewer user than antennas. The nine sites are separated by more than half a wavelength. The four-antenna array has 126 possible sets and 24 assignments of the antennas per set. The six-antenna array has 84 sets and 720 assignments per set. Neither search groups translations, rotations or permutations together.

If the antenna ordering changed together with all its scattering rows, the rates would agree under the relabeling. Here the scattering rows stay fixed. A move changes the deterministic phases on those rows. This distinguishes the original statistical design from the best rate on the realized draws. The latter is a within-sample comparison and has no separate validation bank.

For each receiver let $x$ be the rate at the statistically selected set in increasing index order. Let $y$ be the highest sample mean found among all permutations of that set, and $z$ the highest sample mean over the entire grid. The table reports the ordering gain $y-x$ separately from the additional set gain $z-y$. All three quantities use the same 1,000 draws.

The four-antenna Python values reuse [the earlier ordered table](../lattice/ordered.json). MATLAB computes them independently. At six antennas both implementations evaluate the full ordered population. All means are stored by lexicographic antenna assignment, then by Python and MATLAB, then MRT and ZF. The four-antenna files each hold only their own language. The six-antenna page number gives the zero-based offset of its first row. Exact ties between equal computed means resolve to the first occurrence.

## Results on the shared draws

Each cell gives a mean or a difference in bit/s/Hz. The antenna list uses zero-based site IDs in antenna order.

| Antennas | Method | Statistical calculation | Initial order $x$ | Reordering $y-x$ | Changing sets $z-y$ | Ordered maximum $z$ | Best assignment |
|---:|---|---|---:|---:|---:|---:|---|
| 4 | MRT | Both | 12.911371 | 0.113921 | 0.020073 | 13.045365 | 6, 8, 3, 5 |
| 4 | ZF | Both | 21.917883 | 0.026893 | 0 | 21.944776 | 0, 3, 5, 2 |
| 6 | MRT | Python | 11.069791 | 0.031244 | 0 | 11.101035 | 2, 7, 4, 1, 8, 5 |
| 6 | MRT | MATLAB | 11.048126 | 0.052588 | 0.000322 | 11.101035 | 2, 7, 4, 1, 8, 5 |
| 6 | ZF | Both | 27.741546 | 0.049733 | 0 | 27.791279 | 1, 7, 5, 2, 8, 6 |

The four-antenna MRT maximum requires changing the set even after its order has been optimized. The six-antenna MRT result illustrates why we retain both statistical calculations. A translation takes MATLAB's choice `[0,1,3,4,6,7]` to Python's `[1,2,4,5,7,8]`. On the frozen draws the two searches agree on every ordered maximum. Across all 127,008 pairs of sample means the largest Python–MATLAB difference is below 4.62 × 10⁻¹⁴ bit/s/Hz. These are comparisons on the first geometry only. The [full grid study](../sets/README.md) uses statistical selection.

## Replay

From this directory, test every mean and recompute selected receivers with

```sh
python -B test_order.py
```

For the full six-antenna replay, use an unused file outside the repository.

```sh
python -B assignments.py 6 --all-draws --exchange /path/to/input.json
```

```matlab
q = finite_arrays('/path/to/input.json',0,60480);
```

For four antennas change 6 to 4 and the exclusive end to 3024. The MATLAB function also accepts a shorter half-open interval. The power error and ZF leakage maxima include every evaluated draw.
