# Separating placement quality from the tightness of a ZF bound

[中文推导](DERIVATION.zh.md) · [正交上界](ORTHOGONAL.zh.md) · [多起点扩展](MULTISTART.zh.md) · [550 paired results](paired.csv) · [Means and uncertainties](summary.csv) · [Work and residuals](budget.csv) · [Original comparison](../GUIDE.zh.md)

The question is whether a loose bound actually leads to a poor array. In one test at 30 dB, the mean physical rate at the saved mobile positions exceeds the original statistical lower bound by 12.49725 bit/s/Hz. Directly optimizing that physical rate from those positions adds only 0.000655 bit/s/Hz on average. Changing the starting array has a larger effect on some layouts. This is an additional experiment on the six-antenna part of Figure 7. The original Figure 7 data and the earlier matched-power controls remain available.

## Fixed conditions

Use 6 movable antennas, 5 users, 1 W, a rectangle of width 6 and height 4 wavelengths, and minimum spacing 0.5 wavelengths. All five streams get the same power in every realization, including on the fixed array. The interference-nulling directions react to the instantaneous channel. Positions use the geometry and channel law only. This convention isolates the effect of placement. [Adaptive power and maximum-ratio comparisons](../robust/README.md) are separate.

The [channel model](../channels.py) supplies the same 50 sets of folded directions and normalized path gains at each of 11 Rician factors from −20 to 30 dB. At 20 dB use the identical parameter key `p-100-30`. The 550 layout-factor pairs reuse 50 geometries. Averaging over scattering removes one type of sampling error. It does not give 550 independent layouts.

## From an inverse matrix to the rate

[DERIVATION.zh.md](DERIVATION.zh.md) derives the noncentral inverse moment, the rate formula and the differentiable versions used for placement. For standardized independent complex Gaussian scatter and $X=\sqrt{\kappa}A+Z$, let $Q_i$ be the projector orthogonal to columns other than $i$. Define $T_i=x_i^H Q_i x_i=1/[(X^HX)^{-1}]_{ii}$ and $\beta_i=P g_i/[M(1+\kappa)]$. Here $g_i$ is the noise-normalized path gain $b_i$ of the [main derivation](../theory/README.md). The latter uses $g_i$ for $P b_i$ instead. Count the transmit power only once. For $N>M$ the chain at a **fixed** feasible array is

$$
L_0 \le L_1 \le \sum_i\log_2\big(1+\beta_i/\mathbb E[T_i^{-1}]\big)
=L_* \le R = \sum_i\mathbb E\log_2(1+\beta_i T_i)
\le U.
$$

- `L0` is the original statistical lower bound. `L1` uses a rank-one comparison for each eigen-direction. [rician.py](rician.py) evaluates the exact mean inverse and the gradient of `Lstar`. Convexity of $\log_2(1+\beta/y)$ leaves a Jensen gap even with this exact mean.
- [projector.py](projector.py) integrates the scalar Laplace transform of each projected power. A finite sum of exponential integrals handles arbitrary rank and repeated eigenvalues. [rate_gradient.py](rate_gradient.py) differentiates the integral. [contour.py](contour.py) uses a shifted contour for the needed matrix moments and their derivatives. The algorithms know the distribution of the fast channels, without requiring the next realization.
- $U=\sum_i\log_2(1+\beta_i[d+N\kappa])$ with $d=N-M+1$. The mean projected scatter energy stays at $d$. Only the projected specular energy is relaxed to its full value $N\kappa$ before applying the logarithmic bound. The [orthogonal and aperture limits](ORTHOGONAL.zh.md) retain the random projection and yield tighter comparisons.
- In the weak line-of-sight limit, the first placement-dependent term in the physical rate scales as $\kappa^2$. [limits.py](limits.py) uses its coefficient to find one common array before the factor sweep. [strong.py](strong.py) checks both the full-rank Jensen correction and the separate limits for exactly dependent columns.

![Rate and bound differences](bounds.svg)

## What can be attributed to fast fading?

`placement` in [paired.csv](paired.csv) is the integrated rate difference between the saved mobile design and the fixed lattice. `short` uses the ten recovered channel draws. `physical` uses 1,000 new complex Gaussian draws for each layout. `aligned` uses the [common unitary coordinates](../robust/canonical.py) on those new draws. Each pair of alternatives has the same marginal law in the two 1,000-draw tests.

| Factor | Archived 10 | Fresh 1,000 | Rotated 1,000 | Integrated | Raw conditional SE | Rotated conditional SE |
|---:|---:|---:|---:|---:|---:|---:|
| −20 dB | 0.008446 | −0.004197 | 0.001085 | 0.000697 | 0.007786 | 0.003258 |
| −15 dB | 0.042737 | 0.001663 | 0.008437 | 0.006802 | 0.012503 | 0.005611 |
| −10 dB | 0.246712 | 0.037135 | 0.060258 | 0.063575 | 0.018040 | 0.009246 |
| 0 dB | 3.082669 | 2.979568 | 2.989307 | 2.993267 | 0.023026 | 0.016975 |

All values use bit/s/Hz. With the layouts fixed, let $s_j$ be the sample standard deviation of the paired differences across $D$ fresh draws on layout $j$. The last two columns are $\sqrt{\sum_j s_j^2/D}/50$. For comparison, the standard error across the 50 **integrated** layout differences at −20 dB is 0.000045. The maximum absolute discrepancy of the two fresh estimates over the 11 factors, in their respective conditional standard errors, is 1.466 and 1.426. These are descriptive checks on repeated geometries.

![Sampling error of mobile minus fixed](sampling.svg)

## Which positions are being compared?

| Key | Start | What was optimized |
|---|---|---|
| `fixed` | Half-wavelength 2 × 3 lattice | No movement |
| `original` | [Saved joint optimization](../contacts.py) with the accepted contact corrections | $L_0$ |
| `repeat` | `original` | One more solve of $L_0$ |
| `inverse` | `original` | $L_*$ |
| `rate` | `original` | Integrated sum rate $R$ |
| `common` | `fixed` | Weak-factor weighted column correlations, once per layout |
| `lattice` | `fixed` | $R$, with the objective centered at its initial value |
| `warm` | `common` | The same centered $R$ |

[Sweep](sweep.py) and [frame](frame.py) both invoke [the joint constrained optimizer](../accelerate.py). Each call has an iteration limit of 320 and an SLSQP tolerance of $10^{-12}$. Centering uses $(R-R_{\rm start})/\min(1,\kappa^2)$ to preserve useful resolution at low factors. Feasibility, the acceptance comparison, the solver's status and the physical-rate gradient are checked separately. Reported rate differences always use unscaled physical units. There is no assertion that the objective is concave in positions.

![Paired intervals for four placement comparisons](starts.svg)

The following table shows changes from the same saved mobile design. The final column selects the best integrated rate of the eight alternatives separately on each layout. This is a larger search budget. Each displayed uncertainty is one paired standard error over 50 layouts.

| Factor | $L_*$ search | Direct $R$ search | Best of eight |
|---:|---:|---:|---:|
| 0 dB | 0.00423 ± 0.00255 | 0.00185 ± 0.00083 | 0.09483 ± 0.02546 |
| 5 dB | 0.02032 ± 0.01657 | 0.04052 ± 0.03624 | 0.14543 ± 0.05022 |
| 10 dB | 0.01331 ± 0.00734 | 0.01194 ± 0.00724 | 0.28956 ± 0.07857 |
| 20 dB | 0.00143 ± 0.00079 | 0.00146 ± 0.00081 | 0.18272 ± 0.05763 |
| 30 dB | 0.00065 ± 0.00048 | 0.00066 ± 0.00048 | 0.12553 ± 0.05009 |

At 5 dB, direct refinement gains 1.81278 on layout 45 (zero-based). Its median gain across all 50 layouts is 0.000096, and the mean of the other 49 is 0.00435. That unusually large improvement is included in the reported mean. At 10 dB the median of the best-of-eight gains is 0.00341. In 22 of those 50 layouts a design beats the direct refinement by more than $10^{-7}$. Over all 550 pairs a direct search improves on `original` in 388 cases by this threshold. The eight-way search improves on it in 426 and beats the direct search in 196. This comparison prices the effect of more starts. It gives no global guarantee.

![Rate gain and count of improved user layouts](choices.svg)

## Accounting for work and accuracy

- The local solver reported 956 function evaluations for `repeat`, 9,586 for `inverse`, 9,836 for `rate`, 25,801 for `lattice` and 15,645 for `warm`. The common positions require 2,447 surrogate evaluations. In [budget.csv](budget.csv) that same cost is repeated in every level row to describe a standalone level. Count it only once for the full study. Counts use SLSQP's `nfev`, excluding setup, rescoring and checks. A surrogate call and a physical-rate call have different costs.
- At each retained position, fit nonnegative reactions using constraints within $10^{-7}$ of active. Require both an infinity-norm stationarity residual and complementarity at most $10^{-4}$ for `rate_pass`. Of 550 pairs, 144 saved positions and 236 positions optimized for $L_*$ pass this physical test. All 550 positions in each of `rate`, `lattice` and `warm` pass. This test concerns a local first-order condition. `solver_pass` concerns the objective actually passed to SLSQP. A layout held fixed for the experiment need not be stationary when movement is allowed.
- Use order 48 for optimization, the order-72 finite-sum calculation for scoring, and a refined order-96 contour for the independent check. Across 4,400 designs the largest changes from the reported rate at the two contour settings were below $4.7\times10^{-11}$ bit/s/Hz. The smallest constraint slack was above $-1.6\times10^{-11}$, using squared distances and linear box margins. These are observed differences on this bank. They are not worst-case error bounds.
- [check_average.m](check_average.m) uses an independent matrix exponential for the inverse moment and MATLAB projection quadrature. It also verifies the recovered sample scores of the first five alternatives. Across the 2,750 positions of that experiment and 1,650 geometry-only positions, the largest discrepancy in integrated rate was below $3.7\times10^{-11}$ bit/s/Hz. The [native summaries](native/) report checks separately. MATLAB scores the stored positions. Both position searches used Python.
- [Numerical controls](reference.json) cover central channels, repeated and zero eigenvalues, inverse moments from two integrals and derivatives. The coarse contour gave a worst gradient discrepancy near $2.1\times10^{-8}$ on one repeated-root control. The retained rule reduces this discrepancy below $1.8\times10^{-14}$ on those matrix tests. [Weak-factor checks](checks-series.json) and [high-factor checks](checks-strong.json) include independent limiting values.

## Reproduce

Use the [replay environment](../../../RUN.md) from this directory. A quick test at 5 dB includes the largest same-start gain.

```sh
python -B sweep.py --db 5 --first 45 --stop 46
python -B frame.py --first 0 --stop 1
python -B comparison.py
python -B gains.py
```

To rebuild all results, choose a new output directory outside this folder. Each step can be split using `--first` and `--stop` as zero-based, half-open indices. For `saved` these index the 11 levels. For `array` they index the 50 layouts. The last command reads the completed states, checks the existing matched-sample controls and writes three tables and four figures. The input positions for `saved` can also be regenerated in the [original study](../regeneration/README.md).

```sh
python -B rebuild_positions.py saved ../fresh-inverse
python -B rebuild_positions.py array ../fresh-inverse
python -B rebuild_positions.py report ../fresh-inverse
```

Run `check_average()` and `check_average(0:10,50,[],true)` in MATLAB from this directory to rescore the published states. The additional [geometry-only search and bounds](MULTISTART.zh.md) have their own entry points.

## Independent numerical rebuild

We reran the complete input-driven workflows in separate working directories, checking only after the runs. The saved-position branch uses prior positions as its stated starts. Both geometry-only searches and the two ceiling panels read just the user geometry. We regenerated 11 saved-position result groups, 50 sets of geometry-based positions, 100 multi-start solutions and two window-bound records. All 163 numerical records matched. The combined nine CSVs and seven SVGs matched byte for byte on the recorded stack. The sample controls are inputs at the final comparison step. No SVG, EPS or PDF supplies any ordinate.

The [aperture study](aperture/README.md) adds a one-start method and a bound that uses a common set of physical antenna positions. The numerical boundary tests in [check_edges.py](check_edges.py) are separate from the finite-factor experiments.

## 中文导读

1. [A1–A14](DERIVATION.zh.md)给出独立散射下的逆 Gram 均值、与真实遍历速率的关系、角度和位置求导以及两个极限。先看[每档汇总](summary.csv)，再查[布局配对](paired.csv)。下界变紧与阵形变好是两个不同的量。
2. [B1–B7](ORTHOGONAL.zh.md)从正交视距列开始，在固定窗口和最小间距下逐步收紧等功率上界。[双准则多起点](MULTISTART.zh.md)分别统计增加搜索量和改变精修目标的效果。
3. [C1–C7](aperture/DERIVATION.zh.md)进一步把所有用户放进同一孔径，给出随机投影的分布比较、共同位置的上界和逐根交换的阵形构造。条件与上述等功率试验一致。

