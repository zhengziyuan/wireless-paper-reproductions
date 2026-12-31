# How many requested channels can support the protected users?

[Per-panel results](results.json) · [Channel generation](sources_axis.py) · [Python](axis_limits.py) · [MATLAB](check_axis.m) · [Rate-bound derivation](../BOUNDS.md)

At three hotspot users and a 10 dB satellite Rician factor, **channel 392 alone rules out a feasible 1,000-channel sweep** in the stated reconstruction. The 13 protected users need at least 357.4039 W even before serving a hotspot user. The satellite has 100 W. See the zero-based entry in [the three-user table](limits-3-10.json).

We tested 29 settings of 1,000 channels each. Seven settings have at least one infeasible draw. For those settings the full mean, comparison and plotted bound are absent. The evidence retains the actual indices and power intervals. No draws were discarded, replaced or given a zero rate.

| Chapter panel | Settings | Draws ruled out | Readings with full-bank bounds | Readings above those bounds |
|---|---:|---:|---:|---:|
| 4a, 10 dB | 6 | 1 | 25 of 30 | 19 |
| 4b, 20 dB | 6 | 0 | 30 of 30 | 20 |
| 8a, six hotspot users | 9 | 177 | 30 of 45 | 27 |
| 8b, one hotspot user | 8 | 340 | 25 of 40 | 12 |
| **Total** | **29** | **518** | **110 of 145** | **78** |

The remaining 32 comparisons with bounds are inconclusive. A reading below an upper bound can still differ from the value a particular algorithm achieves. These calculations use the Python PCG64 channels. MATLAB independently reconstructs those same channels from the shared normal inputs. The six-user runs at [10 dB](../factor-ten/README.md) and [20 dB](../README.md) have individual stopping records. The [two label assignments](../factor-ten/README.md) for Figure 7 use the same 2,000 channels per language.

![Upper bounds and readings by user count at 10 and 20 dB](users.svg)

![Rician sweeps for six hotspot users and one hotspot user](rician.svg)

## Shared point in Figure 9

At six hotspot users and 12 dB the 28,000-element setting has [1,000 returns in each language](../../hotspot-fig9-20261229/aperture/README.md). We use them once for both comparisons. The readings for Figures 8a and 9 have disjoint uncertainty intervals on three of the five curves.

## Where the constraints fail

| Hotspot users | Protected users | 0 dB | 3 dB | 6 dB | 9 dB and higher in Figure 8 |
|---|---:|---:|---:|---:|---:|
| Six | 10 | [101](limits-6-0.json) | [63](limits-6-3.json) | [13](limits-6-6.json) | 0 |
| One | 15 | [209](limits-1-0.json) | [108](limits-1-3.json) | [23](limits-1-6.json) | 0 |

Each cell counts infeasible draws out of 1,000 at the indicated satellite factor. For Figure 8a the final point is 24 dB. For Figure 8b it is 21 dB. The 8b legend repeats AO20. Regardless of whether the last curve uses AO20 or AO100, the same arbitrary-phase bound applies.

A single hotspot user is at the origin. For two to six, the positions form a regular polygon on a 10 m circle. Each additional hotspot user replaces one protected user. The ground factor stays at 0 dB, the protected SINR at +3 dB and the area at 28,000 elements per subsurface. The [remaining parameters](../configuration.json) are unchanged. A fresh generator boundary list for each user count accounts for all 200 sets of 1,000 Gaussian proposals per channel, even after early stops. Different Rician factors at the same count share standard normals.
## Two tests for every new channel

For each of the 27 new settings, the `protected` array stores a lower and an upper estimate in watts. We also reuse the [six-user 12 and 20 dB results](../bounds.json) at the largest aperture. All their original residual budgets are positive. That check alone cannot establish feasibility.

1. The lower bound uses the [nonnegative prices](../ceiling.py) and checks every dual matrix for positive semidefiniteness. Their sum lower-bounds protected transmit power even at the relaxed SINR $10^{0.3}-10^{-5}$. A lower bound greater than $100+10^{-5}$ W excludes all possible phases and precoders. The smallest excluded value was 100.08030 W.
2. A constructive upper estimate uses normalized directions $u_j$ proportional to $S^{-1}g_j^H$ for each protected row $g_j$, with $S=I+\sum_j \nu_j g_j^H g_j$. Define $F_{ij}=|g_i u_j|^2$. For $\gamma=10^{0.3}+10^{-9}$, solve $[(1+1/\gamma)\operatorname{diag}(F_{11},\ldots,F_{KK})-F]p=\mathbf{1}$. Check positivity, the power of the actual beams $\sqrt{p_j}u_j$ and every achieved SINR. The largest such power among admitted new draws was 99.91204 W or less.

The two tests agree on every new draw. If they leave a draw undecided the code stops. A protected-only solution makes no claim about hotspot performance, initialization or optimizer convergence. The first attempt to compute the sweep stopped on a negative residual budget. The two-sided classification keeps these failures explicit.

For remaining draws the bounds cover no RIS, the sampled random phase, and any unit-modulus phase. `limits` has one row per channel and `null` for every infeasible one. `subset` is a diagnostic average on the surviving rows only. `means` alone is eligible for source comparisons. Each comparison includes the original four-pixel allowance and a $10^{-7}$ bit/s/Hz cushion. For the 27 new settings the two implementations differ by at most $1.28\times10^{-11}$ W on the protection tests and $6.07\times10^{-13}$ bit/s/Hz on the rate bounds.

Figure 7 has two label assignments. Under the file labels all four annotated means per panel exceed the corresponding mean-rate bounds divided by six. Using the subcaptions gives one of four in 7a and four of four in 7b. The comparisons include 0.005 bit/s/Hz for rounding. This check cannot resolve which label was intended.

## Verification

Run the [standard environment](../../../../README.md) from this directory.

```sh
python -B test_axis.py
python -B axis_report.py
python -B axis_report.py --users 3 --mat exchange
```

The last command recalculates both 1,000-channel settings at three hotspot users and writes three exchange files to a new directory. Choose any count from 1 to 6. Add `--regenerate` to reconstruct the full random streams, including unused Gaussian suffixes. Then in MATLAB run

```matlab
for j = [0,400,800]
    disp(check_axis(fullfile('exchange',sprintf('axis-3-%d.mat',j))))
end
```

The three files split a single bank at indices 400 and 800. For six users the exchange only includes the nine new settings. The two reused points have [separate MATLAB checks](../BOUNDS.md).

**中文。** 图 4 与图 8 共 29 个设置，每个设置 1,000 组。双语言对同一批重建信道核算，发现 518 组只保障受保护用户就超出 100 W，涉及 7 个设置。这 7 个设置保留全部索引，整组均值留空。其余 22 个设置共有 110 个可比较读数，其中 78 个超过对应上界。结论限于所列信道与约束，不能代替优化器的实跑结果。

