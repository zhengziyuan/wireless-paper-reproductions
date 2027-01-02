# One set of beams across a range of possible spacings

[中文结论](#中文结论) · [推导 G1–G6](DERIVATION.zh.md) · [Power brackets](curve.csv) · [Transition witnesses](thresholds.csv) · [Two-point controls](ends.csv) · [Known spacing](../README.md)

**A setting that works after calibration can fail when the transmitter has to commit beforehand.** The preceding [spacing study](../METHOD.md) selected nominal phase-centre separations of 500 and 950 mm. Keep that choice. Model one unknown offset common to the horizontal and vertical pitch of the 4 × 4 array. Use one complex beam for each of the 15 protected receivers, with fixed power fractions. Require a +3 dB statistical SINR for each receiver, at every spacing in the interval. The power budget is 100 W.

| Design centre | Half-width admitted, mm | Sufficient W there | Half-width excluded, mm | Necessary W there |
|---|---:|---:|---:|---:|
| 500 mm | 15.54693603515625 | 99.99755 | 15.54699707031250 | 100.00047 |
| 950 mm | 43.13836669921875 | 99.99979 | 43.13842773437500 | 100.00104 |

Each row gives **two different uncertainty intervals**. A programmed set of beams covers the narrower one. Receiver prices exclude any common command at the wider one. Because any wider uncertainty set contains every narrower one with the same centre, these two witnesses bracket the maximum tolerable half-width. The small numerical gaps measure the resolution of the search. They do not describe the precision of an antenna assembly.

![Power needed for one set of beams and the loss from testing only the extremes](fixed.svg)

## What changes, what stays fixed

- Use the reconstructed Case 13 coordinates, array size, carrier wavelength, aperture pattern, noise, diffuse variance and line-of-sight power. The protected links receive no reflected field. Mute the hotspot beam. An exclusion here rules out simultaneous hotspot traffic under these constraints. An admission only establishes service for the protected users.
- The original 200 mm setting still fails at the centre, even for fully recalibrated transmit weights. The added centres are a design comparison. The effective aperture diameter in the model is 500 mm. Pitches below that may imply overlap for separate physical apertures. Mutual coupling, blockage and independent element errors lie outside this test.
- The criterion is a ratio of **mean powers** at each spacing. A guarantee over pitch is distinct from a guarantee over fading. See the separate [outage experiment](../../RELIABILITY.md).
- Commands and bounds come from the physical parameters. Reference figures, timings and saved rates are excluded from the optimization.

## How the comparisons work

**Reusing the centre command.** Hold the beam directions and relative powers of the centre-only minimum-power design. Rescale total power if possible. For 500 ± 10 mm, those weights reach a worst-case SINR of about 1.59714 at 100 W. At a tested spacing the desired power divided by the threshold is already below the interference, so raising all powers proportionally cannot repair the loss. Reoptimizing for this interval gives a sufficient total power of 20.70453 W. For 950 ± 40 mm the corresponding new bracket is 52.90140 to 52.90182 W. The [cost table](curve.csv) uses empty centre-power fields where proportional scaling fails. Its `nominal_margin_lower` is a full-interval bound and `nominal_margin_sample` is a tested value. The first is used to admit designs, the second can exclude them.

**Checking only the two extremes.** A second control optimizes the worst SINR at the interval endpoints subject to 100 W. Mix the two covariances separately for each receiver. A dual eigenvalue test bounds what any endpoint-only design could achieve. Reuse the exact same commands in the interior.

| Pitch range | Linear SINR at the worse endpoint | Upper bound for the endpoint problem | Interior example, mm | Linear SINR there |
|---|---:|---:|---:|---:|
| 475–525 mm | 2.072825 | 2.072833 | 505.85327 | 0.05104 |
| 900–1,000 mm | 2.219245 | 2.219251 | 948.03467 | 0.00818 |

Both endpoint problems clear $10^{0.3}\simeq 1.99526$. The interior examples disqualify these commands. A separate weighted test excludes **every** common set of beams at 100 W. At 900–1,000 mm the upper bound on the interference-adjusted margin is negative. Even unbounded finite power cannot produce the requested simultaneous protection throughout that interval with fixed beams. See [the two tests](ends.csv) and [the actual phase and power commands](controls.json).

**Searching the whole interval.** Write the margin at receiver $i$ for unit total power as desired power divided by the target minus total interference. With unit noise the minimum margin must reach $1/P$. The best possible value is bounded above using nonnegative prices on receiver/spacing pairs. Take the principal eigenvector for each stream as a trial direction, then solve the corresponding power inequalities. To evaluate this physical solution, subdivide the interval and bound the interpolation error of each user's covariance matrix between nodes. When the bounds disagree, add a tested adverse receiver/spacing pair and solve again. All 21 cases have positive margins and an inverse-power gap below $2\times10^{-7}$ per watt. Invert the endpoints before comparing power in watts. The figure shows sufficient powers, with the corresponding lower ends of the brackets.

**A numerical correction to the new search.** An initial unnormalized barrier method used the sum of prices directly. In a trial, Cholesky factorization accepted a step for which an independent eigensolve put the smallest eigenvalue just below zero. The program shrinks the prices toward the identity and checks the slacks again. This makes the bound usable, but need not give good directions. At 500 ± 15 mm six barrier levels reached their iteration limits. The first lower bound was 38.58 W and the recovered design required about 3,992 W. Normalizing the prices, solving for the inverse-power margin and checking every interval reduced the bracket to 78.28099–78.28109 W. The initial search and its unresolved power recoveries remain in the [diagnostic table](prices.csv). These are diagnostics of this extension.

## Reproduce and verify

Install the [base dependencies](../../../../requirements.txt) and run in this directory. Single-threaded linear algebra is recommended. Pick a new destination.

```sh
python -B rerun.py fresh
python -B audit_commands.py
python -B robustness_plot.py
```

The first command solves the 21 power problems and both threshold searches. It also evaluates the centre and endpoint-only controls, retains the original price method at four settings and checks analytical derivatives. Each [threshold record](radius-950.json) stores the actual commands and prices for the final two cases, plus the decisions and bounds used during bisection. A width search can stop at the first valid one-sided certificate. The second command checks all submitted witnesses, covariances, continuous power inequalities and printed tables without trusting the iteration exits. The third verifies that rendering from the tables reproduces the released figure. If a future numerical library follows a different path, compare the physically verified bounds before comparing vertices or iteration counts.

The independent MATLAB entry point is `r = check_fixed()` or `r = check_fixed('fresh')`. It uses a second curvature estimate and computes each received power from a field vector and a separate diffuse diagonal. It also tests the price inequalities with Cholesky factorizations. On the [reference run](native.json) it checked 6,552 pitch node visits and 27 sets of normalized price inequalities. The largest absolute difference in evaluated SINR was below $1.29\times10^{-14}$. These are double-precision numerical results. The MATLAB check does not run the price optimizer.

A separate fresh solve using the recovered inputs produced the same five JSON records, four CSVs and SVG byte for byte in the reference environment. The comparison was made only after solving, auditing and generating all ten files. The computation took approximately 100 seconds. Timing is machine-specific.

## 中文结论

如果只知道间距范围，发射机不能先得到真实间距再选波束。对 500 mm 和 950 mm 两个设计中心，15 名受保护用户同时满足统计 +3 dB 的最大对称半宽分别约为 **15.547 mm** 和 **43.138 mm**。这是原 case 13 的附加设计实验，原 200 mm 配置仍不可行。

对只看端点的设计，左右两端都达标也可能漏掉严重的中间干扰。以 475–525 mm 为例，较差端点的线性 SINR 为 2.073，内部 505.853 mm 一带只剩约 0.051。再用用户与间距对的价格验算，可知 100 W 下没有其他固定波束能解决整个区间。图中两项端点对照和上方的最低功率图采用不同目标，不能当成同一求解轨迹。完整推导见 [G1–G6](DERIVATION.zh.md)。
