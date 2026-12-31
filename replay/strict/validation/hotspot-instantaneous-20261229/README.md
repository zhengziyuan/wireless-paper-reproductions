# Hotspot satellite downlink with instantaneous CSI

[Rate distributions at 10 and 20 dB](factor-ten/README.md) · [Run a case](REPLAY.md) · [Data and assumptions](EVIDENCE.md) · [Optimization methods](SOLVERS.md) · [Power and rate bounds](BOUNDS.md) · [User and Rician sweeps](axes/README.md) · [Bounds independent of the seed](population/README.md) · [Python results](comparison.json) · [MATLAB results](native-comparison.json)

The two independent simulations give nearly the same average rates for six hotspot users at 20 dB. Both give **lower rates than the five Figure 4b readings**. Each language ran 1,000 channels, with common inputs across the methods in that language. Phase descent reached its original iteration limit on 19 Python channels and 15 MATLAB channels. All those endpoints are in the comparisons. Neither bank passes the full stopping requirement.

![Independent simulations, chapter means and empirical distributions](independent.svg)

## Six users at 20 dB

The average sum rates below use the chapter numbering and units of bit/s/Hz. Each entry in the last column bounds a mean for the Python inputs. The reading allowance is 0.12122 bit/s/Hz, rounded up.

| Figure 4b | Chapter | Python | MATLAB | Upper bound on the Python bank |
|---|---:|---:|---:|---:|
| No RIS | 8.8485 | 5.2842 | 5.2831 | 5.6554 |
| Random RIS | 10.6970 | 7.8158 | 7.8066 | 8.2074 |
| AO at 20 | 15.6667 | 10.8741 | 10.8042 | 15.0888 |
| Two-stage | 17.2424 | 10.2162 | 10.2174 | 15.0888 |
| AO at 100 | 19.2424 | 11.0060 | 11.0063 | 15.0888 |

AO at a fixed budget uses the earlier stopped iterate if available. The largest difference between languages is 0.06993 bit/s/Hz at 20 updates. The direct and random-phase cases already differ from the source before phase optimization. Allowing any unit phase still leaves the lowest of the three optimized readings above the calculated upper bound. The [derivation and two implementations](BOUNDS.md) cover the six-user point and the seven separate [Figure 9 apertures](../hotspot-fig9-20261229/aperture/README.md).

These conclusions depend on the reconstructed coordinates, propagation model, power constraints and particular channels. A different geometry or normalization can change the bounds. The published comparisons cannot identify the missing input choices.

## What the other panels show

| Figure | Evidence for this setting | Limit |
|---|---|---|
| 2 | [Mean trajectories](iterations.svg) for three methods, seven readings apiece | All 21 plotted values fall outside the reading allowances in each language. |
| 3 | Separate clocks for the phase step and the full method | Historical and current software and timing boundaries differ. Five user counts remain open. |
| 5 | [Sum-rate CDFs](sum-cdf.svg) from 1,000 observations per method | All 15 calculated quantiles fall below the plotted intervals in each language. Fourteen are bounded below the readings on the Python bank even without the solver outputs. |
| 6 | Thirty per-user bars in each results file | None match within the image allowances. |
| 7 | [Per-user CDFs](hu-cdf.svg) over 6,000 values per method | Both languages overlap 5 of 12 readings in 7a and 2 of 12 in 7b. The file names and captions disagree on the satellite factors. See [the new 10 dB bank and both assignments](factor-ten/README.md). |
| 4 and 8 | [Power and rate checks on all 29 settings](axes/README.md) | Seven settings include infeasible channels. Of 110 comparable readings, 78 exceed conditional upper bounds. Six users at [10 dB](factor-ten/README.md), 20 dB and the [shared 12 dB setting in Figures 8a and 9](../hotspot-fig9-20261229/aperture/README.md) have complete optimizer banks in each language. |
## What stopped and what was checked

The [Python pages](observed-0000.json) retain 330 early returns, 23 recovered interruptions and 647 new realizations. The [MATLAB pages](native-0000.json) use an independent Twister stream. MATLAB also checks 6,020 observations from the Python stream, including sensitivity records, and can reconstruct the received powers from 4,038 retained precoder matrices. The two older AO20 summaries at indices 148 and 334 have no saved precoders. The [solver log summary](EVIDENCE.md) retains 19,684 Python precision warnings.

- The original two-stage phase criterion is a gradient norm at most $10^{-6}$ within 5,000 updates. There were 981 joint passes in Python and 985 in MATLAB. All other original stops, recorded primal checks and protected-user checks passed under the stated tolerances.
- The longer [Python](extensions.json) and [MATLAB](native-sensitivity.json) phase runs use the same gradient criterion. Permitting up to 100,000 steps changes the all-channel two-stage means by −0.00000159 and +0.00004282 bit/s/Hz, respectively. The strict means in the primary records remain null.
- A fresh run of MATLAB examples 0 and 49 reproduced the four final method sums and generator states exactly on the tested machine. The [instructions](REPLAY.md) include fresh Python runs, same-input exchanges and a faster offline replay.

## 中文摘要

在相同的六用户场景下，Python 和 MATLAB 各自跑完 1,000 个信道，分别有 19 和 15 个样本在两阶段法的相位更新中达到 5,000 步上限。表中均值保留这些样本，延长试验单列。两种实现与图 4b 的五个读数均存在偏差。对 Python 的重建信道逐样本计算上界后，即使允许任意单位模相位，也无法仅靠改进优化器消除这组偏差。这个结论取决于重建坐标、信道归一化、功率约束和实际抽样，不能外推为原论文有误。[图 7](hu-cdf.svg) 保留文件名与子图说明的两种解释。[期刊图 10](../hotspot-fig10-grid-20261229/README.md) 使用统计信道信息，另行核验。

