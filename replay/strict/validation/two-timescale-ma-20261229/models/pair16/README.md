# Figures 15 and 16 · Six antennas, five users

**两种实现都完成 300 个设置的全部轨迹核验。** 改用空间相关散射后，ZF 终态速率平均降低 0.981、0.561 和 0.369 bit/s/Hz，对应 5、10 和 15 dB。下降并非逐例发生。5 dB 时 100 个场景中有 28 个反而提高。图 16 的 5 dB 原曲线在第 600 个横坐标上，相关曲线比独立曲线高约 0.300。两种实现的均值很接近，但都未复现这项差别。

[Channel model and replay](../SCATTERING.md) · [Numerical summary](summary.json) · [Reference data](../vectors.json)

## How much does spatial correlation change the rate?

The first two numeric columns measure the difference between correlated and independent models. One is read from the chart at tick 600, the other is measured at each reconstructed design’s own stopping point. The standard error uses the 100 paired geometry differences. The last column shows the largest absolute difference between the two reconstructed mean curves over **completed sweeps 1 to 600**. All rates are in bit/s/Hz. Python and MATLAB agree to the displayed precision.

| Receiver | κ in dB | v2 difference at 600 | Reconstructed terminal difference | Paired SE | Cases with increase | Peak absolute change |
|---|---:|---:|---:|---:|---:|---:|
| MRT | 5 | +0.0025 | −0.3749 | 0.0346 | 12 | 0.4795 |
| MRT | 10 | +0.0281 | −0.2987 | 0.0314 | 18 | 0.3214 |
| MRT | 15 | +0.0206 | −0.2346 | 0.0252 | 19 | 0.2416 |
| ZF | 5 | +0.2999 | −0.9808 | 0.1657 | 28 | 1.7810 |
| ZF | 10 | +0.0420 | −0.5606 | 0.1100 | 29 | 1.1285 |
| ZF | 15 | −0.1207 | −0.3693 | 0.0735 | 30 | 0.6877 |

![MRT curves for both models and the power-moment approximation](mrt.svg)

At terminal positions the MRT power-moment approximation gives rates 0.2007, 0.3067 and 0.2779 bit/s/Hz below the correlated sample means. The [method note](../SCATTERING.md#what-changes) distinguishes the observables.

![ZF curves for both channel models](zf.svg)

## Evidence behind the means

| Per language | Visited states | Element updates | Rate evaluations | Longest run | Reached sweep 600 |
|---|---:|---:|---:|---:|---:|
| MRT | 28,425 | 168,750 | 56,850,000 | 1,460 | 4 |
| ZF | 75,296 | 449,976 | 150,592,000 | 3,018 | 28 |

The Python trajectories come from the earlier Figure 16 experiment. Both receiver branches were stored for the same jobs. Of 300 cases, 294 use the original 1,500-sweep cap and six use the recorded cold recovery with a 10,000-sweep cap. Their zero-based ordinals are 172, 179, 234, 262, 279 and 295. The signed stop is the same throughout. The native trajectories are the independently optimized matching 1 W Figure 7 records, ordinals 500–799. We checked geometry, Gaussian draws and design inputs after accounting for the figure identifier and the extra evaluation flag. All new evaluations are paired within a branch. No geometry is counted twice.

The maximum difference between numerical evaluators at identical MATLAB positions is below 1.164 × 10⁻¹². With separately optimized trajectories, the greatest difference between means across the 100 geometries is below 1.606 × 10⁻¹². Both readings use bit/s/Hz. Checking both tick conventions gives the following worst discrepancies from v2, all on the correlated 15 dB lines.

| Figure | Tick 1 at initialization | Tick 1 after one sweep |
|---|---:|---:|
| 15 · MRT | 2.891745 at tick 6 | 2.773843 at tick 551 |
| 16 · ZF | 3.994061 at tick 58 | 3.964385 at tick 57 |

| κ | Means and uncertainty | Per-geometry checks | Full example |
|---|---|---|---|
| 5 dB | [Curves](curves-5.json) | [100 cases](checks-5.json) | [Paths](example-5.json) |
| 10 dB | [Curves](curves-10.json) | [100 cases](checks-10.json) | [Paths](example-10.json) |
| 15 dB | [Curves](curves-15.json) | [100 cases](checks-15.json) | [Paths](example-15.json) |
