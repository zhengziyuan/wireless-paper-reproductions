# Figure 10 · general-setting grid and graphic readings

**图 10 的参数分两组。** 表 I 的 LoS 栏给出普通用户门限 −3 dB 和地面莱斯因子 20 dB。此前按正文通用值 +3 dB、0 dB 做的计算保留为较严门限的对照。 [图 10 三版对照](../../../../fig10/README.md)。

**已算完图 10 通用参数对照的全部 18 个场景。** Python 和 MATLAB 各从 243 个起点独立求解。按统计目标选定的 54 个设计各用 1,000 次配对信道抽样。两种实现的样本均值最大相差 0.001814 bit/s/Hz，但各自仅 1 个均值落在期刊图读数容差内。偏差最大的是两阶段方案。没有用期刊曲线筛选起点或校准参数。

## Full comparison

Each implementation completed all 243 starts and passed all four configured checks. Of 54 sample means, **only the NoRIS design at 10 dB, U = 2** falls within the journal reading allowance in either implementation. Six selected start numbers differ. The largest discrepancy between languages on a fixed design and draw was 1.313 × 10⁻¹² bit/s/Hz. This check tests the rate calculation. The inputs still use reconstructed geometry.

| Scheme | Python mean absolute error | MATLAB mean absolute error | Within reading allowance per language |
|---|---:|---:|---:|
| NoRIS | 1.23646 | 1.23656 | 1 / 18 |
| TwoStage | 3.57875 | 3.57875 | 0 / 18 |
| AO | 1.44562 | 1.44562 | 0 / 18 |
| All schemes | 2.08694 | 2.08698 | 1 / 54 |

Errors are in bit/s/Hz. The AO signed average is only +0.01745 because positive and negative discrepancies cancel. All 18 AO means miss the graphic allowance. The [combined calculation](grid_totals.py) rebuilds [these totals](totals.json) from the three tables and both sets of stored states.

The solvers flagged **383 of 1,981 active updates** for accuracy, 327 in Python and 56 in MATLAB. All warnings are retained. The largest absolute tangent-plane gap among the 474 starts in the compact archives was 1.459 × 10⁻⁴ bit/s/Hz, in MATLAB case 4, AO start 0. Case 13 uses a separate relative dual-gap calculation, whose maximum was 4.232 × 10⁻⁸ over 12 starts. These diagnostics are separate from the feasibility and stopping tests. They provide no global optimality guarantee.

## Verified block at 0 dB

**0 dB 全部 6 个用户数已独立求解。** 两种语言各自的 18 个均值均超出读图容差。U＝5 的两阶段设计相差最大，期刊图读数约 7.665，重建均值约 4.608 bit/s/Hz。

![Direct numerical comparison at 0 dB](comparison-00dB.svg)

[Full precision table](curves-00dB.csv) · [Aggregate errors](report-00dB.json) · [How to repeat the calculations](METHODS.md)

| 0 dB block | Python | MATLAB |
|---|---:|---:|
| Starts passing the configured tests | 81 / 81 | 81 / 81 |
| Accepted active-beam updates | 391 | 391 |
| Updates marked inaccurate by the solver | 129 | 9 |
| Recorded phase endpoints | 161 | 161 |
| Fixed-design sample rates | 18,000 | 18,000 |
| Mean absolute error against the plot, bit/s/Hz | 1.15076 | 1.15076 |

The two implementations selected different TwoStage starts for U = 6. Their means differ by 0.00001231 bit/s/Hz. Across these cases the largest re-evaluated transmit power was 100.00000067 W. The minimum linear non-hotspot margin was −3.31 × 10⁻¹⁰. Both remain inside the original solver tolerance.

## Verified block at 10 dB

**10 dB 全部 6 个用户数已独立求解。** 两种语言各 81 个起点，全部通过配置的四项检查。各自的 18 个蒙特卡洛均值中，只有 U＝2 的无 RIS 方案落在读图容差内。两阶段设计在 U＝3 的差距最大，图示约 8.709，重建均值约 4.125 bit/s/Hz。

![Direct numerical comparison at 10 dB](comparison-10dB.svg)

[Full precision table](curves-10dB.csv) · [Aggregate errors](report-10dB.json) · [How to repeat the calculations](METHODS.md)

| 10 dB block | Python | MATLAB |
|---|---:|---:|
| Starts passing the configured tests | 81 / 81 | 81 / 81 |
| Accepted active-beam updates | 318 | 318 |
| Updates marked inaccurate by the solver | 117 | 13 |
| Recorded phase endpoints | 143 | 143 |
| Fixed-design sample rates | 18,000 | 18,000 |
| Mean absolute error against the plot, bit/s/Hz | 1.48832 | 1.48842 |

The selected indices differ for two NoRIS designs, at U = 1 and U = 4. The maximum cross-language difference in a selected sample mean is 0.001814 bit/s/Hz. At the same fixed design, the sample recheck differs by at most 1.311 × 10⁻¹². Re-evaluated transmit power is at most 100.00000048 W. The minimum non-hotspot margin is positive at about 3.19 × 10⁻¹². At U = 3 and 5 the two-stage design gives a lower sample mean than NoRIS. Start selection used the statistical objective, with no post-selection by the sampled rates.

## Verified block at 20 dB

**20 dB 全部 6 个用户数已独立求解。** 两种语言各 81 个起点，按原定停止与数值容差都通过。各自的 18 个蒙特卡洛均值均超出期刊图读数范围。两种实现的均值最大差为 0.000111 bit/s/Hz，与图中读数的最大差为 7.569 bit/s/Hz，发生在 U＝6 的两阶段方案。地面 0 dB、非热点用户门限 ＋3 dB，全 16 条流参与干扰计算。几何参数仍为重建值。

![Direct numerical comparison at 20 dB](comparison-20dB.svg)

[Full precision table](curves-20dB.csv) · [Aggregate errors](report-20dB.json) · [How to repeat the calculations](METHODS.md)

| 20 dB block | Python | MATLAB |
|---|---:|---:|
| Starts passing the configured tests | 81 / 81 | 81 / 81 |
| Accepted active-beam updates | 282 | 281 |
| Updates marked inaccurate by the solver | 81 | 34 |
| Recorded phase endpoints | 136 | 135 |
| Fixed-design sample rates | 18,000 | 18,000 |
| Mean absolute error of sample means against the plot, bit/s/Hz | 3.62175 | 3.62175 |

The numerical checks allow small feasibility residuals. Across the two implementations the largest transmit power was 100.00000102 W and the smallest non-hotspot SINR margin was −2.20 × 10⁻¹⁰ in linear units. The four recorded checks do not establish a globally optimal joint solution. No warning or failed process was converted into a solver certificate.

At U = 6, TwoStage, the displayed value is approximately 13.136. Python gives a moment-based rate of about 6.211 and a draw-by-draw average of 5.567. Replacing one rate definition by the other cannot account for this gap. Historical channel coordinates, intervening design decisions and the plotted averaging population remain unresolved. Three selected start IDs differ across the two implementations. Every non-winning start is retained.

[Case 13](../hotspot-fig10-case13-20261229/README.md) is the first fully checked point under the journal's reported global defaults. The setting uses +3 dB NHU QoS and a 0 dB terrestrial Rician factor. It retains full-J interference, reconstructed geometry and the corrected vector QT. The [earlier chapter 3 curves](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/hotspot-native18-replay-20261017) have different parameters and different reference artwork.

## Eligibility of previous outputs

The [pre-expansion audit](eligibility.json) records 18 old native channel contexts. Each has a terrestrial mean-square to variance ratio of 100, consistent with the Table I LoS entry. The general-setting control uses 1. All 675 NHU SINRs across the 54 [old selected Python designs](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/hotspot-statistical-validated18-python-v1/independent-complete-scope-receipt.json) fall below this +3 dB control threshold under the full-stream interference convention. These designs cannot be reused as solutions of the stricter control. This test alone says nothing about feasibility at −3 dB. The receipt records status at the time of the eligibility decision.

The completed grid has U = 1…6, K = 16 − U, 16 feeds and streams, 25 RIS subpanels, satellite factors 0, 10, 20 dB, and three schemes. Each language used 243 starts and 1,000 paired draws per selected design. Case 13 is counted once.

## Figure reading

The [54 graphical ordinates](ieee-fig10-readings.json) refer to printed page 3662, Figure 10 in [10.1109/TWC.2023.3309957](https://doi.org/10.1109/TWC.2023.3309957). They are approximate. Colour distinguishes AO, TwoStage and NoRIS. Dashed, dash-dot and solid paths correspond to the linear satellite factors 1, 10 and 100. The HU ticks span 1 to 6. The vertical axis spans 2 to 14 bit/s/Hz.

[The reader](digitize.py) uses a local RGB render at 120 dpi. It begins with manually located marker heights. It isolates coloured line segments by channel differences, omits the marker and legend regions, then estimates each segment with robust weighted linear regression. Adjacent ends and three choices of line mask give a median ordinate at each tick. The mask sensitivity plus one pixel is a reading allowance, with an extra pixel for coinciding first markers. The three U = 1, 20 dB ordinates use the earlier PDF vector reading with a ±0.05 display allowance. The corresponding raster estimates differ from the vector values by less than 0.0022 bit/s/Hz.

Neither this allowance nor an EPS plotting step is a confidence interval. Graphic digitization is performed separately from optimization. No fitted gain, ordinate-based selection or exchange of curve labels is used. No paper page, graphic, author script or large channel cache is distributed. To repeat the raster reading with your own matching render, install NumPy and Pillow and run `python digitize.py PAGE_3662.png`.
