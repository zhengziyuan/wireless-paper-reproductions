# Two-timescale movable antennas

**图 5 两种实现各 900 组均有物理核验依据。** 本次补齐后 392 组的复核，逐一核算 3,920,000 个已存速率和 2,424,168 个阵元更新。[图 7、8、11](#rician-factor-and-number-of-users) 的 3,400 组也完成了核对。[图 9、10](AREA.md) 各核对了 1,800 组，覆盖两档 Rician 因子和九种移动范围。[图 12](AREA.md#figure-12) 的 1,200 组覆盖 N = 6、8 及各自 1 到 N−1 个用户。偏差最大的是 8 根天线和 7 个用户的 MA-ZF，重建均值低于图示 4.881944 bit/s/Hz。图 5 最多相差 4.477，图 6 最多相差 2.476 bit/s/Hz。图 3、4 的平均轨迹已经复核到各自最后一个已接受位置，图 10 的第一个场景另附双语言原始长度示例。

[图 13、14](models/pair14/README.md) 中，两种实现各核过 133,424 个位置、266,848,000 个逐样速率。三组 ZF 设计在各自终态的部分样本相差超过 10⁻⁶，另附标量求解结果。

[图 15、16](models/pair16/README.md) 的 300 个设置已按两种散射模型复核。每种语言分别检查 103,721 个位置，共 207,442,000 个样本速率。图示与复算的相关散射效果在若干设置上方向相反。

[图 19、20](sets/README.md) 分别覆盖 16 档和 10 档网格密度。每种语言对全部 2,600 组几何与网格组合分别做 MRT 和 ZF 的统计排序，再在入选阵列上逐一核对 1,000 个信道样本。另在每幅图的 3 × 3 网格、第 0 组几何上[枚举天线的全部有序放置](finite/README.md)，检验直接按固定样本均值排序会怎样改变结果。

[Paper](https://arxiv.org/abs/2410.05912) · [Convergence data](trajectories.json) · [Power comparisons](power-rows.json) · [New checks on Figure 5](fig05/checks.json) · [Figures 7, 8 and 11](#rician-factor-and-number-of-users) · [Motion region](AREA.md) · [Figures 13–20 reference coordinates](models/README.md) · [Position errors](models/POSITIONS.md) · [Figures 19 and 20 grid searches](sets/README.md) · [Fixed draws](finite/README.md) · [Run the original-size example](#one-geometry)

[图 17、18 的完整位置误差扫描](models/POSITIONS.md) 每种语言、每幅图各有 204 个均值。图 17 在估计位置设计并在真实信道上评分。图 18 保留施加偏移后越界或间距不足的 10,990 组阵列。两图都没有通过原文对照。

[Figures 13–20 in the preprint](models/README.md) have separate numerical readings. The error sweeps contain 51 abscissas per line. The two grid-search plots end at 18 and 12, respectively.

## How to verify

After installing [the offline replay requirements](../../../requirements.txt), run these commands from this directory.

```sh
python -B test_ma.py
python -B check_power.py
python -B missing5.py --ordinal 508
python -B region_example.py
```

The first command includes checks of the stored counts, both fixed-array power protocols, independent QR and normal-equation ZF identities, feasibility, supports of the two-dimensional optimization polygons and several complete numerical replays. `missing5.py` accepts any ordinal from 508 through 899. It regenerates all 1,000 draws and checks five means per language. Regenerating all stored optimizer steps needs the full inputs and trajectories. The archive here keeps terminal coordinates for the 392 new checks and a complete position history for the example below.

## Convergence at the two Rician settings

![Convergence from the saved histories and graphical readings](convergence.svg)

The initial centered lattice is sweep zero. A completed geometry contributes its last accepted state while the others continue. The actual-rate curve averages all 1,000 samples at each position. The design objective is a separate series. The maximum absolute differences between the mean trajectories of the implementations are 3.29 × 10⁻⁷ for Figure 3 and 1.78 × 10⁻¹² for Figure 4, rounded upward. One MRT trajectory differed at the earlier comparison threshold. The [Figure 3 dual audit](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/ma3-complete200-release-v1) and [Figure 4 native audit](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/two-timescale-ma-native-figure04-full200-v1) cover 200 geometries each. The latter counted 59,813 positions including the initial ones and 59,813,000 sample evaluations. We rechecked the associated 200 records and reaggregated the comparisons from stored trajectories.

| Figure | κ | Last sweep in mean trajectory | Final MC rate | Final design objective |
|---|---:|---:|---:|---:|
| 3, MRT | 6 | 910 | 10.4546 | 10.1935 |
| 3, MRT | 100 | 1,289 | 14.8421 | 14.7007 |
| 4, ZF | 6 | 2,796 | 28.4092 | 19.8751 |
| 4, ZF | 100 | 3,386 | 28.8713 | 18.0086 |


**Figure 3.** [The vector record](fig03/reference.json) preserves the two endpoints of each source series and the historical MATLAB errors over 600 points, for each index convention. For a separate check, [read_mrt.py](read_mrt.py) measures 1,877 visible columns across four curves of a retained 675 × 525 raster. It uses exact stroke colors and skips the initial overlap, the legend, the border and absent or ambiguous runs. The result is a sparse set of graphical measurements. Values between dashes were left blank.

**Figure 4.** [The full vector axes](fig04/reference.json) contain 600 coordinates for each of four curves. [trajectories.py](trajectories.py) recomputes all errors at these exact abscissae and checks them against the earlier MATLAB summary. The unshifted MC root mean square discrepancies are 2.282 for κ = 6 and 4.402 for κ = 100. Both conventions for the first index are reported, with no selection by fit. The original experiment's seed, geometry counts, averaging convention and exact stoppage histories remain unavailable.

## Five schemes across nine power settings

![Power sweep averages from 900 geometries per figure](power.svg)

Every point uses 100 geometries. [power.py](power.py) treats the geometry as the sampling unit for the standard error and averages its 1,000 draws before averaging over geometries. The original power grid runs from 9 to 33 dBm in 3 dB steps. The displayed maxima are absolute rate differences from the supplied R2 EPS values, in bit/s/Hz. These are direct comparisons without any fitted gain.


| Method | Fig. 5, κ = 100 | Fig. 6, κ = 6 |
|---|---:|---:|
| MA-MRT | 4.4770 | 1.4737 |
| MA-ZF | 3.7971 | 2.4759 |
| FPA-MRT | 1.5354 | 0.8047 |
| FPA-ZF | 3.2313 | 2.0840 |
| FPA-OPT | 2.1888 | 1.2657 |

**Figure 5.** Ordinals 0–507 retain the earlier fully checked dual-language evidence. We matched the 508 closed summaries to the same input fingerprints and MATLAB result identities. The `previous_audit` field refers to that earlier coverage only. Ordinals 508–899 use [the new checks](fig05/checks.json). Their files contain the terminal arrays and residuals for each language, in the method order of the table. The four stop entries in a power record follow Python MRT, Python ZF, MATLAB MRT and MATLAB ZF. Each gives the number of sweeps, minimum prior signed increase and last signed increase.

The new evaluator reconstructed every saved sweep and intermediate element move. [coordinates.py](coordinates.py) checks the spacing half-planes, objective, lower bound and tangent plane over the feasible polygon at each of 2,424,168 moves. The largest absolute objective error was 2.08 × 10⁻¹³. The largest ratio of the tangent gap to its configured limit was 0.07472 or less. The minimum increment and lower-bound slack were −6.40 × 10⁻¹⁴ after rounding. All 1,568 trajectories passed their first signed stopping test.


[physics.py](physics.py) uses QR for the mobile ZF beamformer and water filling for fixed-array ZF. Fixed-array MRT and full QT were recomputed on every draw and compared against each stored implementation. There were 45,101,303 fixed-array QT updates, with a longest run of 556 and no cap misses in the continuation. The worst error against the 3,920,000 stored rate values was 1.279 × 10⁻¹⁰ and the worst mean error was 6.589 × 10⁻¹¹. This re-evaluation does not reconstruct the authors' trial history or the original fixed-array subproblem transcripts.

**Figure 6.** We used [the saved 900-case math audits](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/ma6-all900-saved-science-20261020-v1) and the recomputed sample means for all 4,500 geometry-method pairs. Three solver trajectories crossed an earlier comparison threshold. They occur at 27 dBm for geometry indices 24 and 27 and at 33 dBm for index 24. All three pass the terminal sample test and the independent evaluator checks. The original classification, including the separate [source ordering issue at 12 dBm](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/MA6-closed900-original-reference-20261017), is retained.


## Rician factor and number of users

**图 7、8、11 的 3,400 组均已逐组核对。** 两种语言各有 1,700 万个已存速率。早先的物理核验覆盖 1,253 组，本次补齐其余 2,147 组，重新计算 2,147 万个逐样速率。每个横坐标用 100 组几何，每组先按 1,000 次抽样取平均。表中误差按原图的真实标签配对。两种实现很接近，和论文读数仍有明显差距。

| Figure and setting | Earlier checks | New checks | New coordinate tests | Plotted means per language | Largest absolute difference from EPS, bit/s/Hz |
|---|---:|---:|---:|---:|---:|
| [7 · N = 6, M = 5](fig07/means.json) | 234 | 866 | 3,515,064 | 55 | 4.341364 |
| [8 · N = 4, M = 3](fig08/means.json) | 709 | 391 | 1,026,808 | 55 | 2.422049 |
| [11 · N = 6 or 8](fig11/means.json) | 310 | 890 | 6,199,628 | 48 | 7.041817 |

Figures 7 and 8 use Rician factors of −20 through 30 dB at 5 dB intervals. Figure 11 uses a linear factor of 100 and one through N − 1 users. The original simulations include a fifth scheme, FPA-OPT, at every setting. The source panel for Figure 11 plots four schemes. The unplotted reference and discrepancy cells are null. We keep the EPS coordinates and the calibrated values with their original labels in [7](fig07/source.json), [8](fig08/source.json) and [11](fig11/source.json). No curve, legend or simulation constant is adjusted to improve agreement.

The tests link each earlier numerical receipt to the same job and the two selected results. The Python results for Figure 7 index 40 and Figure 8 indices 45, 307, 616, 833, 904, 911 and 1064 follow their recorded recovery paths. The indices start at zero. For all 3,400 pairs, both sets of 5,000 rates were read again, the means checked, and the largest absolute difference for each method recorded. For the new subset, the checks also reconstruct the inputs, walk the original accepted moves and stopping rules, and evaluate the mobile receivers at their own terminal positions. The independent fixed-array evaluation uses the same 1,000 draws in both comparisons. The stop, certificate and QT cap counts are in [7](fig07/checks.json), [8](fig08/checks.json) and [11](fig11/checks.json). Across the new checks, 10,741,500 coordinate tests recorded no gap or primal exceedance. All new first-stop and saved-certificate checks passed and no independent fixed-array solve hit the cap. The largest absolute receiver rate error was 1.697 × 10⁻¹⁰ bit/s/Hz or less. The largest EPS discrepancy was in Figure 11 for MA-ZF at N = 8, M = 7. Both means round to 35.4302 and the reading is 42.4720 bit/s/Hz.

At N = 6, M = 5, the 20 dB setting of Figure 7 and the corresponding setting of Figure 11 coincide. The two separately saved sets of 100 rows agree in means, coordinates and numerical diagnostics. Both preserve a cross-language MA-MRT draw discrepancy of 7.4061 × 10⁻⁶ for geometry 41. The mean difference in that geometry is 9.2293 × 10⁻⁸. This comparison tests consistency across figures. Those rows are dependent and should not be pooled as independent trials.

![Sum rate against the Rician factor for six antennas](fig07/scan.svg)
![Sum rate against the Rician factor for four antennas](fig08/scan.svg)
![User scan at a Rician factor of 100](fig11/scan.svg)

### Replay the scans

```sh
python -B test_regimes.py
python -B regime_charts.py
python -B scan_case.py 7 841
```

The tests rebuild the tables and figures, compare the shared setting, exercise failures and regenerate selected 1,000-draw inputs. `scan_case.py` accepts ordinals 234–1099 for Figure 7, 709–1099 for Figure 8 and 310–1199 for Figure 11. Each `block-*.json` has 50 rows. The row fields are ordinal, ten means, five maximum per-draw differences, Python recovery indicator, new diagnostics and two pairs of terminal arrays. Earlier cases have nulls in the last two fields. The method order is MA-MRT, MA-ZF, FPA-MRT, FPA-ZF and FPA-OPT, with Python first. See `NEW` in [regimes.py](regimes.py) for the diagnostic order. Standard errors are the sample standard deviations across geometry means divided by ten. The compact release omits the original multi-gigabyte trajectories and individual rate banks.

## One geometry

Figure 10 begins at N = 4, M = 3, κ = 6, A = 0.5. The new runs used all 1,000 draws at geometry 0. Python and MATLAB independently accepted 49 MRT sweeps and 146 ZF sweeps. [The numerical record](fig10/first-summary.json) includes the objective checks on the element moves and the rate errors. The largest discrepancy of either implementation from the independent sample evaluator was 1.174 × 10⁻¹¹ or less. An initial export named the two mobile schemes without the MA prefix and omitted the Python water-filling vector. The vector was regenerated from the same fixed input and reproduced the stored mean exactly. [The repaired exporter](one_geometry.py) includes it. The [complete Figure 10 comparison](AREA.md#figure-10) includes this example exactly once in the first 100-geometry mean.

Use a full checkout for a fresh design run. From the repository root, the commands below use the original AO/SCA and AO/MM steps, the 10,000-sweep cap, the signed stopping threshold of 0.00005 and the 1,500-step fixed-array QT limit. All array spacings and region coordinates are in wavelengths. The 100 × 1,000 budget, seed 241005912, centered lattice, factorization and implementation limits are disclosed reconstruction choices.

```sh
python -B replay/strict/validation/two-timescale-ma-20261229/one_geometry.py 10 0 0 --compute
python -B replay/strict/validation/two-timescale-ma-20261229/one_geometry.py 10 0 0 --write-input shared-ma10.json
```

```matlab
base = fullfile(pwd, 'strict', 'two-timescale-ma');
addpath(base, '-begin')
cfg = fullfile(base, 'configs', 'full-ao10000-fig03-18-v2.json');
out = run_strict_two_timescale_ma_full_v2('', fullfile(pwd, 'shared-ma10.json'), cfg);
disp(out.metrics.schemes.MA_ZF.mean_sum_rate)
```

