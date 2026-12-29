# Two-timescale movable antennas

**图 5 两种实现各 900 组均有物理核验依据。** 本次补齐后 392 组的复核，逐一核算 3,920,000 个已存速率和 2,424,168 个阵元更新。原图偏差依然存在。图 5 最多相差 4.477，图 6 最多相差 2.476 bit/s/Hz。图 3、4 的平均轨迹已经复核到各自最后一个已接受位置，图 10 的第一个场景另附双语言原始长度示例。

[Paper](https://arxiv.org/abs/2410.05912) · [Convergence data](trajectories.json) · [Power comparisons](power-rows.json) · [New checks on Figure 5](fig05/checks.json) · [Run the original-size example](#one-geometry)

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


## One geometry

Figure 10 begins at N = 4, M = 3, κ = 6, A = 0.5. The new runs used all 1,000 draws at geometry 0. Python and MATLAB independently accepted 49 MRT sweeps and 146 ZF sweeps. [The numerical record](fig10/first-summary.json) includes the objective checks on the element moves and the rate errors. The largest discrepancy of either implementation from the independent sample evaluator was 1.174 × 10⁻¹¹ or less. An initial export named the two mobile schemes without the MA prefix and omitted the Python water-filling vector. The vector was regenerated from the same fixed input and reproduced the stored mean exactly. [The repaired exporter](one_geometry.py) includes it. This single geometry does not establish the mean for a 100-geometry setting.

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

