# MIS communications · Figures 7–11

**图 8 的 MATLAB 全量结果已从保留记录中核实。** 两种语言各完成 6,000 个 MIS 和 6,000 个 SMS 起点。保留原来的 4,000 步失败组，100,000 步的计算另列。图 8 中只有 SMS 曲线落在全体读数容差内。四条 MIS 曲线的功率和已经能排除仅靠交换标签消除偏差的解释。图 11 的原进程保留暂停状态，表中列出已保存的全部 15,452 个起点。另核对了[首版预印本](preprint/README.md)的 3,636 项读数，给出两名用户的最优相位和其余设置的功率上界。图 9、10 的全起点优化仍待补齐。

[Paper](https://doi.org/10.1109/TWC.2025.3621083) · [Numerical checks](checks.json) · [Original implementations](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/mis-communications) · [Underlying model and errata](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/mis-communications/COMM_ERRATA.md)

## Run the checks

From this directory, with NumPy installed, use Python 3.12. These commands run offline without the original simulation bank. The [same checks](../../../verify.py) are also part of the six-paper replay.

```sh
python -B verify_communications.py
python -B geometry.py
python -B test_communications.py
python -B charts.py
```

MATLAB R2022b can also recompute all ten retained designs from [the shared numbers](selected.json).

```matlab
r = replay_beams();
disp(r.items.f8_matlab_MIS.projected)
```

The replay uses linear SNR, half-wavelength spacing, normal incidence, 45° elevation and users evenly spaced from −60° to +60°. The implementation uses five starting smoothing parameters (100, 325, 550, 775, 1000), cycling by start, then halves each while it is at least 0.001. The start count, tolerances, line-search safeguards, seed and continuation limits are disclosed reconstruction choices. The objective implementation minimizes the negative soft minimum. See [the equations in the replay](beams.py) for the angular derivatives and independent scalar bisection for the simplex projection.

## What the start records show

| Experiment | Language | Cap per stage | MIS passing all stops | SMS passing all stops |
|---|---|---:|---:|---:|
| Figure 7, corrected axes | Python | 4,000 | 6,000 / 6,000 | 6,000 / 6,000 |
| Figure 7, corrected axes | MATLAB | 4,000 | 6,000 / 6,000 | 6,000 / 6,000 |
| Figure 8, default | Python | 4,000 | 5,808 / 6,000 | 6,000 / 6,000 |
| Figure 8, extended control | Python | 100,000 | 6,000 / 6,000 | 6,000 / 6,000 |
| Figure 8, extended control | MATLAB | 100,000 | 6,000 / 6,000 | 6,000 / 6,000 |
| Figure 11, point 0 | Python | 4,000 | 1,208 / 6,000 | 3,050 / 6,000 |
| Figure 11, point 1, partial | Python | 4,000 | 464 / 1,726 | 884 / 1,726 |

The [75,452 individual rows](population/) preserve start, binary score, terminal projected residual, full-stop flag, cap exits and failure exits. Native tables also give the count of stages, extrema and number passing the printed residual criterion. Figure 11 retains each final exit reason. The archive stores the available stop summaries and ten full end states. Large trajectories, restarts, and original artwork stay outside this release. The replay re-aggregates counts and evaluates the selected states. It cannot independently recover every intermediate iterate.

[Historical record checks](record-checks.json) distinguish a composite Figure 7 MATLAB population (11,330 + 670 starts) from the corresponding independent endpoint checks (11,329 + 671). Figure 8 MATLAB combines a transported prefix of 5,758 and the subsequent 6,242 starts. Every native record was matched to its saved independent receipt. The two complete native populations each contain 230,400 continuation endpoints. The largest absolute discrepancy with their independent projected norms is 2.46 × 10⁻¹⁶ in Figure 7 and 2.47 × 10⁻¹⁵ in Figure 8.

The implementation checks a projected residual on the closed simplex. **All 115,200 native MIS endpoints per figure pass that test, and none pass the printed row-mean norm at the same 10⁻⁶ threshold.** All 115,200 SMS endpoints per figure pass both. At zero weights the unconstrained row-mean tangent can include a boundary component. The selected Figure 8 MIS designs each have 12 zero entries. The projected gate therefore cannot certify an interior solution. The threshold is an implementation choice. The source of the discrepancy with the original curves remains open.

## Reading the plots

![Unfitted Figure 8 comparisons and the sum of four MIS powers](beampatterns.svg)

In Figure 8, [two sets of numerical readings](figure8-readings.json) retain five labels, each at 360 angles. EPS samples use their own abscissas and the stated axis multiplier. FIG samples use the stored abscissas and displayed power divided by 100. Index-matched abscissas differ by up to 0.000217°. The [unfitted comparison](replay.json) evaluates each data source on its own grid.

| Label | Maximum absolute error against EPS, Python | MATLAB |
|---|---:|---:|
| MIS 1 | 0.0574853 | 0.0574853 |
| MIS 2 | 0.1489260 | 0.1489260 |
| MIS 3 | 0.1339543 | 0.1339543 |
| MIS 4 | 0.1172647 | 0.1172647 |
| SMS | 0.000001033 | 0.000001033 |

For four unit-modulus elements and a single shifted phase θ, let G be the power with the **same four phases** before the shift. Then 0 ≤ G ≤ 0.16, and the sum of the four shifted powers is (2 + 2 Re θ) G + 0.08 (1 − Re θ). Both independently selected solutions have Re θ very close to −1. Their sums are within 1.3 × 10⁻¹¹ of 0.16. The stored reference sum at 90° is 0.1726763742. At least one line must therefore differ by 0.003169 or more at that angle for any ordering of these four lines. The [calculation](verify_communications.py) only rules out label changes for these selected phases. It leaves other inputs and designs open.

![Corrected-axis Figure 7 and recorded Figure 11 stops](stopping.svg)

Figure 7 uses a 1 × 2 array. With the printed 2 × 1 orientation the response would be even in azimuth, contradicting the displayed asymmetric beams. The [previous EPS check](figure7-historical.json) compared 1,080 samples and reported a 2.573 × 10⁻⁷ maximum error under a 10⁻⁵ gate. This replay binds that result to the same two selected Python starts and scores. The original EPS vectors are outside this package. The two languages now agree within 3.5 × 10⁻¹⁷ on the 361-point cut for the stored Figure 7 designs.

Across the ten designs, a separate MATLAB field calculation checks 16,606 powers against Python, with maximum absolute error 2.31 × 10⁻¹³. The 64-element example has the largest same-state projected-residual difference, 3.11 × 10⁻¹¹. The actual computed residuals and original flags are kept separately.

## Independent power limits

[The first preprint and the physical bounds](preprint/README.md) cover 17,033 two-user offset pairs and 124 aperture and user-count settings. The preprint numbers its panels one lower than the journal catalogue. Under the printed axes, eight element-allocation and eleven user-count readings exceed the derived limits. After exchanging axes those conflicts disappear. This sensitivity check leaves the original records unchanged.

## Unfinished scans

[The geometry table](configurations.json) and [counts](dimensions.json) include all 758 published configurations. Every sliding rectangle was compared with the original Python implementation. The maximum steering entry error was 2.85 × 10⁻¹⁴. These tests measure configuration and indexing coverage.

* Figure 9 has 600 heatmap cells, 14,286 legal positions and 7,200,000 planned starts per language. Its denominator is an equal-aperture SMS design.
* Figure 10 has 108 configurations, 1,854 legal positions and 1,296,000 planned starts per language. All 18 zero-area second surfaces are retained. The SMS baseline uses the total element count. The two full optimizer sweeps remain open.
* Figure 11 has 48 configurations and 576,000 planned starts per language. The first window has 64 − 36 + 1 = 29 allowed offsets. The old Python index records 296,674 returns through 15,452 starts, with MIS and SMS interleaved. Only point 0 has a closed result file. The highest-scoring MIS start there is 4,869. Its final residual passes after an earlier failed line search. The separate [replacement attempts](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/validation/mis-communications-fig11-population-batches-000001-000003) did not overwrite any of these rows. The historical producer was left paused. No complete optimizer run is claimed for point 1 or for the rest of this figure.

The first six figures concern illustrations or prototypes. Original hardware measurements have not been recovered.
