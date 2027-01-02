# Hotspot satellite communication · Figure 10, case 13

[Figure 10, Table I LoS comparison](../../../../fig10/README.md) · The LoS entries are −3 dB for protection and 20 dB for terrestrial fading. This page retains the separate +3 dB / 0 dB control.

**The numerical checks passed for this reconstructed point. All three schemes miss the published curve readings.** Each language optimized all six prescribed starts anew. MATLAB also evaluated the saved Python states and the three selected Python designs on the same channel arrays.

**中文摘要**　采用期刊第 VI 节正文的通用参数（+3 dB、地面 0 dB），在 U＝1、卫星 Rician 因子 20 dB 处重新计算。Python 和 MATLAB 各自执行三种方案、每种两个起点，对每个入选设计计算 1,000 次配对样本。两种语言的入选设计均值最大相差约 2.54×10⁻⁷ bit/s/Hz。三方案均高于论文图 10 读数。采样误差、图形读数误差和模型重建差异须分开理解。未恢复作者原始坐标和随机样本，也未证明整篇论文复现成功。

## Recheck on a clean machine

Run from the repository root using Python 3.12. The offline check reads the stored states and needs NumPy and SciPy. It never invokes an optimizer or contacts a server.

```sh
python -m pip install -r replay/requirements.txt
python -B replay/strict/validation/hotspot-fig10-case13-20261229/verify_case13.py
python -B replay/strict/validation/hotspot-fig10-case13-20261229/test_case13.py
```

Use `--json` on the verifier for per-start residuals and differences. Compare with [the saved independent check](independent-check.json). [The implementation notes](../../hotspot-satcom/README.md) cover fresh optimization, the Windows storage guard and MATLAB setup.

## What the numbers measure

All rates are hotspot-user rates in bit/s/Hz. The **moment** objective takes a ratio of expected received powers, then applies the logarithm. **Mean** averages the 1,000 instantaneous log rates. **MC ratio** substitutes empirical average powers into the moment formula. SE is the sample standard deviation of log rates divided by √1000. It measures sampling variation conditional on the selected design and reconstructed scenario.

| Solver | Scheme | Start | Moment | Mean | SE | MC ratio | Fig. 10¹ | Mean − Fig. 10 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Python · Clarabel | NoRIS | 0 | 3.859751 | 3.857015 | 0.004347 | 3.861787 | 3.658725 | +0.198289 |
| MATLAB · SDPT3 | NoRIS | 1 | 3.859751 | 3.857015 | 0.004347 | 3.861787 | 3.658725 | +0.198289 |
| Python · Clarabel | TwoStage | 0 | 8.795086 | 8.754267 | 0.010511 | 8.791276 | 7.546198 | +1.208069 |
| MATLAB · SDPT3 | TwoStage | 0 | 8.795085 | 8.754267 | 0.010511 | 8.791276 | 7.546198 | +1.208069 |
| Python · Clarabel | AO | 0 | 8.795084 | 8.754266 | 0.010511 | 8.791275 | 6.839736 | +1.914530 |
| MATLAB · SDPT3 | AO | 0 | 8.795084 | 8.754266 | 0.010511 | 8.791275 | 6.839736 | +1.914530 |

¹ Figure 10 on printed p. 3662 of [10.1109/TWC.2023.3309957](https://doi.org/10.1109/TWC.2023.3309957). The [vector-graphic readings](../../../tools/hotspot-case13-fig10-comparison-v1/recorded-comparison.json) are shown with extra digits to make the subtraction reproducible. The graphical reading allowance is about ±0.05. This is separate from statistical uncertainty. The figure labels the satellite factor in linear units, so βₛ = 100 corresponds to 20 dB.

TwoStage and AO differ by only 1.19×10⁻⁶ in the Python paired mean, compared with about 0.71 between the two plotted ordinates. The figure does not identify the exact input ensemble. No ordinate was used in selecting starts or tuning the model.

## Inputs and scope

- The [configuration](../../hotspot-satcom/statistical_final_ieee_defaults_config.json) is a grid template. [The actual point](python/inputs.json) uses one HU, 15 NHUs, 16 feeds and streams, 25 RIS subpanels, 100 W **total** power, normalized noise 1 and a 400 m large-scale ground path. Ground Rician factor 0 dB and NHU requirement +3 dB follow the reported global defaults on p. 3658. Table I also lists a −3 dB threshold and 20 dB terrestrial factor for LoS. The archived statistical scripts support that interpretation of Figure 10.
- The [earlier group](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/hotspot-native18-replay-20261017) used 20 dB ground and −3 dB NHU. It remains separate. Its selected designs and the current ones are not interchangeable.
- The corrected vector quadratic transform (QT) uses all other streams as interference. The printed statistical scalar-cone replacement is problematic for full-rank covariance matrices. See the [model analysis](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/hotspot-satcom/STATISTICAL_ERRATUM.md). The correction is an implementation interpretation. We make no claim of a publisher-issued erratum.
- The feed geometry, seed 3309957, starts 0…U, thresholds, BB step seeds and safety caps are disclosed numerical choices. The iteration ceilings are 200 for QT and AO, 100,000 for RGD. The signed relative stopping threshold is 10⁻⁴, the phase gradient threshold is 10⁻⁶, and the squared-modulus tolerance is 10⁻¹². Every executed start remains in the denominator.

## Verification and residuals

1. The independent replay reconstructs the channel moments from the declared geometry and checks all 15 normalized projectors with piecewise Gauss–Legendre quadrature of orders 20 and 40. The stored adaptive integral and the independent result differ by at most 4.45×10⁻¹⁶ per entry. The order comparison is a convergence diagnostic. The analytic tail estimate covers only the discarded half-line.
2. Direct per-stream powers give the initial, updated and terminal SINRs. Polarization recovers every quadratic cross term for the QT lower bound. Across both languages, the smallest NHU SINR margin is about +2.15×10⁻¹¹. The lowest auxiliary margin is −4.01×10⁻⁹ and the highest total power is 100.00000102 W. These small residuals lie within the disclosed 10⁻⁵ QoS and relative power checks.
3. **Seven of Python's 30 QT steps returned `optimal_inaccurate`.** The warnings remain in the [start records](python/). For each of the 60 single-HU QT steps the independent verifier fits nonnegative Lagrange multipliers to stationarity, then evaluates the dual quadratic maximum column by column. The largest absolute gap divided by 1 plus the absolute lower objective is 4.24×10⁻⁸ or less. This additional floating-point test uses a 10⁻⁵ threshold. It covers each convex QT update only and gives no global guarantee for AO.
4. The angular replay independently redoes 140 RGD iterations across 24 phase terminations, including retraction, Armijo backtracking and BB updates. It checks both the trace objective and the rate objective. [Negative tests](test_case13.py) also exercise corrupted events, false stopping claims, gradients and sample order.
5. [MATLAB on the saved Python states](matlab-replay.json) checks the objective, gradients, power, all SINRs, QT tangency and feasibility. Its [3,000-rate replay](matlab-mc-replay.json) differs by at most 5.85×10⁻¹³. The independent Python sampler verifies all 6,000 values from [Python](python/monte_carlo.json) and [MATLAB](matlab/monte_carlo.json) to within 5.37×10⁻¹³.
6. The separate optimizations produced different paths. The largest absolute difference between corresponding outer objective paths was 6.34×10⁻⁵ or less. For NoRIS, the best start switched between the two solvers. Both starts were evaluated before selection. The two Python objectives differ by about 1.4×10⁻¹⁰ and the MATLAB ones by about 1.6×10⁻⁸.

The package includes the shared inputs, solver outcomes, accepted QT matrices, phase endpoints, termination fields and scalar sample series. Large channel caches, raw job state, manuscript pages and solver binaries are excluded.
