# Cooperative downlink with a common propagation phase

[中文实证报告](REPORT.zh.md) · [中文摘要](#中文说明) · [Derivation](MODEL.md) · [Worked example in Chinese](../theory/README.md) · [Simulation table](curves.csv) · [Solver checks](audit.json) · [MATLAB replay](native.json)

Six terminals share three noncoherently transmitting satellites. One independently controlled RIS serves each terminal. With the receive convention $h^H w$, every path in the channel column uses the same positive distance phase. This run derives transmit and receive steering from element locations and uses the spherical wave from each RIS to its terminal. The long orbital links use first-order array steering. [An independent path calculation](long-links.csv) also evaluates every stored design with exact element-to-element orbital distances.

The [solver](wave_solve.py) reads no result files. The renderer needs only [the new primary states](sphere/states). A separate comparison reads prior phases and allocations from [the signed reconstruction](../updated/states). It never reads a published chart or digitized ordinate.

![Minimum user SINR as the protected-terminal constraint is relaxed](figure-04.svg)

[A separate phase search for Figures 4 and 5](../polish-figures/README.md) preserves all primary designs and neighbor controls here. It solves the power problem at every trial angle, using fixed-phase upper bounds to separate the effect of a new phase from the effect of a new starting point. See the [derivation and run commands](../polish/README.md) and [paired numerical table](../polish/results.csv).

## Figures and settings

| Varying parameter | Figures |
| --- | --- |
| Power per satellite in dBW, equal satellite and terminal Rician factors | [2 · 20 dB](figure-02.svg), [3 · 0 dB](figure-03.svg) |
| Protected-terminal interference divided by noise power | [4 · 20 dB](figure-04.svg), [5 · 0 dB](figure-05.svg) |
| Number of independently phased subsurfaces on each RIS | [6 · 20 dB](figure-06.svg), [7 · 0 dB](figure-07.svg) |
| RIS-to-terminal Rician factor in dB | [8 · 0 dB](figure-08.svg), [9 · 10 dB](figure-09.svg), [10 · 20 dB](figure-10.svg) |
| Three satellites versus a single satellite | [11 · Minimum SINR](figure-11.svg), [12 · Sum spectral efficiency](figure-12.svg) |
| Runtime in the new geometry | [13 · One phase start](../clock9/figure-13.svg), [Three starts](../clock9/three-starts.svg), [10/9 dB records](../clock9/README.md) |

The [source comparison](../SOURCES.md) explains which configurations are confirmed. Six users are confirmed for Figures 4 and 5. Their use elsewhere is a reconstruction assumption. The protected station shares the third user's location, has independent scattering and has no reflected path. [MR-TTS power and interference](../METHODS.md) are constrained in expectation. A single realized slot can exceed the corresponding limit.

Panel links specify the satellite Rician factor unless indicated otherwise. Figures 2–11 show linear minimum SINR. Figure 12 sums the six user rates $\log_2(1+\mathrm{SINR}_i)$ in bit/s/Hz for the corresponding fairness designs. There is no rate maximization or overhead subtraction.

- Default satellite latitudes are −2.5°, 0° and 2.5° at 100° longitude and 550 km altitude. Each has a 4 × 4 aperture and up to 50 W. The GEO is at 100° longitude over the equator at 36,000 km altitude. Its Rician factor is 30 dB. The wavelength is 0.025 m. Noise power is $k_B\,235.3\,10^8$ W.
- Users span latitudes −2°, 0° and 2° at longitudes 100° and 102°. A panel 0.001° east of each user has 25 subsurfaces by default. The terminal factor defaults to 10 dB and the protected-terminal limit to 0.06 in noise units. [Element locations and gains](../geometry.py) and [phase conventions](MODEL.md) give the remaining assumptions.
- Figures 2 and 3 use one-dB increments from 0 to 15 and 0 to 18 dBW, respectively. Figures 4 and 5 sweep limits from 0.01 to 0.12 by 0.01. Figures 6 and 7 use five rows with one through nine columns. Figures 8–10 use −12 through 30 dB by 3 dB.
- Figures 11–12 hold total power at 150 W and total transmit elements at 48. Both 6 × 8 and 4 × 12 single-satellite layouts are shown. Figure 11 tests latitudes 1.25° and 2.5°. Figure 12 covers 1.25°.

## Results

At 50 W per satellite, a normalized protection limit of 0.06, 25 subsurfaces and a 10 dB terminal factor, the primary solutions give the following minimum SINRs. The comparisons pair each method with its own direct-link baseline.

| LEO factor | Direct AP | AP-AO | Direct MR-S | MR-S-TS | Direct MR-TTS | MR-TTS-TS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 dB · M040 | 3.09846 | **6.83954** | 2.75668 | 5.52442 | 2.77299 | 5.52211 |
| 0 dB · M060 | 1.26736 | 2.75155 | 1.21822 | 2.58351 | 2.36324 | **3.46411** |

All three assisted strategies in the table beat their direct counterparts in each of the 120 distinct three-satellite settings. The smallest ratios were 1.19908, 1.19091 and 1.07962 for AP-AO, MR-S-TS and MR-TTS-TS, respectively. MR-TTS-TS led AP-AO at all 54 settings with a 0 dB satellite factor. AP-AO led at all 66 settings with a 10 or 20 dB factor. The fast scheme needs instantaneous channel information.

Placement matters. In Figure 11, three satellites led the 1.25° single-satellite control in 96 of 96 comparisons. Against the 2.5° control, they led in 12 of 96. These twelve wins were for MR-TTS-TS at 20 dB with a 4 × 12 single-satellite aperture. In Figure 12 all 96 comparisons favor three satellites at the single latitude tested, 1.25°.

![Phase excess and the consequences of changing a propagation model](impact.svg)

## Interpreting the comparisons

First separate **reusing an old command** from **optimizing for the new geometry**. Within the three-satellite grid, the same AP, statistical TS and fast TS policies all beat their direct counterparts in the reversed-corner plane model with corrected GEO scalars. At the positive corner, carrying over their element-indexed commands and transmit policies reversed all 360 comparisons. Reoptimizing phases and transmission restored all 360 advantages. This is a command mismatch experiment. [The three-way test](transfer.csv) also updates transmission alone at the old RIS commands.

At the same new geometry, 0 of 360 held policies, 264 of 360 transmitter-only redesigns and 360 of 360 full redesigns beat their own direct controls. All 360 fixed-command updates passed the independent power checks. An old transmit policy therefore accounts for part of the apparent loss. [The three-way summary](transfer.json) breaks out each beam family.

![Holding the phase commands versus updating transmission alone and jointly redesigning the policy](transfer.svg)

After independent optimization the sphere-to-signed minimum-SINR ratios span 0.99027–1.03590 over 792 RIS-assisted designs. AP versus fast TS and the 288 architecture comparisons have no reversals. Fast TS versus statistical TS changes order at M003, M042 and M050. Fast TS versus its PA variant changes at M024 and statistical TS versus its PA variant changes at M067. The [case report](REPORT.zh.md) includes the paired ratios.

At 25 and 45 subsurfaces the maximum terminal phase excess is 36.12 and 90.22 radians. Calibrating the commands to compensate the common terminal leg reproduces the plane-wave metrics within 1.07 × 10⁻¹⁴. This requires one continuous independently controlled RIS per user and invariant gains and scatter statistics under the phase rotation. The correction cannot fix a change in the incident array geometry.

[The model note](MODEL.md) derives the relative path phase and explains why reversing a grid around one fixed corner can change the physical layout. [The state comparison](refits.csv) pairs every earlier signed design with three new solves. The scalar control fixes the GEO path scalars only. The primary sphere run uses positive local offsets and exact terminal phases. The center control puts the RIS centroid at the declared position. [The matched table](matched.csv) gives the three-satellite to single-satellite ratio by method, layout, factor and limit.

[Held controls](held.csv) keep deterministic beams fixed. Instantaneous matched beams keep their long-term coefficients. The columns move from signed through corrected scalars, positive offsets in the plane model, the same commands under spherical terminal propagation and finally compensated spherical commands. The short column name gives the feasible minimum SINR. Suffixes `_raw`, `_scale`, `_power` and `_gt` give the unscaled minimum, applied power multiplier and original fractions of the two budgets. A common multiplier is used only if a budget would be exceeded.

[The exact orbital replay](long-links.csv) uses the same policy for the primary designs and includes all six resulting SINRs. [The geometry checks](paths.csv) give phase remainders in radians, path and clearance measures in metres, and dimensionless incidence and inverse-range diagnostics. The orbital replay changes path phases and keeps reference gains fixed. [Numerical checks and rank changes](contrast.json) treat ratios within $10^{-7}$ of one as ties. These deterministic comparisons do not estimate a population win probability.

The exact orbital replay needs a common transmit-power reduction greater than 10⁻⁷ at 606 of 1,152 endpoints. The largest protected-terminal load before reduction is 1.006730 times its limit. Feasible minimum-SINR ratios to the corresponding far-field designs range from 0.99419 through 1.00001. No tracked method or architecture ordering changes in this replay. Geometric phase consistency does not establish hardware performance. The incidence cosine can be as small as 1.18 × 10⁻⁵. The inherited empirical gains omit direction-dependent RIS efficiency.

A second [orbital power control](orbit.csv) reoptimizes allocation at the same phases and deterministic beam directions, or keeps fast matching and updates the slow coefficient. [The saved per-stream watts and dual prices](orbit-weights.csv) support replay against the nonseparable links. [The derivation](MODEL.md#what-can-be-recovered-by-updating-only-the-transmitter) gives the scope of its power-step bound.

Of the 606 reductions, 565 were due to protected-terminal leakage alone, 31 to transmit power alone and 10 to both. Reallocation keeps the exact-distance to nominal minimum-SINR ratio within 0.998285–1.000178 and improves on uniform backoff by up to 0.484%. [All 1,152 fixed-policy intervals](orbit.json) closed within 7.69 × 10⁻¹¹.

### Optimization and checks

AP-AO alternates adaptive transmit beams and passive phases. MR-S uses statistical matched beams. MR-TTS uses fast channel observations with slow power coefficients. PA reuses AP-AO phases. TS designs phases in two stages. All direct baselines remove the RIS. The [angle solver](../angles.py) and [power solver](../power.py) retain the earlier controls. One phase start aligns to each user's strongest direct link. Two uniform starts use NumPy seeds `[3460068, 1]` and `[3460068, 2]`. All start phases include the deterministic terminal-path correction.

A phase subproblem targets gradient norm $10^{-6}$ within 3,000 steps. AP-AO targets relative change below $10^{-5}$ within 100 outer iterations. TS refreshes power and halves the smooth-minimum parameter from 1 through 1/512. Final selection first prefers trials passing the stopping tests and then the largest achieved minimum SINR. The fixed-phase power bound uses $(U-L)/\max(1,U)$ with tolerance $2\times10^{-7}$. This bounds the power step only. It does not certify a globally optimal RIS configuration or joint stationarity.

When the final power gap exceeds tolerance, a [linear price check](MODEL.md#verifying-a-narrow-power-interval) tests all fixed MR streams or adds the most restrictive AP directions. It logs the original gap and the measured result without changing the phase start selection. All curves use analytical second and fourth moments. The three starts probe sensitivity to initialization. They are not independent channel trials.

Five of the 1,656 primary phase starts exceeded a power-step gap tolerance. All three AP starts at M006, 6 dBW, reached nearly the same value with gaps near 5.81 × 10⁻⁷. A 14-round fixed-phase price correction increased the selected value from 1.46625219 to 1.46625292 and closed the gap to 8.05 × 10⁻⁸. S079 and S086 each had one rejected start. At S086 the maximum intermediate gap on that start reached 0.935. Both other starts passed and reached the same minimum SINR to eleven decimal places. The original misses stay visible in the audit. All 1,152 final primary endpoints pass the power check.

The primary bank has 120 distinct three-satellite and 96 single-satellite settings. Eight methods per three-satellite setting and two per single-satellite setting give 1,152 endpoints. A setting can contribute to more than one figure, yielding 1,360 table rows. [An additional increasing-budget control](adjacent.csv) reuses the preceding selected phases for one new power solve at each of 440 adjacent transitions in Figures 2–5. It retains the better feasible design and lists all six selected SINRs. For PA the alternative can use an earlier AP phase, so this is a different policy. The figures continue to show the independent three-start solves.

Four small decreases occur across independently solved increasing budgets. The largest is 0.00774 in Figure 3. All 440 additional power designs passed. The previous phase was retained 81 times. The [largest improvement](adjacent.json) is MR-S-TS in Figure 4 at limit 0.12, from 9.10215 to 9.47624. It uses the phases retained since M037. This gain illustrates sensitivity to the local phase search.

The [resource check](wave_adjacent.py) verifies that all link coefficients, gains and starting corrections agree at consecutive budgets. The extra phase search is therefore meaningful at the same physical channel. The orange gains in the comparison panels use row-specific scales.

| Budget | After retaining feasible phases | Fresh and retained together |
| --- | --- | --- |
| Power · 20 dB | [2 · Retained](retained-02.svg) | [2 · Comparison](adjacent-02.svg) |
| Power · 0 dB | [3 · Retained](retained-03.svg) | [3 · Comparison](adjacent-03.svg) |
| Interference · 20 dB | [4 · Retained](retained-04.svg) | [4 · Comparison](adjacent-04.svg) |
| Interference · 0 dB | [5 · Retained](retained-05.svg) | [5 · Comparison](adjacent-05.svg) |

## Processing time

The [journal caption on p. 294](https://doi.org/10.1109/JSAC.2024.3460068) sets the terrestrial link to **9 dB**. The [caption-matched experiment](../clock9/README.md) measured 92,391 calls in a new session. Each group contains at least half a second on both clocks. Use ratios within one session for comparisons.

### Earlier experiment at 10/10 dB

The [10/10 dB control](figure-13.svg) measures one aligned start on the new geometry. [Three starts](three-starts.svg) show the policy used for the fresh phase searches in Figures 2–12. The [same-session pairs](clock-pairs.csv) compare a new measurement of the earlier signed kernels with these two controls. The [earlier signed chart](../updated/figure-13.svg) is a separate measurement. Absolute times in a paper or on a different machine also depend on hardware, libraries and system load. Changes to geometry can alter iteration counts, so the ratios do not isolate implementation speed.

The [benchmark](wave_clocks.py) rotates the order of four layouts, six kernels and three controls. All layouts have satellite and terminal factors of 10 dB and limit 0.06. Three satellites have 50 W each. Single-satellite tests have 150 W at latitude 1.25°. Every kernel has one warm-up followed by five groups with at least 0.5 s on **each** clock. The [table](clock-summary.csv) gives medians, minima and maxima in milliseconds per call. The [raw groups](clocks.json) include the call counts and both raw clocks. Data loading and geometry construction are outside the timers.

AP-NoRIS includes the direct power solve. AP-AO starts from precomputed direct beams and includes its phase and power updates. Each PA run starts from an already formed AP channel state. Each TS run starts from a precomputed direct power solution. A three-start label only changes the search count for AO and TS. The direct and PA power kernels still execute once, though PA can inherit different phases. The [additional timer](adjacent-clocks.json) separately measures a complete pass over all 440 extra power steps including dense replay, with the previously selected phases and channels ready.

For the three-satellite, 25-subsurface configuration, median wall times for AP-AO were 17.707 ms with the remeasured signed model, 16.965 ms with one spherical start and 56.609 ms with three. For MR-TTS-TS the corresponding values were 246.116, 322.242 and 966.481 ms. The new geometry can take longer. The 440 additional power solves including dense replay took a median 3.411 s of wall time and 3.406 s of process CPU in total. [All six kernels on this layout](REPORT.zh.md#图-13-与额外搜索的耗时) use Windows, Python 3.12.16, NumPy 2.3.5 and SciPy 1.18.1 with single-thread BLAS settings.

## Reproduce

**Start with the corrected price handling for Figures 2–12.** From [guarded](../guarded/README.md), run `python -B run_prices.py --out fresh`. It handles a zero marginal before division, recovers all 1,152 endpoints and compares the results only after solving. The `wave_solve.py` commands below preserve the original division order and can stop if numerical warnings are promoted to errors. They remain useful for the earlier geometry controls.

Run from this directory with Python 3.12, NumPy and SciPy. Use one BLAS thread for comparable runs. Use unused output names. The commands run offline.

The clock command in the following block measures the **10/10 dB control**. For the **10/9 dB Figure 13** measurement, use the [caption-specific timing program](../clock9/README.md) instead. In [curves.csv](curves.csv), the Figure 12 column `value` is the sum of six rates in bit/s/Hz. The columns `minimum`, `fixed_upper` and `relative_gap` refer to the fairness optimization in linear SINR, with an upper bound conditional on the input phases. The SINR bound does not bound the sum rate.

```sh
python -B -m unittest test_wave
python -B wave_solve.py --list
python -B wave_solve.py --case 40
python -B wave_solve.py --all rerun
python -B wave_report.py --root rerun --out figures
python -B wave_budget.py --root rerun --out figures
python -B wave_adjacent.py --root figures --out controls
# Earlier 10/10 dB timing control only
python -B wave_clocks.py --measure --out timings
python -B wave_solve.py --profile scalar --all rerun
python -B wave_solve.py --profile center --all rerun
python -B wave_compare.py --root rerun --out rerun
python -B wave_transfer.py --root rerun --out transfer
python -B orbit_power.py --root rerun --out allocation
```

To time the 440 additional power solves against the released states, run `python -B wave_adjacent.py --measure --out extra-cost` in this directory. `python -B wave_clocks.py --read clocks.json --out clock-plots` redraws the saved timing panels.

The case list uses global indices 0–215. Within the files, M000–M119 and S000–S095 identify settings in their respective groups. Use `python -B wave_report.py --out redrawn` to draw from the released bank without new optimization. [The comparison script](wave_compare.py) also needs the previous [signed states](../updated/states). The released tests check geometry, angle derivatives, fresh primary state replay, tables and SVGs. Nonconvex solver trajectories can differ with numerical libraries.

In base MATLAB R2022b run `r = check_wave()` here. For the remaining controls use `check_wave([], 'scalar')` and `check_wave([], 'center')`. To check a fresh primary run use `check_wave('rerun')`. The MATLAB code uses the shared gain formulas and independently constructs all specular links and dense moments. Its seven maximum absolute residuals cover individual SINR, minimum SINR, power-step upper bound, watts, normalized protected-terminal interference, excess watts and excess normalized interference in that order. Across 3,456 endpoints, the [recorded results](native.json) give a maximum individual SINR difference below 4.27 × 10⁻⁷. For the primary model the largest excesses after independent geometry reconstruction are below 6.92 × 10⁻⁸ W and 4.68 × 10⁻¹⁰ noise units. MATLAB replays the three main solution banks. The command-transfer and exact-distance allocation controls have separate dense Python checks.

## 中文说明

本页保留主试验。[相位精修对照](../polish-figures/README.md)另从相同主解、相邻档相位和统计波束方案的相位出发。对 51/72 项，所得可行值超过全部输入相位各自的功率优化上界至少 0.000001。这个结论限定在同一发射策略类别内，无法证明相位已全局最优。[逐步推导与停止记录](../polish/README.md)还给出 72 条入选路径中 12 条未直接通过角度门槛的处理方式。

主图 2–12 全部按新几何从头求解。三颗卫星非相干协作，六位用户各自使用一块独立 RIS。直达和级联链路按同一列信道相位约定计算，星上阵列与 RIS 单元方向由实际坐标展开，RIS 到用户采用球面相位。卫星长链路在主求解中使用远场近似，再按单元间实际距离复评。[图 13](figure-13.svg) 在新几何下重测单起点内核，[三起点图](three-starts.svg) 另列实际搜索预算。相同机器和同一进程中还交错复测了早先的有符号方向版本，见[同轮计时表](clock-pairs.csv)。机器、库和求解轨迹都会影响耗时，不能把绝对时间差归因于单一算法改进。

图 2–11 的纵坐标为线性最低 SINR。图 12 把同一组公平性设计中六位用户各自的频谱效率相加，单位为 bit/s/Hz。图 11–12 固定总天线数 48、总功率 150 W，单星同时给出 6 × 8 和 4 × 12 两种排布。主表的 1,360 行由 216 个去重配置、1,152 个设计端点组成。每个设计的六个用户值、功率、保护端干扰和固定相位上界均可核对。

在每星 50 W、保护端归一化门限 0.06、每块 RIS 有 25 个子面、末段莱斯因子 10 dB 时，卫星因子 20 dB 的 AP-AO 最低 SINR 为 6.83954，双时间尺度 TS 为 5.52211。卫星因子降至 0 dB 时，两者分别为 2.75155 和 3.46411。原始 1,656 个相位起点有 5 个出现功率步间隙超限。M006 选定相位后补做 14 轮价格约束修正，S079 和 S086 各有另两个合格起点。最后全部 1,152 个端点通过固定相位功率检验。

三种 RIS 方案在 120 个三星配置上均胜过各自无 RIS 基线。0 dB 的 54 组中双时间尺度 TS 均高于 AP-AO，10 和 20 dB 的 66 组中 AP-AO 均较高。图 11 对比北纬 1.25° 的单星，三星 96 组全胜。对比北纬 2.5° 的单星，三星只赢 12 组。图 12 仅覆盖北纬 1.25° 的单星对照。独立求解在图 2–5 有 4 处小幅回落，另做的 440 次相邻预算功率重分配均通过检验，81 次沿用先前相位，最大增益为 0.37409。

逐相邻点核对信道和增益不变后，另绘保留可行相位的[图 2](retained-02.svg)、[图 3](retained-03.svg)、[图 4](retained-04.svg)、[图 5](retained-05.svg)。这一步每处多解一次功率分配，额外计时包含稠密矩阵复评。对应叠图和六用户数据见上表及[相邻对照](adjacent.csv)。

[中文实证报告](REPORT.zh.md)给出具体反转与边界。新几何下，照搬旧控制、只更新发射端、相位和发射端均重解，胜过各自直达基线的次数依次为 0/360、264/360、360/360。轨道全链按精确单元距离复评，606/1,152 项需要超过 10⁻⁷ 的统一功率回缩。保持波束方向重新分配后，最低 SINR 对主解的比值为 0.998285–1.000178。

详细推导见[相位与锚点](MODEL.md#中文要点)。[重新优化对照](refits.csv)与[原样代入诊断](held.csv)分别回答重新调参后能达到什么水平，以及原波束、系数和相位跨模型使用会发生什么。超出预算时统一按最小必要比例缩放发射功率，并保留原始值。相位搜索为非凸局部优化，固定相位功率步上界不可外推为联合全局最优。运行方法与命令见上方。
