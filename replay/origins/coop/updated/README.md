# Cooperative downlink with signed array directions

**Earlier signed-angle comparison.** For the main figures with consistent propagation phases, see [Figures 2–13](../propagation/README.md) and the [updated checks](../propagation/REPORT.zh.md). The stop counts, local decreases and timings on this page refer only to the signed-angle control.

**本页记录较早的有符号角度对照。** [当前主图](../propagation/REPORT.zh.md)统一了传播相位约定，并在新约定下重新求解。以下各图的计算预算、计时和收敛统计只适用于本页的对照。

[中文说明](README.md#中文说明) · [All simulation points](curves.csv) · [Processing times](clock-summary.csv) · [Checks](audit.json) · [MATLAB replay](native.json)

These twelve panels come from fresh six-terminal calculations. The solver takes physical settings, channel equations and starting phases. The plotting code uses only the new states in `states/` and [new clock groups](clocks.json). No published curve or archived phase vector supplies an ordinate. The older [reconstruction and historical comparison](../README.md) remain available separately.

![Protecting a ground terminal while serving six LEO users](figure-04.svg)

## Figures

| Quantity varied | First panel | Second panel | Third panel |
| --- | --- | --- | --- |
| Per-satellite power | [2 · Both factors 20 dB](figure-02.svg) | [3 · Both factors 0 dB](figure-03.svg) | |
| Protected ground-terminal limit | [4 · LEO 20 dB](figure-04.svg) | [5 · LEO 0 dB](figure-05.svg) | |
| Number of RIS subsurfaces | [6 · LEO 20 dB](figure-06.svg) | [7 · LEO 0 dB](figure-07.svg) | |
| RIS-to-terminal Rician factor | [8 · LEO 0 dB](figure-08.svg) | [9 · LEO 10 dB](figure-09.svg) | [10 · LEO 20 dB](figure-10.svg) |
| Three satellites and a single satellite | [11 · Minimum SINR](figure-11.svg) | [12 · Sum spectral efficiency](figure-12.svg) | |
| Method cost | [13 · Wall and CPU time](figure-13.svg) | [Per-call statistics](clock-summary.csv) | [All timed groups](clocks.json) |

Figures 2–10 give the minimum SINR in linear units. Each uses a common vertical range across its four panels. The first three compare each design family against its direct baseline. The fourth places three RIS strategies on the same axes. In particular, comparing the two-timescale and statistical designs uses the same transmit and protection budgets. Curves join actual evaluated settings. There is no monotonicity filter.

## What the new calculations show

- For all 120 distinct three-satellite settings, each of AP-AO, MR-S-TS and MR-TTS-TS beat its own no-RIS baseline. The smallest ratios across these settings were 1.200, 1.191 and 1.081, respectively.
- The ranking depends on fading. MR-TTS-TS beat AP-AO in all 54 cases at a 0 dB satellite factor. AP-AO led in the other 66 cases at 10 or 20 dB.
- The three-satellite design beat the 1.25° single-satellite control in all 96 matched minimum-SINR comparisons across the two layouts, two factors, two methods and twelve limits. At 2.5° it won only 12 of 96. The favorable subset used MR-TTS-TS at 20 dB against a 4 × 12 single-satellite array. Architecture claims depend on geometry and the operating point.
- Across 1,656 initial phase trials, one AP start at 6 dBW missed the intermediate fixed-phase power tolerance. Its largest relative gap was $6.67\times10^{-7}$. The other starts furnished a converged selected design. All 1,152 retained power allocations passed their checks, with the largest relative fixed-phase gap below $9.82\times10^{-8}$.

The dense Python reconstruction differed from the saved quantities by less than $5.6\times10^{-12}$. Independent MATLAB geometry gave a maximum per-user SINR difference of $2.01\times10^{-7}$. With those independently reconstructed directions, the largest excesses from applying the saved Python designs were $1.09\times10^{-7}$ W per satellite and $1.74\times10^{-9}$ in normalized GT leakage. Both precision checks and all seven MATLAB residuals are preserved. The geometry comparison uses freshly constructed steering vectors on both platforms.

## Increasing the budget without discarding a feasible phase design

Figures 2–5 include five small drops in minimum SINR as the power or interference allowance increases. The largest is 0.00707. A new local phase search can settle at a different point. PA can also inherit phases optimized for another beam family. The feasible set of the full problem still grows as the budget loosens.

[The continuation experiment](continuation.py) checks every adjacent step of every method in Figures 2–5. It carries the previously retained phase vector to the next budget, solves the power problem afresh and independently reconstructs the resulting beams, received powers and GT interference. It then keeps the stronger of the two feasible designs, with a numerical tie tolerance of $10^{-9}\max(1,\mathrm{SINR})$. The PA variant can therefore reuse phases from the preceding adaptive run. The [separate table](continuation.csv) makes this extra operation explicit and preserves the three-start results in the main graphs.

All 440 additional power designs passed the fixed-phase checks. The carried phases were selected 84 times. The largest gain was 0.316755 in Figure 4 at limit 0.12 for statistical TS, from 9.170642 to 9.487397. The continuation sequence had no decreases exceeding the numerical threshold of $10^{-6}\max(1,\mathrm{SINR})$. These gains measure sensitivity to initialization and extra computation on a fixed channel grid.

## What changed

The three LEO satellites transmit noncoherently. With one RIS per user, adaptive precoding alternates transmit beams and phases (AP-AO). Statistical matched beams (MR-S) use channel means. Two-timescale matched beams (MR-TTS) use an instantaneous matched direction and slower power and phase variables. PA takes the adaptive phases and recomputes power. TS uses its own phase search and power refresh. The [model derivation](../METHODS.md) specifies the objective, angular blocks, conditional fourth moments and fixed-phase power bounds.

- Each planar array retains both signed transverse direction cosines. A single unsigned azimuth can alias two directions across an array axis.
- The protected terminal sees leakage from each beam through that beam's own user covariance. For instantaneous matching, the power coefficient is the trace of the channel second moment. Desired signal uses the square of that trace. The self-interference term uses a conditional fourth moment and separate users contribute through covariance products.
- Every endpoint uses one consistent set of phases, beams and powers. The saved user SINRs are replayable directly. Summing the six individual logarithms in Figure 12 avoids an assumption of exactly equal user SINRs.
- A nominal single-satellite geometry with 48 elements leaves its aspect ratio unspecified. Figures 11–13 include 6 × 8 and 4 × 12 layouts. The latter continues the four-row convention of earlier size experiments. Every architecture has 48 transmit elements and 150 W in total in Figures 11 and 12. The comparison is conditional on these terminal locations and the chosen layouts.

## Physical grid

The [simulation entry point](clean_model.py) constructs every parameter level analytically. The default antenna arrangement is three 4 × 4 satellite arrays at latitudes −2.5°, 0° and 2.5°. Each transmits up to 50 W. Six user locations and empirical link gains follow the [six-terminal setup](../geometry.py). Each RIS has 25 subsurfaces by default. The default terrestrial factor is 10 dB. The interference limit is normalized by receiver noise power. The standard value is 0.06.

| Panels | Sweep |
| --- | --- |
| 2, 3 | One-dB increments in transmit power from 0 to 15 or 18 dBW. The power in watts is $10^{x/10}$. The satellite and ground factors are equal within each panel |
| 4, 5 | Normalized interference limits from 0.01 through 0.12 in steps of 0.01 |
| 6, 7 | Five RIS rows and one through nine columns |
| 8–10 | Terrestrial factor from −12 through 30 dB in steps of 3 dB |
| 11, 12 | The same 12 limits at satellite factors 0 and 20 dB. The single-satellite latitude is 1.25° or 2.5° for Figure 11 and 1.25° for Figure 12 |
| 13 | Satellite and ground factors 10 dB. A three-satellite system with 25 or 15 subsurfaces and a single satellite at 1.25° with 25 subsurfaces for each layout |

Across the display grid, 120 distinct three-satellite cases and 96 single-satellite cases supply 1,152 physical endpoints. Reused settings and separate rate displays give 1,360 rows in Figures 2–12. The `x` column in the table follows each horizontal axis. `watts` is the power budget per satellite. `fixed_upper` and `relative_gap` refer to the **minimum SINR power problem at fixed phases**, even for a rate display. They do not bound the joint nonconvex search or the sum rate.

Six terminals are established for the later interference experiment. Their use across the other panels is a stated reconstruction choice. The link model includes aggregated subsurface spacing and a prescribed ground coefficient. It does not claim measured hardware efficiencies or a general ranking over satellite constellations.

## Reproduce offline

Use Python 3.12, NumPy and SciPy from this directory. The release calculations use one numerical-library thread. For equivalent timing conditions, set `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` to 1 before starting Python. The adjacent parent directory supplies the physical solver modules.

```sh
python -B render.py
python -B -m unittest test_clean
python -B continuation.py
python -B clean_model.py --list
python -B clean_model.py --case 29
```

The first three commands verify the released files. The tests include a fresh eight-method calculation with Python file access and NumPy data loading disabled during the solve. The last command starts a single new design from its physical inputs. To generate a completely new results directory, use an unused path in all four commands.

```sh
python -B clean_model.py --all new-run
python -B clean_timing.py new-run
python -B render.py --new new-run
python -B continuation.py --new new-run
```

Run the independent MATLAB R2022b checks from the same working directory. No optimization toolbox is needed to verify the saved designs.

```matlab
addpath('..')
summary = check_revised();
% After generating a separate Python run, use the following call.
summary_new = check_revised('new-run');
```

Three initial phases are tried for each independent phase optimization. One aligns reflected paths to each terminal's strongest direct link. The other two use deterministic independent uniform draws with the phase-start seeds in [angles.py](../angles.py). The solver prioritizes trials that meet its stopping criteria and then compares the physical objectives. All attempt summaries are retained in the state files. Failed starts and unresolved winners, if any, are listed by group in [audit.json](audit.json).

Figure 13 times a single-start kernel after channel construction and precomputation of its inputs. In particular the PA timer excludes the preceding adaptive phase design. These timings describe incremental method costs. Each of 24 method and layout pairs receives one warm-up and five timed groups, each spanning at least half a second on both clocks. The chart shows the range and median of per-call times across groups. Timing depends on processor, library and system load. A reproduction can also settle at different local phases under another numerical library.

## 中文说明

**数值结论**　三颗卫星的 120 组不同物理条件下，AP-AO、MR-S-TS 与 MR-TTS-TS 都超过各自的无 RIS 对照。卫星链路莱斯因子为 0 dB 时，54 组都是双时间尺度 TS 较高。卫星因子为 10 或 20 dB 时，66 组都是自适应 AO 较高。与纬度 1.25° 的单星对照比较，三颗卫星在 96 项最弱用户 SINR 配对中均占优。将单星放在 2.5° 后，三颗卫星只在 12 项中占优，说明卫星位置和阵列形状会实质影响比较。

**收敛与复核**　共 1,656 次相位优化尝试，有 1 个 AP 候选在功率更新中未达到间隙阈值，已留在明细中。全部 1,152 个最终功率解通过核验。独立 MATLAB 几何复算的最大单用户 SINR 差约 2.01e-7，最大每星功率超量约 1.08e-7 W，最大保护门限超量约 1.74e-9。此处保留跨平台残差。

这里给出多星、多 RIS 论文图 2 至图 13 的有符号角度对照。程序从卫星、六个终端和地面保护站的几何位置出发，独立构造信道、生成初相位并优化。画图直接读取本目录的新解和实测时间。旧图读数、旧图坐标表和存档相位均不参与这条计算链路。[旧复现与差异对照](../README.md) 单独保留。

**保留的研究问题**　三颗低轨卫星非相干协作，为每个用户部署一块 RIS，在每星功率和受保护地面站干扰预算下提高最弱用户的 SINR。新图分别呈现自适应预编码、统计匹配波束和双时间尺度匹配波束。PA 复用自适应方案的 RIS 相位后重新分配功率，TS 采用自己的两阶段相位设计。每种方法都有相同物理约束下的无 RIS 对照。

**主要修正**　使用两个有符号方向余弦计算阵列响应，避免把阵面两侧的方向折叠到同一方位角。对地面站泄漏按用户分别算协方差，修正固定取最后一个用户列的索引问题。瞬时匹配波束的平均功率采用信道二阶矩的迹，自干扰通过条件四阶矩计算，其他用户干扰按协方差乘积核算。最终功率、相位和六个用户的 SINR 对应同一组可行解。关于源程序、模型假设和早期重建的区别，详见[来源与修正说明](../SOURCES.md)。

**如何读图**　[图 2](figure-02.svg) 和 [图 3](figure-03.svg) 对每颗卫星按 1 dB 等步长扫功率。[图 4](figure-04.svg) 和 [图 5](figure-05.svg) 改变保护门限，门限以接收机噪声功率归一化。[图 6](figure-06.svg) 和 [图 7](figure-07.svg) 改变每面 RIS 的子面数。[图 8](figure-08.svg)、[图 9](figure-09.svg)、[图 10](figure-10.svg) 改变 RIS 至终端的莱斯因子。图中展示所有指定参数点，不做强制单调处理。

**阵列与速率**　[图 11](figure-11.svg) 的三颗卫星各有 16 单元、50 W，单颗卫星有 48 单元、150 W。单星阵列的行列比例未确定，图中同时列出 6×8 与 4×12，并分别检查纬度 1.25° 和 2.5°。[图 12](figure-12.svg) 复用相同波束与相位，按六个用户各自的 SINR 求和速率，单星对照取 1.25°。六终端设置在后期干扰实验有直接依据，延用到其他图时属于条件化仿真。

**为什么个别点会回落**　图 2 至图 5 中，预算放宽后有 5 个相邻点出现小幅回落，最大 0.00707。独立的局部求解可能进入不同相位解，PA 还会受到上游自适应相位变化的影响。为检查这类偏差，[补充实验](continuation.csv) 对每一个放宽预算的步骤都保留上一点的可行相位，在新预算下重新分配功率，并按物理公式复算信号与干扰。440 个额外候选全部通过固定相位检查，84 次选择了沿用相位的候选。图 4 门限 0.12 处，统计 TS 从 9.170642 提高到 9.487397。本页图表保留原定三起点算法。补充表记录了额外计算的作用。

**实际耗时**　[图 13](figure-13.svg) 比较单起点核心操作的 CPU 时间和墙钟时间。每种方法、每种配置先预热一次，再做 5 组成组计时，每组两种计时均至少累计 0.5 秒。先按调用次数折算，再给出中位数与范围。计时不含预建信道和已有输入的生成，例如 PA 计时不含此前自适应相位设计。[原始计时记录](clocks.json) 公开每组用时及调用次数。

**离线核验**　在当前目录使用 Python 3.12、NumPy 和 SciPy 运行 `python -B render.py` 与 `python -B -m unittest test_clean`。MATLAB R2022b 中先运行 `addpath('..')`，再运行 `check_revised()`。若从头重算，按照上方四条 `new-run` 命令依次完成新解、计时、制图与相邻预算补充实验。新运行的本机计时可有差异。各图中的功率上下界只针对给定相位，不能据此推断非凸相位设计达到全局最优。
