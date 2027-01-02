# Cooperative multi-satellite and multi-RIS beamforming

**新版[图 2–12](propagation/README.md)、[图 13](clock9/README.md)与[算法对照](propagation/REPORT.zh.md)** 统一各路径的符号，按终端与每个反射单元之间的实际距离设计相位。图 13 按原刊图注的 10/9 dB 重新计时，早期的 10/10 dB 对照也可查阅。[推导与独立算例](theory/README.md)从输入重算图 4 一组八个端点。

[只用 18 个源文件重新求解](regeneration/README.md)时，暴露出一个中间量的零除风险。利用对偶恒等式[修正零边际处理](guarded/README.md)后，从头重算 3,494 个线性规划步骤。60 次零值直接回退，216 个配置和 1,152 个端点全部重现。11 幅主图与曲线表均逐字节相同。首次遇到零值的[实际输入](guarded/witness.json)可核对。此处修复的是公开 Python 求解器。

[Recompute from source only](regeneration/README.md) · [Zero-price correction and the dual argument](guarded/README.md) · [All 1,152 numerical endpoints](guarded/endpoints.csv) · [Additional refinement of Figures 4 and 5](polish-figures/README.md)

**[保留主图，另看相位精修](polish-figures/README.md)**　图 4、5 的 72 个配置从 152 条路径继续搜索。图 4 统计匹配与瞬时匹配的最弱 SINR 中位增幅分别为 5.42% 和 5.26%，两档相对次序改变。图 5 的两种匹配中位增幅均低于 0.05%。[重求功率的相位导数、上界和停止条件](polish/README.md)解释这些结果。

[IEEE JSAC article](https://doi.org/10.1109/JSAC.2024.3460068) · [Parameter evidence](SOURCES.md) · [Derivations](METHODS.md) · [All readings](comparison.csv) · [Checks and comparisons](summary.json)

三颗低轨卫星为六个终端发送相互独立的数据流。每个终端附近部署一面 RIS，三颗卫星共享该面板的相位设置。目标是在逐星功率和对地球同步系统的总干扰约束下，提高最弱用户的 SINR。本文重新实现了统计信道下的自适应预编码、统计和双时间尺度下的匹配预编码，以及相位复用和独立两阶段设计。

The simulation evaluates the weakest of six terminals sharing a protected band. Three LEO satellites send independent streams, coordinated through their precoders and one RIS per terminal. All designs enforce a power limit per satellite and an aggregate interference budget at one protected terminal. The article's minimum SINR is in linear units. The rate is the sum of six individual spectral efficiencies.

![Interference and RIS size sweeps for cooperative beams](overview.svg)

## Which comparison to use

- **Base** reproduces the angle convention in the recovered six-user implementation. **Signed** preserves both directional signs. Both use corrected power and interference formulas. The [archival comparisons](archive.json) retain evidence from the older formulas separately.
- **AP-AO** alternates adaptive beam and RIS updates using statistical CSI. **MR-S** matches the mean channel. **MR-TTS** adapts to the instantaneous channel and retains the slow phase and power design. **PA** transfers the AP phases to matched beams. **TS** chooses phases directly with a smoothed minimum, then reallocates power. **NoRIS** is the corresponding direct baseline.
- **Joint** and **Route** are optional improvements. Joint refines the phases through the optimal power step. Route adds four initializations for the equatorial terminals to the adaptive design and transfers the chosen phases to matched beams. The article-method columns remain separate.

图 4、5 的六终端配置得到作者确认。其他图按同一配置计算，属于有条件的复现。历史参数表和[早期两用户结果](../../strict/validation/cooperative-figures-20261229/README.md)一并保留。旧存档、新仿真和论文读图值分别报告。图上读数只在优化完成后进入对照表。

## Which method helps the weakest user?

At 50 W per LEO, a normalized GT limit of 0.06 and terrestrial Rician factor 10 dB, the signed-angle reconstruction gives the following minimum SINRs. This table uses the **earlier signed geometry** for Figures 4 and 5. The [revised model](propagation/README.md) gives an AP-AO value of 6.83954 at 20 dB instead of 6.8418.

| LEO factor | AP direct | AP-AO | MR-S direct | MR-S-TS | MR-TTS direct | MR-TTS-TS |
|---|---:|---:|---:|---:|---:|---:|
| 20 dB | 3.0985 | **6.8418** | 2.7567 | 5.5357 | 2.7730 | 5.5333 |
| 0 dB | 1.2674 | 2.7541 | 1.2182 | 2.5881 | 2.3632 | **3.4676** |

在这两个工作点，三类波束各自使用 RIS 后的最弱用户性能均有提升。直视路径较强时，统计信道下的自适应设计占优。散射较强时，允许发射端按瞬时信道调整匹配波束的双时间尺度方案取得更高的最低 SINR。这里没有扣除瞬时信道估计及反馈开销。

The results support different choices in different propagation regimes. Statistical adaptive precoding leads at the stronger line of sight. With more scattering, instantaneous matching benefits from information unavailable to a purely statistical beam. Channel acquisition and signaling overhead are outside these rates.

## Reproduce the corrected model  /  新版复算

从本目录进入 [guarded](guarded/README.md)，运行 `python -B run_prices.py --out fresh`。它从源码计算图 2–12，并在价格为零时执行回退。图 13 按 10/9 dB 重新计时，另见[计时脚本](clock9/README.md)。

For the corrected propagation model, run `python -B run_prices.py --out fresh` inside `guarded/`. These are the 216 settings and 1,152 endpoints. Use [the separate clock measurement](clock9/README.md) for Figure 13.

## Reproduce the earlier geometries  /  旧版两套几何

Run in this directory with NumPy and SciPy. The recorded environment used Python 3.12.16, NumPy 2.3.5, SciPy 1.18.1 and one BLAS thread. Use a fresh name for each output directory or file. The scripts need no network access, proprietary data or external optimizer.

```sh
python -B -m unittest test_design test_release
python -B study.py new-point --case 29 --signed
python -B charts.py new-figures
```

第一条命令核验已发布数据。第二条从坐标、链路增益和信道统计量重新优化图 4 中干扰上限为 0.06 的点，并生成独立的信道样本。第三条按照对照表重绘全部图。只需查看单个方法或设置时可运行 `python -B experiment.py --list` 和 `python -B experiment.py --case 29`。

For both earlier banks use `python -B study.py new-study --all`. This resolves the two 157-setting banks and the additional antenna-shape controls. It remeasures the kernels for Figure 13, checks the endpoints and writes new tables and SVGs. Floating-point libraries can change the selected local solution. Timings depend on the machine. The [reference folder](../../strict/validation/cooperative-figures-20261229/README.md) must stay in the repository for the article comparison. Individual designs can run independently of it.

In base MATLAB R2022b run `report = check_study()` here. The [results](matlab-entry.json) separately identify 314 main settings, 96 alternative aperture settings and eight row/column orientation checks. For a second check using identical inputs, create `python -B shared.py geometry-data.mat` and run `check_six('geometry-data.mat')`. These routines reconstruct the beamformers, received powers, per-satellite loads, protected-link interference and fixed-phase price bounds. Python performs the optimization. The MATLAB code uses independent dense formulas for verification.

## Checks and corrections  /  核验与修订

- **Historical comparison.** An older result block agrees with the 36 Figure 4 readings for AP-AO, MR-S-PA and MR-TTS-PA to within 0.00016. Its row labels and repetition history are incomplete. The [provenance notes](SOURCES.md) distinguish stored numbers from interpretations and explain the two- and six-terminal branches.
- **Interference protection.** In one stored TTS-PA design the original coefficient reported 0.120000. Correcting the direct-user index gives 0.120142 for a budget of 0.12. At those same phases, a uniform power reduction yields minimum SINR 7.8941. Reallocation under the corrected model gives 7.9028. Conditional moments also repair the desired-link variance and matched-beam power normalization.
- **Independent verification.** [MATLAB checks](matlab-check.json) cover 3,724 designs across both main simulations. With identical channel inputs the maximum individual SINR difference is below 3.6 × 10⁻¹². Reconstructing the geometry independently gives a maximum of 6.3 × 10⁻⁷. Small floating-point differences in the array phases can move a tightly active constraint. In that reconstruction the largest excesses were 1.35 × 10⁻⁷ W per satellite and 3.24 × 10⁻⁹ in normalized interference.

历史程序有一处交叉项把用户索引固定在最后一列。修正后，原存档的保护约束略有超限。保持相位不变重新分配功率，能够恢复可行性。新程序还修正了双时间尺度波束的功率归一化和四阶矩。每个固定相位方案都附有可行值与功率步上界。相位优化仍是非凸问题，不能据此宣称联合全局最优。

## Figure-by-figure comparison  /  各图对照

Each row gives absolute differences from the article readings. **Earlier** uses the [previous Python study](../../strict/validation/cooperative-figures-20261229/README.md), with two users outside Figures 4 and 5. **Base** and **Signed** use six. For Figures 11 and 12 the initial single-satellite assumption is 6 × 8. The alternative 4 × 12 result is drawn in purple and reported separately below. The largest discrepancy in the initial single-satellite reconstruction motivated checking that assumption. A mean here is over plot readings, so repeated parameter combinations can contribute to several panels.

| Fig. | Sweep | Readings | Earlier mean | Base mean | Signed mean | Base peak |
|---|---|---:|---:|---:|---:|---:|
| [2](figure-02.svg) | Power, 20 dB | 88 | 6.1043 | 0.06498 | 0.06430 | 0.38147 |
| [3](figure-03.svg) | Power, 0 dB | 104 | 1.9740 | 0.01968 | 0.01841 | 0.23931 |
| [4](figure-04.svg) | GT limit, 20 dB | 96 | 0.03410 | 0.03649 | 0.02459 | 0.27850 |
| [5](figure-05.svg) | GT limit, 0 dB | 96 | 0.07194 | 0.06288 | 0.06262 | 0.25930 |
| [6](figure-06.svg) | RIS size, 20 dB | 72 | 6.2809 | 0.09120 | 0.07592 | 0.72941 |
| [7](figure-07.svg) | RIS size, 0 dB | 72 | 2.9828 | 0.07304 | 0.06425 | 0.34135 |
| [8](figure-08.svg) | Ground factor, LEO 0 dB | 120 | 1.8812 | 0.06941 | 0.06286 | 0.26513 |
| [9](figure-09.svg) | Ground factor, LEO 10 dB | 120 | 3.5924 | 0.05355 | 0.04933 | 0.19283 |
| [10](figure-10.svg) | Ground factor, LEO 20 dB | 120 | 4.1519 | 0.05468 | 0.04103 | 0.27595 |
| [11](figure-11.svg) | Architecture, minimum SINR | 144 | 8.3246 | 0.29759 | 0.29896 | 4.5531 |
| [12](figure-12.svg) | Architecture, sum rate (bit/s/Hz) | 96 | 4.3966 | 0.33966 | 0.32421 | 2.3217 |

**Array shape matters.** The precursor's antenna sweep kept four rows. Extending it to 48 elements gives 4 × 12. On single-satellite readings alone, the mean absolute error with recovered angles falls from 0.41187 to 0.03453 in Figure 11 and from 0.57534 to 0.01726 bit/s/Hz in Figure 12. All 48 adaptive minima and 24 adaptive rates agree within 0.001 under this assumption. The two-timescale matched beam is less exact, with respective mean errors 0.06901 and 0.03442. The [alternative design records](aperture.py) and the 6 × 8 controls are both retained.

![Antenna dimensions and the two-stage matched beam](aperture.svg)

天线总数相同，排布方式也会影响结果。沿用早期程序固定四行的思路，单星天线改用 4 × 12 排布后，图 11、12 的单星自适应方案共 72 个读数均与重算值相差不到 0.001。这为恢复原始设置提供了证据。论文未明示该长宽比，双时间尺度曲线仍存在差异。图 2 的 11 个直达自适应基线点也更接近 10 dB 的独立对照，最大偏差不到 0.000073。主图仍保留图注的 20 dB 条件。

## What changes with the design  /  设计与数值稳定性

Across the 109 distinct three-satellite settings, the RIS improves AP-AO, MR-S-TS and MR-TTS-TS over their matching direct baselines in every setting with either angle convention. The median signed-angle ratios are 2.17, 2.05 and 1.58. MR-TTS-TS leads AP-AO in all 48 settings at 0 dB. AP-AO leads in all 61 settings at 10 or 20 dB. These findings pertain to the selected six-user geometry.

Three satellites outperform the single satellite at 1.25° for both plotted beam families in all 24 matched comparisons of minimum SINR and all 24 comparisons of sum rate per family. At 2.5°, single-satellite AP-AO leads in all 24 minimum-SINR comparisons. For the two-timescale matched beam, three satellites lead in 12 of 24 comparisons with the 4 × 12 single-satellite array and in none with the 6 × 8 array. The 4 × 12 counts agree with the article.

**Initialization and residuals.** Two of 2,538 main starts missed an intermediate power-gap target of 2 × 10⁻⁷ by about 5 × 10⁻⁹. Another start passed in that setting. Every selected fixed-phase solution in the two main banks has a relative price gap below 7.6 × 10⁻⁹. Plain random restarts improved the valid deterministic initialization by more than 10⁻⁶ in only one comparison. Starting from four physically distinct edge-satellite assignments improved AP over the joint seed in 76 of 109 base settings and 75 signed settings. In Figures 4 and 5 the 24 base AP diversity minima differ from the graphic by less than 0.00084. The transferred phases can worsen matched-beam performance.

**Sampling.** Each of the 314 main and 96 alternate settings uses 1,000 draws after optimization. Draws are paired across beam families and shared across compatible settings. The 95th percentile of absolute errors divided by estimated standard error was 1.88 for individual base SINRs, 1.66 for signed SINRs and 2.10 for the alternate aperture. The corresponding maxima were 3.91, 3.22 and 4.25. These are descriptive checks across correlated estimates. [All diagnostics](summary.json) retain the harder cases.

### Keeping gains when a budget is relaxed

Independent local searches occasionally switch to a poorer solution even when the previous point is feasible. Across the two angle conventions we checked 440 adjacent power or GT-limit pairs. The original AO and TS methods had eight decreases larger than 10⁻⁶. The joint refinement retained four. [Reallocating the preceding phases](budget.py) and keeping the better of that solution and the current joint design improved 43 points, with **no remaining decrease above 10⁻⁶**. Each replacement has [reconstructible coefficients and prices](budget.json). The largest improvement was 0.90640 to 1.11062 in minimum SINR at the single satellite's 1.25° offset, 0 dB and limit 0.07. The main figure curves remain as independently optimized.

One of 872 extra association starts missed its checks. One signed-angle joint refinement reached the 60-step limit at case 116. Its final angular gradient infinity norm was 8.58 × 10⁻⁷. Optimizer termination can also occur on a small objective change. The largest joint gradient infinity norm among accepted designs was about 4.23 × 10⁻⁵. These records support feasible improvements with a conditional power bound. Joint phase stationarity is not guaranteed.

随机多启动的收益不大。按赤道两位用户与边缘卫星的不同配对方式构造初值，能更有效地探索不同解。另一个改进是放宽功率或干扰上限时，同时保留上一步的可行相位，按新上限重算功率，并与当前解比较。440 对相邻设置中有 43 个点得到改进，每个替换点都有可核验的设计参数。改进结果单独存放，图中仍能看到原方法的局部回落。

## Figure 13  /  耗时复测

Use the [10/9 dB measurements](clock9/README.md) for the journal caption. The following benchmark records an earlier implementation.

[Figure 13](figure-13.svg) compares the article's 36 historical bar readings with new measurements. The table gives median wall time / process CPU time in **milliseconds per call**. Each of the 18 cells uses five groups. Both clocks accumulate at least 0.5 s in every group before division by the number of calls. The [90 group records](grouped.json) cover 23,266 timed calls.

| Kernel | 3 × 16, M = 25 | 3 × 16, M = 15 | 1 × 48, M = 25 |
|---|---:|---:|---:|
| AP-NoRIS | 2.86 / 2.86 | 2.89 / 2.89 | 2.99 / 3.01 |
| AP-AO | 17.47 / 17.78 | 15.86 / 15.63 | 14.30 / 14.29 |
| MR-S-PA | 0.728 / 0.727 | 0.728 / 0.726 | 0.778 / 0.780 |
| MR-S-TS | 242.16 / 239.58 | 57.10 / 57.29 | 21.50 / 21.48 |
| MR-TTS-PA | 0.759 / 0.772 | 0.752 / 0.752 | 0.805 / 0.804 |
| MR-TTS-TS | 293.16 / 289.06 | 68.07 / 68.36 | 27.03 / 27.14 |

The [single-call records](timings.json) and [first timing plot](figure-13-single.svg) show why longer groups matter. Submillisecond kernels often read zero CPU time under single-call timing. Each PA time assumes the AP phases are already available. Setup, warm-up and prerequisite operations are excluded. The historical MATLAB timings and the current Python timings use different implementations and machines. Run `python -B grouped_time.py new-times.json` for the grouped benchmark only.

每个方案和配置都先预热，再分 5 组重复计时。每组累计的墙钟和进程 CPU 时间都达到半秒后，再按调用次数折算，避免短任务读数经常为零。相位复用的耗时只包括拿到相位后的功率分配。历史机器、软件和求解器均有差异，这组数据适合比较当前实现内部各算法的开销。
