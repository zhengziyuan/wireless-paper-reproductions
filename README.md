# Wireless paper reproductions

Six wireless studies by Ziyuan Zheng and collaborators. [Results by figure](replay/coverage/GALLERY.md) · [Run the solvers](#run-a-local-check) · [Papers](#papers-and-earlier-implementations) · [MIT](LICENSE)

## 中文导读

**[先看 8 页简明读本](start/Short-guide.pdf)**　每页讲一个问题，配一组数字。想看完整结果，可以按论文和图号找。

| 想看什么 | 从这里开始 |
|---|---|
| 每张图怎么得到的 | [75 个仿真图号](replay/coverage/GALLERY.md) · [从输入开始的计算记录](replay/coverage/RECOMPUTED.zh.md) · [图册 PDF](reading/Chartbook.pdf) |
| 原程序哪里有问题，怎么改 | [23 项原程序错误](reading/Findings.pdf) · [全部问题和限制](replay/ISSUES.zh.md) · [修改前后数值](replay/NUMBERS.zh.md) |
| 模型、公式和参数 | [公式推导 PDF](reading/Derivations.zh.pdf) · [各图参数](parameters/README.md) · [旧版和改进版](replay/VERSIONS.zh.md) |
| 自己改参数、重新算 | [六篇可调算例](variations/README.md) · [下载独立计算包，约 820 KiB](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/variations/six-trials.zip) · [多星新增 11 档和感知修正](variations/MORE.zh.md) |
| 自己跑一次 | [多星图 4、5 独立计算包](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/start/fig45.zip) · [六篇小算例](quickstart/INSTRUCTIONS.md) · [核验结果](verification/README.md) |

**多星多 RIS 图里的 Refined 是什么？** Original 是第一轮复算。Refined 是在同样的功率和干扰限制下，继续调反射相位、分配发射功率，有时再换个起点，最后留下的最好可行方案。两组数都从模型算出。旧图只用来对照。

[继续优化后的图 4、5](angles/README.md)中，原来没通过角度检查的 12 项都已通过。72 项的最大变化只有约 $1.07\times10^{-11}$，曲线几乎完全重合。[下载两张图的完整计算包](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/angles/checked45.zip) · [查看二阶推导](angles/METHOD.zh.md)

[看 0.08 档的例子和运行方法](start/README.md) · [看图 4、5 的复算结果](replay/origins/coop/polish-figures/README.md) · [查六位用户的数值](start/scores.csv)

<details>
<summary>展开中文说明，逐篇查看方法、改进和适用范围</summary>

[14 页摘要](reading/Findings.pdf)每篇选一组对照，说明哪些改动影响结论。可在[仿真图册](reading/Chartbook.pdf)点页脚看数表，在[公式推导](reading/Derivations.zh.pdf)中查约束和优化条件。[离线参数对照](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/reading/Parameters.html)含全部 75 个图号的主图，保存为 HTML 后即可本地查询和比较。

**先跑一个小例子。** [下载六篇算例包 · 749 KiB](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/quickstart/six-examples.zip)，解压进入 `six-examples`，按[中文说明](quickstart/INSTRUCTIONS.md)安装依赖。运行 `python -B replay/independent_examples.py --paper cooperative-satcom --output one-solve`，就能用 17 份代码、零预存数据求解多星图 4 的一个点。运行 `python -B report.py one-solve satellite.html` 在本地生成八组方法的图表，展开即可逐一检查六位用户。六个小例子用于核对计算方法。各图的完整预算和样本另列在逐图记录中。

[逐图参数](parameters/README.md)把 75 张仿真图的设置整理成 4,160 行。点图号可查单位、取值、迭代预算和参数出处。打开仓库内的 `parameters/browser/view.html` 可并排比较两组参数。多星图 4 试搜 `method=AP-AO x=0.06`。下载后运行 `python -B parameters/check.py` 即可核对。另见[逐项验证记录](verification/README.md)。

[版本对照表](replay/VERSIONS.zh.md)保留旧版、新计算和可选改进的入口。[72 项数值对照](replay/NUMBERS.zh.md)并列给出各自的条件、改动和差值。[六份推导和可执行算例](replay/THEORY.zh.md)从信号模型讲到约束和停止判据。每个图号还列有[从输入求解的记录](replay/coverage/RECOMPUTED.zh.md)。想检查计算能否脱离历史图表，可单独运行[六个隔离算例](replay/EXAMPLES.md)。先看[六篇论文逐图入口](replay/coverage/GALLERY.md)，再看[原始实现的问题、修正与算法改进](replay/CORRECTIONS.zh.md)。每个图号都能查到新图和数据依据。[登记表](replay/ISSUES.zh.md)的 172 项中，23 项能定位到原程序的具体错误。其余包含复现勘误、参数选择、理论解释、算法和适用范围。原论文读图值只用来核对旧结果。仿真不会替代缺失的实测数据。

- [热点卫星](replay/origins/hotspot/INSTANT.md)用真实接收功率、全干扰和噪声计分。图 10 同时给出保护能力的数值上下界，单独列出放宽门限、分时调度和[控制中断概率](replay/origins/hotspot/RELIABILITY.md)的代价。[9.99% 和 10%](replay/origins/hotspot/risk-target/README.md)分别求功率区间。在 case 13 的两时隙整帧 AO 中，风险预算放宽 0.01 个百分点令平均速率增加 0.0002482 bit/s/Hz。把原数值根移回 9.99% 的保守端只损失约 9.32 × 10⁻⁹ bit/s/Hz。
- [多星多 RIS](replay/origins/coop/propagation/README.md)在每次设计中保留同一组波束下的六个用户结果。图 4、5 用户数已由作者确认，其他图的六用户设置属于重建选择。[逐起点复核](replay/origins/coop/spherical/pool/finish/matching-bound/continuation/README.md)给出了增加迭代的实际收益。单星与三星谁占优，取决于卫星位置和阵列长宽比等条件。另给出[独立重算](replay/origins/coop/spherical/regenerate/README.md)、[有限距离](replay/origins/coop/spherical/README.md)、[安装法向](replay/origins/coop/mount/NORMAL.zh.md)与[离地高度](replay/origins/coop/elevated/README.md)的独立实验。
- [双时间尺度可移动天线](replay/origins/ma/GUIDE.zh.md)保留慢时标选位置和快时标调波束的分工，检查最小间距、非负发射功率和独立样本性能。[统计目标穷举](replay/origins/ma/fullgrid/GUIDE.zh.md)与独立快衰落评分分开。等功率迫零还可以[直接积分算遍历速率](replay/origins/ma/inverse/DERIVATION.zh.md)。
- [旋转阵列通感](replay/origins/isac-kkt/README.md)把效用、和速率、方向图误差对应到同一组波束和转角。联合二阶优化后，再检查不同功率、权重和转角下[实际入选的解](replay/origins/isac-kkt/selected/README.md)。[桥径方向](replay/origins/isac-kkt/bridge/README.md)的对照分开检验指令转用、相位补偿与重新求解。[额外预算](replay/origins/isac-kkt/bridge/continuation/gains.svg)下 200 次效用改进中，52 次损失速率，48 次损失精度。
- [滑动超表面通信](replay/origins/mis/LINKS.md)逐方向核对阵面几何与位移。对固定位置的上界、可换位置的解以及多用户公平性的比较分别记录。给定行程后，再[联合调相和改道](replay/origins/mis/travel/joint/README.md)。
- [滑动超表面感知](replay/origins/mis/ECHO.md)保留两套噪声解释。对比优化解和闭式初值时同时报告最弱目标、旁瓣与迭代状态。[三组停点对照](replay/origins/mis/geometry-fields/README.md)区分图 8、10、14 的闭式主曲线和数值设计。图 15、16 按[两段传播的一阶相位](replay/origins/mis/illumination/README.md)复算电子相位约束，并保留原程序入射定义的对照。

在本地打开 `replay/coverage/changes.html`，可按论文、类别和关键词检索，输入 `C-01` 可直接查到多星分支的用户列索引问题。

数字相符、解满足约束、算法达到停止条件和两种实现独立求解一致，分别需要不同的证据。跨组比较前请先核对版本、模型、样本和搜索预算。

</details>

## Recompute a result

**[Change a parameter in each of the six studies](variations/README.md#english).** The [standalone source package](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/variations/six-trials.zip) contains code and initial data. It solves the selected settings, evaluates alternative controls and saves a detailed numerical record. [Examples and MATLAB checks](variations/RUN.md#english) · [Eleven additional interference limits and the sensing corrections](variations/MORE.zh.md).

For cooperative Figures 4 and 5, [download the small solver](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/start/fig45.zip) and follow [these steps](start/RUN.md#run-in-english). It starts from the geometry and includes no figures or saved solutions. **Original** denotes the first numerical solution. **Refined** allows further optimization and additional starts under the same physical constraints. The [subsequent angle checks](angles/README.md#english) include an independent analytic curvature calculation and the final feasible control settings.

**Try the solvers without downloading the full results.** Download the [source package with six examples · 749 KiB](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/quickstart/six-examples.zip). Extract it, open `six-examples` and run the commands below with Python 3.12. [Package contents and expected outputs](quickstart/INSTRUCTIONS.md) · [Build this archive](quickstart/build.py)

```sh
python -m pip install -r replay/requirements.txt
python -B replay/independent_examples.py --output six-solves
python -B report.py six-solves results.html
```

Open `results.html` for a local report made from your own runs. The ZIP includes no old graphs or optimized states. See `six-solves/<paper>/result.json` for numerical results and a list of files read by each example. The archive SHA-256 is `cb6435f2835750ff54c0af0300611be08bf52955e97f617c79da79b0ce6c820e`.

<details>
<summary>Study-by-study results, derivations and additional comparisons</summary>

[中文导读](#中文导读) · [Versions · 版本对照](replay/VERSIONS.zh.md) · [Theory · 模型与推导](replay/THEORY.zh.md) · [75 simulation figures](replay/coverage/GALLERY.md) · [Parameters · 逐图参数](parameters/README.md) · [Recalculation records](replay/coverage/RECOMPUTED.zh.md) · [Issue register · 问题清单](replay/ISSUES.zh.md) · [Corrections and algorithms · 勘误与算法](replay/CORRECTIONS.zh.md) · [Run a check](#run-a-local-check) · [Test results](verification/README.md) · [MATLAB](replay/MATLAB.md) · [MIT](LICENSE) · [Citations](#license-and-citations)

**Reading copies · 中文读本**　[14-page summary · 23 项原程序错误与改法](reading/Findings.pdf) · [Simulation atlas · 仿真图册](reading/Chartbook.pdf) · [Derivations · 模型推导](reading/Derivations.zh.pdf) · [Offline parameter viewer · 参数对照](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/reading/Parameters.html) · [Guide and checksums](reading/README.md)

Six papers by Ziyuan Zheng and collaborators. **Open a figure number in the [gallery](replay/coverage/GALLERY.md) for a recalculated chart and its numerical source.** Each study identifies the parameters used, what was recovered from prior programs, and what had to be reconstructed. The [parameter guide](parameters/README.md) connects 4,160 rows of settings to the plots, units and solver inputs. The [evidence index](replay/coverage/README.md) keeps the two paper tables and separate Python and MATLAB records.

Three questions guide the calculations. Which historical values can we trace to a program and a saved state? Which constraints and optimality conditions do those states satisfy? How do rates, sensing accuracy and reliability change when we correct an implementation or allow further optimization? Historical graphics supply comparison readings only. The new plots start from numerical states, including failed stops and results that reverse a previous ordering.

See [72 numerical comparisons](replay/NUMBERS.zh.md) and their [full-precision CSV](replay/values.csv). They include paired standard errors for 32 comparisons. To compute these values from the released data, run `python -B replay/compare_versions.py` in a checkout. The [previous public snapshot](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/f7c3b25b3dd763ef3b45e4553a0c403cc00c218e) remains available. The [simulation guide](replay/RUN.md) separates rechecking saved controls, solving from inputs, and rendering a new SVG from the resulting table.

## Serving a hotspot with a multibeam satellite

**[Figures 2–10](replay/origins/hotspot/INSTANT.md)** · [Input model](replay/origins/hotspot/CHANNELS.md) · [Figure 10 history](replay/origins/hotspot/HISTORY.md) · [Case 13](replay/origins/hotspot/CASE13.md) · [Service reliability](replay/origins/hotspot/RELIABILITY.md)

At 20 dB with six hotspot users, increasing the alternating solver budget from 20 to 100 rounds raises mean sum rate from 22.055 to 23.261 bit/s/Hz. Updating phases and power shares together reaches 23.421 with up to 600 steps. Rates use the same 1,000 channel draws. A higher sum rate can leave some users with zero throughput.

With only channel statistics, feasibility can depend on the antenna geometry. In case 13, a 100 W satellite serving just the 15 protected users can deliver at most 1.151 dB to the weakest link in the recovered array model. A separate model with distinct beam centres admits simultaneous +3 dB service. The new calculations test which part of the model accounts for the difference, then examine the price of scheduling users in different slots. The [earlier 25 W study](replay/origins/hotspot/METHOD.md) and the historical scores remain separate. The [62-stage rebuild](replay/origins/hotspot/replicate/independent/README.md) records fresh timings separately.

[The outage study](replay/origins/hotspot/risk-target/README.md) distinguishes the 9.99% root target from the 10% acceptance limit. It checks 498 slots at fixed directions and equal assigned risk shares for the frame policy. An independent MATLAB calculation re-evaluates 6,750 probabilities. In case 13 the two-slot alternating design gains 0.0002482 bit/s/Hz when its equal-share risk budget increases from 9.99% to 10%. The much smaller loss of 9.32 × 10⁻⁹ bit/s/Hz comes from moving the original numerical root to the conservative side of the 9.99% target. The [caption history](replay/origins/hotspot/caption-history/README.md) distinguishes observed frequencies from calculated probabilities.

![Statistical service limits and rates under two protection requirements](replay/origins/hotspot/figures/fig10.svg)

## How cooperation depends on geometry

**[Three satellites and six reflecting surfaces](replay/origins/coop/propagation/README.md)** · [Figures 2–13](replay/origins/coop/propagation/README.md#figures-and-settings) · [Computed values](replay/origins/coop/propagation/curves.csv) · [Model](replay/origins/coop/propagation/MODEL.md) · [Phase transfer](replay/origins/coop/propagation/REPORT.zh.md) · [Parameters](replay/origins/coop/SOURCES.md)

At the same total transmit budget and antenna count, three satellites beat the single-satellite design in 96 of 96 worst-user SINR comparisons at latitude 1.25° and in 12 of 96 at 2.5°. The revised model uses consistent path phases and spherical propagation from each reflecting surface to its terminal. MATLAB checks all 1,152 retained designs and 2,304 additional controls. Four decreases as the available budget grows remain visible in the independent runs. A [separate test](replay/origins/coop/propagation/adjacent.csv) reuses previous phases when constraints are relaxed.

The [source-only rerun](replay/origins/coop/regeneration/README.md) exposed an undefined intermediate price in the Python reconstruction. The [corrected solver](replay/origins/coop/guarded/README.md) skipped 60 zero divisions. It reproduced all 1,152 endpoints, the table and all 11 SVGs for Figures 2–12. [Extra phase optimization](replay/origins/coop/polish-figures/README.md) changes the ranking of the two matched designs twice in Figure 4. [Figure 13](replay/origins/coop/clock9/README.md) reports fresh timings at 10/9 dB.

A [second, isolated calculation](replay/origins/coop/spherical/regenerate/README.md) regenerates the finite-distance study from geometry, through the shared pool and angle refinements. After solving, it checks [98 products](replay/origins/coop/spherical/regenerate/summary.json), including 51 SVGs and 46 tables. The compared text agrees after normalizing line endings, pricing chunks and JSON spacing. The [MR sign search and bounds](replay/origins/coop/spherical/pool/finish/matching-bound/README.md) explain why two returned solutions can overstate an architectural advantage. One apparent ratio of 39.53 falls to 19.66 with stronger feasible designs. The [integer interval check](replay/origins/coop/spherical/pool/finish/matching-bound/interval/README.md) brackets the ratio of the two optimal minimum SINRs in that case between 19.38764 and 21.53454.

[Restarting from the actual controls](replay/origins/coop/spherical/pool/finish/matching-bound/continuation/README.md) resolves 46 failed first-order checks among 360 starts. After taking the best of three starts at each setting, the largest gain in linear SINR was below $3.991\times10^{-12}$. None of the 96 comparisons changed direction.

![Minimum SINR against the ground interference limit, across three design families](replay/origins/coop/propagation/figure-04.svg)

## Reproducing the array studies

**[Movable antennas on two time scales](replay/origins/ma/README.md)** · [Experimental design](replay/origins/ma/MATH.md) · [Figures 3–20](replay/origins/ma/GUIDE.zh.md) · [Equal power policies](replay/origins/ma/LOADING.md) · [Fresh channels](replay/origins/ma/robust/README.md) · [Grid search](replay/origins/ma/fullgrid/README.md) · [Continuous restarts](replay/origins/ma/restart/README.md)

A slow controller places the antennas using user geometry. The digital precoder reacts to individual channel draws. We check mechanical separation, nonnegative powers and performance on new scattering samples. With six antennas and five users at 1 W and linear Rician factor 6, giving both sites the same adaptive power policy changes the estimated benefit of moving the antennas. On the recovered sample, the main mixed-policy MRT comparison gives −0.1983 bit/s/Hz. The [matched comparison](replay/origins/ma/controls/README.md) gives +2.8808 with adaptive power at both sites and +6.5764 with proportional power at both. The last two figures search the statistical objective at all 26 grid sizes on 50 layouts and evaluate the resulting placements on fresh channels. MATLAB independently replays 39,682 individual position moves. With six antennas, 10 continuous starts achieve 33.0656 bit/s/Hz under zero forcing, compared with 32.6470 for two starts and 33.0576 on the finest grid.

![Moving the array and allocating transmit power](replay/origins/ma/plots/power.svg)

**[Rotatable-array sensing and communication](replay/origins/isac-kkt/README.md)** · [First joint selection](replay/origins/isac-kkt/coordinates.csv) · [Combined results](replay/origins/isac-kkt/receiving/final/README.md) · [From channels to 16 combined charts](replay/origins/isac-kkt/regeneration/combined/GUIDE.zh.md)

The gallery starts with the first joint selection. Further refinement adapts transferred controls to each receiving setting. Eight transfer rounds and a search on both sides of visibility boundaries lead to 2,502 utility gains above 0.0000001 over 39,000 channel and parameter pairs. Across the same 39,000 pairs, the communication rate falls in 825 cases and the sensing error rises in 1,043 at that threshold. Utility, rate and pattern error always come from the same physical control.

At setting 42 the mean utility rises from 7.12744 to 7.20461. All combined designs pass a one-sided stationarity test and the specified coordinate perturbations. The conventional smooth test still flags 4,535. A separate [coupled rotation study](replay/origins/isac-kkt/receiving/coupled/README.md) changes 1,457 states at the same adoption threshold, with a maximum setting-average gain of about 0.00000091.

The [bridge convention experiment](replay/origins/isac-kkt/bridge/README.md) changes the sign of the surface-side response. With cosine amplitudes and both panels movable, the mean utility loss from reusing an unchanged command is 5.0024 at 30 dBm. Refitting only the surface phases reduces that loss to 0.0066. Complete complex-field matching is a stronger requirement. A [separately budgeted search](replay/origins/isac-kkt/bridge/continuation/README.md) then revisits all 220 unresolved endpoints. Of the 200 [utility increases](replay/origins/isac-kkt/bridge/continuation/gains.svg) above one millionth, 52 cost sum rate and 48 cost sensing accuracy at the same per-metric threshold.

![Combined utility, rate and sensing error across sensing weights](replay/origins/isac-kkt/receiving/final/charts/final-17.svg)

## Moving a second layer over a fixed surface

**[Communication · Figures 7–11](replay/origins/mis/LINKS.md)** · [Independent MATLAB searches](replay/origins/mis/independent/README.md) · [Two distinct directions](replay/origins/mis/two_rays.py) · [Motion limits](replay/origins/mis/travel/README.md)

Each user selects a displacement under a common pair of phase patterns. Python and MATLAB each screened 6,000 starts for 859 configurations. With a fixed total element budget in Figure 10, 59 of 72 movable configurations beat the computed stationary solution. Of these, 50 exceed even the stationary upper bound. A round-trip distance constraint limits how many of these gains can be realized in user order. With one round trip to the opposite corner and back as a budget, [joint phase and route design](replay/origins/mis/travel/joint/README.md) raises the number above the stationary bound from 5 to 41.

The [earlier Figure 11 record](replay/coverage/ledger.csv) still contains an incomplete run at 15,452 of 576,000 starts. It remains a separate historical record. The [new independent solves](replay/origins/mis/independent/README.md) and their own input and start counts support the current chart.

![Mobile and stationary apertures with equal hardware budgets](replay/origins/mis/figures/comm-10.svg)

**[Sensing · Figures 2–16](replay/origins/mis/ECHO.md)** · [Trajectory distribution](replay/origins/mis/allstarts/README.md) · [Continuous sidelobes](replay/origins/mis/peaks/README.md) · [Power and target sweeps](replay/origins/mis/power-summary.csv)

The nine-target calculation uses two distinct noise normalizations. Under each, we recompute the echo and interference terms and refine all 6,000 starts. In Figure 4 we also keep every desired echo at or above its reference power. Optimizing the 60 × 60 scan alone raises its apparent peak ratio from 33.13 to 35.76 dB while decreasing the continuous-sector value to about 29.00 dB. The main result retains the 33.13 dB solution verified over the full sector. The [public solver run](replay/origins/mis/regenerate/SECTOR.md) reproduces the state used to start that search, including all 30 outer iterations. No simulated curve substitutes for unavailable instrument data.

[Figures 8, 10 and 14](replay/origins/mis/geometry-fields/README.md) separate the prescribed displacement, reassignment at the same phases, and optimized designs. The 136-row audit traces the weakest SINR through 838 per-target records. The displacement count saved with the optimizer differs from that of the geometric curve on 46 rows.

Figures [15](replay/origins/mis/illumination/physical-15.svg) and [16](replay/origins/mis/illumination/physical-16.svg) use the incident phase from both leg lengths and keep the original program as a control. The [derivation](replay/origins/mis/illumination/DERIVATION.zh.md) gives an exact one-bit example. A single-target field maximum drops from 100 to 70 for one direction. The [hardware comparison](replay/origins/mis/illumination/ceiling/comparison/README.md) covers 24 settings per propagation model. The sliding design beats every one-bit word in all 24. With two bits, the electronic surface wins 20 and the sliding design wins four. The [six-target proof](replay/origins/mis/illumination/ceiling/priced/README.md) includes all five competing echoes at each stop. In the planar model, the two computed commands differ by 2.70 dB. The certified advantage over all sliding designs is at least 0.08361 dB.

![The same protected echo design under two angular meshes and a continuous-sector check](replay/origins/mis/peaks/mesh-change.svg)

</details>

## Run a local check

For the recorded run times, file identities and limitations, see the [verification report](verification/README.md). With Python 3.12, `python -B parameters/check.py` checks each setting against the numerical tables and source constants. `python -B verification/validate.py` checks the release inventory and the contents of the small ZIP. Both commands use the standard library.

Open `parameters/browser/view.html` in a local checkout to filter 4,160 settings, pin a reference row and compare individual fields. The viewer works offline. To build a portable copy with all 75 figures embedded, run `python -B parameters/browser/build.py --output Parameters.html`.

Open `replay/coverage/changes.html` locally to filter [the issue register](replay/ISSUES.zh.md) by paper, figure or category. Each entry distinguishes the observation, implementation change and result, with separate links to supporting evidence and related simulations. Open `replay/coverage/explore.html` to compare Python with MATLAB side by side. On GitHub, use the [same records in table form](replay/coverage/README.md).

Use Python 3.12 from the root of a checkout. After installing the dependencies, the following checks run offline.

```sh
python -m pip install -r replay/requirements.txt
python -B replay/coverage/inventory.py --paper hotspot-satcom --figure 10
python -B replay/redraw.py --output fresh-figures
python -B replay/independent_examples.py --paper cooperative-satcom --output fresh-satellite
python -B replay/solve_one.py hotspot-satcom
python -B replay/verify.py
```

The [six standalone examples](replay/EXAMPLES.md) run in new directories using a short list of code and physical inputs. The cooperative example uses 17 Python files and no stored data. Each example produces numerical results without loading the published curves.

The [geometry report](replay/coverage/GEOMETRY.zh.md) covers 271 chart checks, including alternative versions and supplementary figures. The [plot check](replay/coverage/proof_geometry.py) reads axis labels, maps simulation values into the displayed coordinates and checks the actual SVG strokes and marks. It covers all six studies, including beam maps, heat maps and post-optimization comparisons. Run it separately with `python -B replay/coverage/proof_geometry.py`.

A successful replay checks the released data, constants and calculations. Full optimizer runs require the package-specific inputs and dependencies. See [the simulation commands](replay/RUN.md) and [the numerical replay guide](replay/README.md) for the inputs and scope. The legacy previews are opt-in only.

Use `python -B replay/verify.py --files-only` to check file integrity with the standard library, or add `--paper two-timescale-ma` to the full verification command to focus the numerical checks. For selected checks across all six papers, use base MATLAB in the `replay` directory and run `r = verify_native();`. The [MATLAB guide](replay/MATLAB.md) lists the states, controls and limitations.

## Papers and earlier implementations

| Published article | Original algorithm track | Early example |
|---|---|---|
| [Movable Intelligent Surface (MIS) for Wireless Communications: Architecture, Modeling, Algorithm, and Prototyping](https://doi.org/10.1109/TWC.2025.3621083) | [mis-communications](strict/mis-communications) | [Preview](papers/mis-communications) |
| [Wireless Sensing with Movable Intelligent Surface](https://doi.org/10.1109/JSTSP.2026.3681476) | [mis-sensing](strict/mis-sensing) | [Preview](papers/mis-sensing) |
| [Low-Altitude ISAC with Rotatable Active and Passive Arrays](https://doi.org/10.1109/JSTSP.2026.3693227) | [rotatable-isac](strict/rotatable-isac) | [Preview](papers/rotatable-isac) |
| [Two-Timescale Design for Movable Antenna-Enabled Multiuser MIMO Systems](https://doi.org/10.1109/TCOMM.2025.3585515) | [two-timescale-ma](strict/two-timescale-ma) | [Preview](papers/two-timescale-ma) |
| [Cooperative Multi-Satellite and Multi-RIS Beamforming: Enhancing LEO SatCom and Mitigating LEO-GEO Intersystem Interference](https://doi.org/10.1109/JSAC.2024.3460068) | [cooperative-satcom](strict/cooperative-satcom) | [Preview](papers/cooperative-satcom) |
| [RIS-Aided Hotspot Capacity Enhancement for Multibeam Satellite Systems](https://doi.org/10.1109/TWC.2023.3309957) | [hotspot-satcom](strict/hotspot-satcom) | [Preview](papers/hotspot-satcom) |

The original algorithm track retains the earlier solvers, failure records and [issue list](strict/ALL_PAPERS_ISSUES.md). Read the [replay guide](replay/README.md) for revised studies. [Earlier numerical findings and historical preview commands](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/412f4be1c302f4db468baa7bc8470343391693af/README.md#numerical-findings) refer to their original commit. Preview checks and the scientific replay cover different tasks.

## Scientific scope

- Same-state MATLAB and Python checks use shared inputs. Independent channel simulations identify their own random streams. Matching seed values alone do not establish identical samples.
- Tests distinguish model identities, constraint feasibility, numerical gradient checks, optimizer behavior, and cross-language numerical agreement.
- Original measurement data, hardware controls, manuscript files, reviewer correspondence, and private institutional material are excluded.
- Neither convergence to a global optimum nor agreement with every published curve is implied.

## License and citations

[Software citation](CITATION.cff) · [BibTeX for the six papers](references.bib)

For a numerical result, record the commit returned by `git rev-parse HEAD`, the paper and figure, the language and the exact command. The software citation lists the papers as references. The bibliographic details come from Crossref records retrieved by DOI. Use the DOI links above for the journal versions. Several checks document a different preprint or chapter version. Keep that version identifier with any reported discrepancy.

引用计算结果时，请注明提交号、论文版本、图号、计算语言和复核命令。文献条目可直接从 [BibTeX 文件](references.bib) 选用。

The repository owner's original reproduction code is available under the [MIT License](LICENSE) ([SPDX identifier MIT](https://spdx.org/licenses/MIT.html)). This grant covers only code the owner has the right to license. Existing third-party notices and terms continue to apply to their respective material.

The grant excludes the papers and their original figures, measurement data, private source material, third-party code, solvers and libraries. Please cite the relevant paper when using its model. Citation is a scholarly request.

原创复现代码中，仓库所有者有权授权的部分采用 [MIT 许可证](LICENSE)。论文及原图、实测数据、私有材料、第三方代码、求解器和依赖库均不在本次授权范围内。使用相关模型时，建议引用对应论文。
