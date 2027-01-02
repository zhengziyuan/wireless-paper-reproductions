# Numerical replay · 六篇论文的仿真与核验

**图 10 的参数分两组。** 表 I 的 LoS 栏给出普通用户门限 −3 dB 和地面莱斯因子 20 dB。此前按正文通用值 +3 dB、0 dB 做的计算保留为较严门限的对照。 [图 10 三版对照](../fig10/README.md)列出历史依据、修正后的阵列计算和分开波束中心的几何假设。

[按图号浏览](coverage/GALLERY.md) · [75 个图号的求解记录](coverage/RECOMPUTED.zh.md) · [版本对照](VERSIONS.zh.md) · [72 项数值变化](NUMBERS.zh.md) · [公式与推导](THEORY.zh.md) · [问题清单](ISSUES.zh.md) · [勘误和改进算法](CORRECTIONS.zh.md) · [从头计算](RUN.md) · [六个独立样例](EXAMPLES.md) · [MATLAB](MATLAB.md) · [图表与参数表](coverage/README.md) · [逐项证据 CSV](coverage/ledger.csv)

每幅主图都配有可读数据或状态表。先确定论文版本、参数、几何和指标，再计算物理量。历史图上的坐标可帮助辨认曾用过的设置，不能作为优化目标、正确性门限或缺失数据的补丁。原始实测和硬件校准无法补全的部分仍保留空缺。

| 论文及主图 | 改进和检查 | 可进一步核查的条件 |
|---|---|---|
| [卫星热点 2–10](origins/hotspot/INSTANT.md) | 完整干扰与噪声、和速率与最低服务、保护用户准入 | [case 13](origins/hotspot/CASE13.md) 的 +3 dB 对照、[半帧中断概率](origins/hotspot/RELIABILITY.md)、[六热点公平性](origins/hotspot/fairness/README.md)、[62 阶段全预算复算](origins/hotspot/replicate/independent/README.md) · [发射前未知间距](origins/hotspot/pitch/static/README.md) · [图 10 终点精度](origins/hotspot/precision/README.md) |
| [多星多 RIS 2–13](origins/coop/propagation/README.md) | 按接收式统一传播相位，复算六位用户的最小 SINR 和逐星功率 | [干扰与几何对照](origins/coop/propagation/REPORT.zh.md) · [精修前后](origins/coop/polish-figures/README.md) · [图 13 计时](origins/coop/clock9/README.md) · [面板朝向](origins/coop/mount/README.md) · [净空](origins/coop/elevated/README.md) · [球面波重算](origins/coop/spherical/regenerate/README.md) · [AP](origins/coop/spherical/pool/finish/global/interval/README.md) 与 [MR-TTS](origins/coop/spherical/pool/finish/matching-bound/interval/README.md) 的全相位界 |
| [双时间尺度可移动天线 3–20](origins/ma/GUIDE.zh.md) | 慢几何选位，快衰落评估。按同一种功率策略比较 | [新快衰落](origins/ma/robust/README.md)、[穷举网格](origins/ma/fullgrid/GUIDE.zh.md)、[连续多起点](origins/ma/restart/GUIDE.zh.md)、[等功率迫零积分](origins/ma/inverse/README.md)、[几何上界](origins/ma/inverse/MULTISTART.zh.md) · [共享孔径](origins/ma/inverse/aperture/README.md) · [从慢几何计算](origins/ma/regeneration/README.md) |
| [旋转阵列通感 2–17](origins/isac-kkt/README.md) | 联合调整波束、反射相位和机械角。效用、速率和误差取自同一状态 | [同照射要求](origins/isac-kkt/service/README.md)、[整个目标区域](origins/isac-kkt/sector/README.md)、[角度精度](origins/isac-kkt/commands/README.md)、[跨档再优化](origins/isac-kkt/receiving/README.md)、[后续轮次](origins/isac-kkt/receiving/rounds/README.md) · [合并图重算](origins/isac-kkt/regeneration/combined/README.md) · [同侧多轴更新](origins/isac-kkt/receiving/coupled/README.md) · [桥径相位](origins/isac-kkt/bridge/README.md) |
| [滑动超表面通信 7–11](origins/mis/LINKS.md) | 每组相位重新遍历全部合法平移。区分一行和一列的实际方向 | [独立 MATLAB 优化](origins/mis/independent/README.md)、[移动距离](origins/mis/travel/README.md) · [停点和相位联合优化](origins/mis/travel/joint/README.md) · [静止与滑动的上下界](origins/mis/travel/joint/interval/README.md) |
| [滑动超表面感知 2–16](origins/mis/ECHO.md) | 分开求两种噪声解释下的最弱目标回波。逐起点记录迭代和约束 | [全部起点](origins/mis/allstarts/README.md)、[保护九处功率的连续角域检查](origins/mis/peaks/METHODS.md) · [两段路径和相位字](origins/mis/illumination/README.md) · [全部硬件比较](origins/mis/illumination/ceiling/comparison/README.md) |

The [gallery](coverage/GALLERY.md) links all 75 numbered simulation figures to their current data. The [record index](coverage/README.md) includes two parameter tables and separates Python and MATLAB evidence. A numerical match to an earlier figure is a provenance observation. Feasibility, stationarity and independent recalculation are separate checks. No claim of a global optimum is made without a stated bound.

Use [RUN.md](RUN.md) to choose between redrawing, re-evaluating a saved design and solving a new channel. The [plot check](coverage/proof_geometry.py) reads tick labels, matches all numbered panels to their numerical tables and checks points, line segments and sampled field colors. The [geometry report](coverage/GEOMETRY.zh.md) counts 92,876 coordinate checks and 2,693,331 field samples across 271 chart inspections. [Mutation tests](coverage/test_graphics.py) deliberately change data, scales, legends or coordinates in memory and require the check to fail.

## Quick start

从本地检出目录打开 `replay/coverage/explore.html`，即可逐图筛选证据，同时查看 Python 与 MATLAB 的记录、限制和本地文件。网页离线运行。GitHub 上可直接阅读[同一组数据生成的表格](coverage/README.md)。

要逐条看问题和修正，在本地打开 `replay/coverage/changes.html`。可按论文、类别或关键词筛选，例如 `图 10 保护`。每项列出依据，涉及仿真的记录还附相关图和数表。实测部分单独说明缺失输入。也可运行 `python -B replay/coverage/findings.py --category 原程序错误`。

在基础 MATLAB 中，进入 `replay` 目录后运行 `r = verify_native();`。六篇论文各选取一组或多组可独立复核的记录。[检查范围和运行方法](MATLAB.md)列出了每篇的输入、断言及缺项。

Use Python 3.12 from the repository root. These commands run offline after dependencies are installed.

```sh
python -m pip install -r replay/requirements.txt
python -B replay/verify.py --files-only
python -B replay/redraw.py --output fresh-figures
python -B replay/solve_one.py hotspot-satcom
python -B replay/verify.py
python -B replay/coverage/inventory.py --paper hotspot-satcom --figure 10
```

For a single paper use `python -B replay/verify.py --paper hotspot-satcom`. The other identifiers are `cooperative-satcom`, `rotatable-isac`, `two-timescale-ma`, `mis-sensing` and `mis-communications`. Each command verifies the whole manifest first. Use `--files-only` for a dependency-free integrity check.

## Earlier model checks and reference readings

The table below records earlier experiments, including failed starts, input reconstructions, image readings and checks on alternate manuscript versions. Use the study links above for the plotted results. A setting or an old metric here may differ from the current implementation even for the same figure number.

| Evidence | What can be checked |
|---|---|
| [MIS communications, Figures 7–11](strict/validation/mis-communications-20261229/README.md) | All 758 configurations, 75,452 start records including the original failures, 16,606 independently recomputed powers and the four discrepant Figure 8 lines |
| [MIS communications, first preprint](strict/validation/mis-communications-20261229/preprint/README.md) | 3,636 readings, 17,033 exact two-user placement pairs and 124 weighted bounds. With the stated row and column axes, 19 readings exceed those limits. |
| [Two-timescale movable antennas, Figures 3–8 and 11](strict/validation/two-timescale-ma-20261229/README.md) | Two 900-geometry power experiments, 3,400 pairs for Rician factors and user counts, 21,470,000 freshly checked rates in these three scans and a full five-scheme example |
| [Movable antennas, Figures 9, 10 and 12](strict/validation/two-timescale-ma-20261229/AREA.md) | 4,800 pairs and 14,501,584 coordinate checks. Maximum plot differences are 4.480447, 2.708725 and 4.881944 bit/s/Hz. Includes an extra scalar check on the largest paired sample discrepancy |
| [Movable antennas, Figures 13 and 14](strict/validation/two-timescale-ma-20261229/models/pair14/README.md) | Eight antennas, 133,424 accepted states per language and all 266,848,000 sample rates. Independent scalar checks preserve three ZF discrepancies. |
| [Movable antennas, Figures 15 and 16](strict/validation/two-timescale-ma-20261229/models/pair16/README.md) | Both scattering models on all 103,721 states in each language, 207,442,000 draw-level rates per language and two tick conventions |
| [Movable antennas, Figures 17 and 18](strict/validation/two-timescale-ma-20261229/models/POSITIONS.md) | Each figure has 204 means and 20,400,000 sample rates per language. Includes the nominal designs, the error sweeps, both paired discrepancies and 10,990 arrays that exceed a mechanical limit |
| [Movable antennas, Figures 19 and 20](strict/validation/two-timescale-ma-20261229/sets/README.md) | Each language covers 2,600 grid and geometry combinations for both MRT and ZF. [Two ordered comparisons](strict/validation/two-timescale-ma-20261229/finite/README.md) rank 3,024 and 60,480 placements on fixed draws. |
| [Movable antennas, Figures 13–20 reference](strict/validation/two-timescale-ma-20261229/models/README.md) | 14,864 vector readings with the original configuration labels. These reference points are separate from the simulation counts |
| [RIS phase optima for sensing](strict/validation/mis-sensing-closed-20261229/ris/README.md) | Every discrete optimum for the two target grids, 45 continuous controls and all 18 RIS readings in Figure 15. Assumes independent phases per target |
| [MIS sensing, Figure 4](strict/validation/mis-sensing-closed-20261229/pslr/README.md) | Each language evaluates 6,000 initial phase pairs at 25 placements and 14 smoothing levels. Includes the optimal placement for each fixed pair and separate gradient controls |
| [MIS sensing, common placement limits](strict/validation/mis-sensing-closed-20261229/pairs/README.md) | 206,100 ordered placement and target pairs. Five additional readings exceed the single-PRI bound, bringing the total to 145 of 212 |
| [MIS sensing, first preprint](strict/validation/mis-sensing-closed-20261229/preprint/README.md) | Recover 229 curve coordinates, check 18 beam labels and 108 closed-form comparisons, and distinguish the preprint's target grid from the revised one. |
| [Hotspot instantaneous CSI, Figures 2–8](strict/validation/hotspot-instantaneous-20261229/README.md) | Six-user channel bank at 20 dB, stopping histories, empirical distributions, independent MATLAB optimization and a separate cap sensitivity analysis |
| [Six-user rate distributions at 10 and 20 dB](strict/validation/hotspot-instantaneous-20261229/factor-ten/README.md) | Four methods with 6,000 rates each per language and factor, two Figure 7 label assignments and simultaneous probability bounds with channels as clusters |
| [Can a different random seed explain the gaps?](strict/validation/hotspot-instantaneous-20261229/population/README.md) | Both implementations check 324 analytical limits. Under the reconstructed channel law, 58 of 180 readings exceed simultaneous 95% bounds on the means of 1,000 draws. |
| [What limits the achievable sum rate?](strict/validation/hotspot-instantaneous-20261229/BOUNDS.md) | The seven Figure 9 apertures and the 20 dB six-user point have 10,000 fixed-phase and 8,000 arbitrary-phase upper bounds checked in Python and MATLAB |
| [Feasibility of Hotspot Figures 4 and 8](strict/validation/hotspot-instantaneous-20261229/axes/README.md) | Dual and constructive power checks identify 518 infeasible samples across seven settings. Of 110 readings with full-bank bounds, 78 exceed those bounds. |
| [Hotspot Figure 9, instantaneous CSI](strict/validation/hotspot-fig9-20261229/aperture/README.md) | All 7,000 samples per language across the seven apertures, including four [earlier continuations](strict/validation/hotspot-fig9-20261229/README.md), individual stops, rate bounds on both streams and the common point in Figure 8a |
| [Hotspot Figure 10 at 0, 10 and 20 dB](strict/validation/hotspot-fig10-grid-20261229/README.md) | Each language has 243 starts, 54,000 sample rates and 54 journal comparisons. The two paths give 108,000 sample rates in total |
| [MIS sensing, closed form and angular maps](strict/validation/mis-sensing-closed-20261229/README.md) | 189 labels, 92 distinct inputs, 27 maps and a conditional bound for 24 Figure 15 readings |
| [MIS sensing, Figures 3, 5 and 6](strict/validation/mis-sensing-fig3-20261229/README.md) | 12,000 residual and feasibility records, complete failure classification, two selected designs and one diagnostic state, all 30 outer slots and 1,182,636 field values |
| [Cooperative satellites, six-user study](origins/coop/README.md) | 3,916 designs, two angle conventions, a 4 × 12 single-satellite control and a grouped timing study across six beam designs |
| [Cooperative satellites, Figures 2–13](strict/validation/cooperative-figures-20261229/README.md) | Per-user SINRs for both implementations at 1,128 plotted positions, 36 historical timing measurements, four scalar counterexamples and a separate user-count diagnostic |
| [Rotatable-array ISAC, Figure 17](strict/validation/rotatable-isac-20261229/weights/README.md) | 37 weights and 100 paired channels. The fixed direct baseline covers 3,700 settings and transfers to 4,144 blocked cases in each language |
| [Fixed BS without reflection](strict/validation/rotatable-isac-20261229/fixed/README.md) | 2,000 solutions per language with 1,886 full stops, checks of 4,000 gradients and 63 differences from v2 in each language |
| [Rotatable-array ISAC, visibility at initialization](strict/validation/rotatable-isac-20261229/gates/README.md) | With the BS fixed, 1,127 blocked links leave both phase and RIS-angle gradients zero. Reuse of the same designs is checked against 70 earlier results |
| [Rotatable-array ISAC, Figures 2–17](strict/validation/rotatable-isac-20261229/curves/README.md) | 186 utility triples, 106 trade-off markers and 11,200 reconstructed inputs. Conditional sensing bounds exclude 18 of 21 fixed BS readings when the reflection is disabled |
| [Rotatable-array ISAC, Figures 3, 5 and 7](strict/validation/rotatable-isac-20261229/README.md) | 27 terminal states, 95 line-search trials, 6,015 block decisions and an overlapping earlier audit of 285 available designs. No incomplete average is used |
| [Figure 10, case 13 at +3 dB](strict/validation/hotspot-fig10-case13-20261229/README.md) | The two independent optimizations, same-state MATLAB replay, 1,000 paired draws per selected design and differences from the journal figure |
| [Implementation](strict/hotspot-satcom/README.md) | Corrected vector QT, phase updates, explicit starts, MATLAB commands and the Windows single-step worker |
| [Figure 10 readings](strict/validation/hotspot-fig10-grid-20261229/ieee-fig10-readings.json) | All 54 approximate graphical ordinates with separate reading allowances |
| [Two satellite parameter tables](tables/README.md) | 36 source rows, 39 numeric bindings, 30 rejected mutations, 18 general-setting controls and a comparison with the published cooperative table |
| [Earlier research branch](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict) | Fixed source and evidence snapshot before this release, including retained failures |

[The manifest](MANIFEST.json) groups files by directory. Each value gives the byte count and the full SHA-256 digest in standard Base64 in that order (schema v3). Use `python -B replay/verify.py --files-only` from the repository root to check it without numerical packages. Check it against a trusted commit. A successful replay means that the included evidence passed the listed tests. It cannot recover private experiment inputs or establish agreement with every published figure.
