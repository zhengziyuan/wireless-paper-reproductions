# Numerical replay · 数值复核

[多星多 RIS 图 2–13](origins/coop/updated/README.md)采用带符号的阵列方向余弦，保留有限迭代造成的五处局部回落。相邻的功率或干扰预算间复用相位，440 次中有 84 次改善。三星与单星比较采用相同总功率和天线总数，改变单星纬度会改变结论。[旋转阵列追加优化](origins/isac-polish/README.md)重新求解 16,210 个同信道转用的候选，将追加搜索与各设置独立求解的结果分开报告。

[Plot verification](coverage/proof_geometry.py) reads the tick labels and coordinates from the primary figures for [cooperative downlinks](origins/coop/updated/README.md), [movable antennas](origins/ma/GUIDE.zh.md) and [joint rotation](origins/isac/REVISED.md). The test covers 36 SVG files for 46 numbered figures. The movable antenna plots combine related panels. It compares plotted paths or symbols against the numerical tables using a 0.023-pixel tolerance on these SVG viewports. Run `python -B coverage/proof_geometry.py` from this directory. Separate tests check how the underlying values were calculated.

[双时间尺度可移动天线图 3–20](origins/ma/GUIDE.zh.md)与[旋转阵列通感图 2–17](origins/isac/REVISED.md)都从数值表重绘。曲线值由仿真产生，旧图只用于诊断。可移动天线保留原更新顺序，另查最小间距、快时标功率和独立样本性能。通感给出 100 条配对信道上的独立优化，以及追加搜索同信道可行候选后的结果。两种预算分别报告。

[Movable antennas](origins/ma/README.md) and [rotatable arrays](origins/isac/README.md) have new figure sets. To check the drawings directly, use `python -B origins/ma/test_ma_origin.py` and `python -B origins/isac/revised.py`. The movable-array cases use a numerical rate table. Each ISAC row identifies the channel bank, method, design weight and three metrics. Independent optimization and reuse of candidates have separate budgets.

[多星多 RIS](origins/coop/README.md)按三颗卫星、六位用户重新计算图 2–13。修正了干扰交叉项、双时间尺度功率归一化和四阶矩。图 4、5 的用户数由作者确认。其他图保留此前的重建和六用户新结果。图 11、12 的单星自适应方案采用 4 × 12 排布时，72 个读数的误差均小于 0.001。正文没有明确单星阵列长宽比，6 × 8 对照同样公开。

**[热点卫星通信 · 历史结果与修正后的设计](origins/hotspot/README.md)**　图 10 按旧程序的评分方式核对了 50/54 个点。修正版保留全部 4,950 次尝试和两次迭代触顶，另有 MATLAB 对 165 个设计、165,000 次信道评估的独立复算。原文参数重建依然单列。

[图表逐项进度 · 75 figures and 2 tables](coverage/README.md) · [Offline explorer](coverage/explore.html) · [Python and MATLAB status CSV](coverage/ledger.csv) · [Machine-readable records](coverage/ledger.json)

The checks below work offline with this directory and its listed dependencies. Fresh optimizer runs may also use the original implementations at the root of this repository. Each reported check has a stated numerical population and scope.

**当前可复算**　热点卫星的瞬时信道实验给出逐信道速率上界。在重建的信道样本上，图 4b 六用户的 5 个读数和图 9 的 35 个读数均超出上界。[图 9](strict/validation/hotspot-fig9-20261229/aperture/README.md) 七档各 1,000 个样本，Python 和 MATLAB 分别有 6,973、6,967 组满足全部停止条件。[图 7 两档信道的速率分布](strict/validation/hotspot-instantaneous-20261229/factor-ten/README.md)按文件名和图注两种标法分别核对。10 dB 下，Python 有 988 组、MATLAB 有 979 组满足全部停止条件。图 10 的 18 个场景已全部独立求解。每种语言有 243 个起点和 54,000 个样本速率，两种语言共 108,000 个。每种语言只有 10 dB、U＝2 的无 RIS 均值在读图容差内。可移动天线图 5、6 各 900 组已有核验依据，图 7、8、11 的 3,400 组全部核对，图 9、10、12 的 4,800 组已双语言核验。图 12 中有一组的 687 个 ZF 样本差异超过 10⁻⁶，另附标量求解对照。图 13 至 16 每种语言核过 474,290,000 个逐样速率。图 17、18 各有 204 个平均值。图 19、20 的统计排序覆盖 26 档网格，每档各有 100 组几何。3 × 3 网格的第一组几何另做有序穷举。多星图 2 至 12 的 1,128 个坐标均从两种语言的逐用户结果复算。ISAC 核过 95 次线搜索试探和 27 个终态，另核了图 2 至 17 的 664 个读数和标记。关闭反射的固定基站各有 2,000 个终态，1,886 个满足内外层停止条件。图 17 固定基站直达对照的 37 档权重每档各 100 组，Python 有 3,645 组、MATLAB 有 3,645 组满足全部停止条件。MIS 通信已核对 75,452 个起点摘要，并求出两用户的最优相位。MIS 感知保留了两种语言各 6,000 个起点及所有失败分类。另附 90 组闭式解和两处公式奇点。若采用单 PRI 和共享相位，首版预印本有 145 个 SINR 读数超过上界。

## Quick start

从本地检出目录打开 `replay/coverage/explore.html`，即可逐图筛选证据，同时查看 Python 与 MATLAB 的记录、限制和本地文件。网页离线运行。GitHub 上可直接阅读[同一组数据生成的表格](coverage/README.md)。

在基础 MATLAB 中，进入 `replay` 目录后运行 `r = verify_native();`。六篇论文各选取一组或多组可独立复核的记录。[检查范围和运行方法](MATLAB.md)列出了每篇的输入、断言及缺项。

Use Python 3.12 from the repository root. These commands run offline after dependencies are installed.

```sh
python -m pip install -r replay/requirements.txt
python -B replay/verify.py
python -B replay/coverage/inventory.py --paper hotspot-satcom --figure 10
```

For a single paper use `python -B replay/verify.py --paper hotspot-satcom`. The other identifiers are `cooperative-satcom`, `rotatable-isac`, `two-timescale-ma`, `mis-sensing` and `mis-communications`. Each command verifies the whole manifest first. Use `--files-only` for a dependency-free integrity check.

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
| [Figure 10, case 13](strict/validation/hotspot-fig10-case13-20261229/README.md) | The two independent optimizations, same-state MATLAB replay, 1,000 paired draws per selected design and differences from the journal figure |
| [Implementation](strict/hotspot-satcom/README.md) | Corrected vector QT, phase updates, explicit starts, MATLAB commands and the Windows single-step worker |
| [Figure 10 readings](strict/validation/hotspot-fig10-grid-20261229/ieee-fig10-readings.json) | All 54 approximate graphical ordinates with separate reading allowances |
| [Two satellite parameter tables](tables/README.md) | 36 source rows, 39 numeric bindings, 30 rejected mutations, 18 journal-default settings and a comparison with the published cooperative table |
| [Earlier research branch](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict) | Fixed source and evidence snapshot before this release, including retained failures |

[The manifest](MANIFEST.json) records the bytes used by this replay. Check it against a trusted commit. A successful replay means that the included evidence passed the listed tests. It cannot recover private experiment inputs or establish agreement with every published figure.
