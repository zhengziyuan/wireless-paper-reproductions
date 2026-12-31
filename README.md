# Wireless paper reproductions

[中文进展](#中文进展) · [75 figures and 2 tables](replay/coverage/README.md) · [Python](replay/README.md) · [MATLAB](replay/MATLAB.md) · [MIT for original code](LICENSE) · [Citations](#license-and-citations)

MATLAB and Python experiments for six papers by Ziyuan Zheng and collaborators. The code separates historical results, simulations at the printed settings and revisions to the numerical methods. Source-based studies use selected parameters recovered from the authors’ simulations. Original workspaces, article figures and hardware measurements are excluded.

## Reproducing the array studies

**[Movable antennas on two time scales](replay/origins/ma/README.md)** · [Experimental design](replay/origins/ma/MATH.md) · [Figures 3–20](replay/origins/ma/GUIDE.zh.md) · [Simulation tables](replay/origins/ma/curves/)

A slowly updated layout changes the instantaneous digital beamforming problem. The revised plots evaluate rates on common channel draws, check mechanical separation and keep the sample used to choose a design separate from the independent comparison. The first two grid sizes include exhaustive checks. Larger discrete searches give attainable lower bounds. MATLAB independently replays 39,682 individual position moves across ten trajectories.

![Moving the array and allocating transmit power](replay/origins/ma/plots/power.svg)

**[Rotatable arrays for sensing and communication](replay/origins/isac/README.md)** · [Figures 2–17](replay/origins/isac/REVISED.md) · [All 706 values](replay/origins/isac/revised.csv) · [Independent runs](replay/origins/isac/RESULTS.md)

With directional elements at 30 dBm, independent joint rotation improves mean utility by 2.160 over rotating just the base station, with paired standard error 0.335. The revised figures also test other feasible designs from the **same channel** after adjusting power and checking the mechanical bounds. This costs extra search. Utility, rate and sensing error always describe the same chosen design.

![Communication and sensing trade-off under a shared candidate search](replay/origins/isac/charts/revised-17.svg)

## Reproducing the satellite studies

**[Three satellites, six terminals and six reflecting surfaces](replay/origins/coop/README.md)** · [Parameter sources](replay/origins/coop/SOURCES.md) · [Power allocation](replay/origins/coop/METHODS.md) · [Numerical comparison](replay/origins/coop/comparison.csv)

Which beam helps the weakest link? At 0 dB a two-timescale matched beam leads the adaptive statistical design in all 48 tested three-satellite settings. At 10 and 20 dB the adaptive design leads in all 61. An independent MATLAB implementation rechecks the fields, power and interference of 3,916 designs, including two ways to arrange the same 48 antennas on one satellite.

![Weakest-user SINR across interference budgets and surface sizes](replay/origins/coop/overview.svg)

**[From the satellite link budget to Figure 10](replay/origins/hotspot/README.md)** · [Historical plots](replay/origins/hotspot/HISTORY.md) · [Downlink derivation](replay/origins/hotspot/METHOD.md) · [All corrected designs](replay/origins/hotspot/physical.csv)

With 16 satellite feeds, can a passive surface concentrate power on a hotspot while preserving service outside it? The recovered experiments clarify the historical rate scale. The revised design accounts for receiver noise and interference from every beam. Across 33 feasible settings the alternating method improves mean throughput relative to the direct link. A separate schedule shows the cost of serving every hotspot terminal.

![Mean rate and statistical objective at one common protection target](replay/origins/hotspot/corrected.svg)

**Evidence through 2026-12-31.** The original reconstruction and the source-based comparisons have separate records. The [figure index](replay/coverage/README.md) distinguishes missing data, solver stops, feasibility, agreement at a common state and agreement with published values. Read the scope of each experiment before comparing scores.

| Paper and verification files | What you can reproduce here | Important result or limitation |
|---|---|---|
| [Hotspot satellites](replay/origins/hotspot/README.md) | [The historical comparison](replay/origins/hotspot/HISTORY.md) matches 50/54 Figure 10 readings. The revised optimizer retains all 4,950 start records. The [independent reconstruction](replay/strict/validation/hotspot-fig10-grid-20261229/README.md) covers 18 journal cases, including [case 13](replay/strict/validation/hotspot-fig10-case13-20261229/README.md). Each language covers 243 starts and 54,000 selected-design rates. [Figure 9](replay/strict/validation/hotspot-fig9-20261229/aperture/README.md) has 7,000 endpoints per language. | With the earlier reconstructed coordinates and channel parameters, one of 54 means per language falls within the reading allowance. The [instantaneous-CSI experiments](replay/strict/validation/hotspot-instantaneous-20261229/README.md) have separate settings. |
| [Movable antennas](replay/strict/validation/two-timescale-ma-20261229/README.md) | Figures 3–20. [Figures 19 and 20](replay/strict/validation/two-timescale-ma-20261229/sets/README.md) cover 2,600 grid and channel configurations per method. | The two languages can select different positions in statistical near ties. [Fixed draws](replay/strict/validation/two-timescale-ma-20261229/finite/README.md) can also distinguish antenna order. |
| [MIS communications](replay/strict/validation/mis-communications-20261229/README.md) | 75,452 start summaries and 17,033 ordered two-user placement pairs. | All four MIS patterns differ from Figure 8. Some Figure 11 runs are incomplete. |
| [MIS sensing](replay/strict/validation/mis-sensing-fig3-20261229/README.md) | 6,000 starts per language, [closed forms and power bounds](replay/strict/validation/mis-sensing-closed-20261229/README.md). | The single-PRI interpretation is provisional. Figure 4 checks scheduling at the initial phases. Phase optimization remains open. |
| [Rotatable ISAC](replay/strict/validation/rotatable-isac-20261229/README.md) | 664 reference coordinates. The fixed direct baseline covers 2,000 cases plus [3,600 new runs across 36 additional weights](replay/strict/validation/rotatable-isac-20261229/weights/README.md). | The original sweep has 1,886 full stops per language. The four Figure 17 traces include a reflecting surface. |
| [Cooperative satellites](replay/origins/coop/README.md) | Six users, 1,128 readings, 410 settings with 1,000 channel draws each. [Grouped timing](replay/origins/coop/figure-13.svg) covers six methods and three arrays. | [The alternative 4 × 12 array](replay/origins/coop/aperture.svg) brings all 72 single-satellite adaptive readings within 0.001. Its aspect ratio remains an inference. |

## Run a local check

Open `replay/coverage/explore.html` from the local checkout to search the findings and compare Python with MATLAB side by side. On GitHub, use the [same records in table form](replay/coverage/README.md).

Use Python 3.12 from the root of a checkout. After installing the dependencies, the following checks run offline.

```sh
python -m pip install -r replay/requirements.txt
python -B replay/coverage/inventory.py --paper hotspot-satcom --figure 10
python -B replay/verify.py
```

A successful replay checks the released data, constants and calculations. Full optimizer runs require the package-specific inputs and dependencies. Use [the numerical replay guide](replay/README.md) for the latest evidence. The legacy previews are opt-in only.

Use `python -B replay/verify.py --files-only` to check file integrity with the standard library, or add `--paper two-timescale-ma` to the full verification command to focus the numerical checks. For selected checks across all six papers, use base MATLAB in the `replay` directory and run `r = verify_native();`. The [MATLAB guide](replay/MATLAB.md) lists the states, controls and limitations.

## 中文进展

[双时间尺度可移动天线图 3–20](replay/origins/ma/GUIDE.zh.md)与[旋转阵列通感图 2–17](replay/origins/isac/REVISED.md)都从数值表重绘。曲线值由仿真产生，旧图只用于诊断。可移动天线保留原更新顺序，另查最小间距、快时标功率和独立样本性能。通感给出 100 条配对信道上的独立优化，以及追加搜索同信道可行候选后的结果。两种预算分别报告。

[多星多 RIS](replay/origins/coop/README.md)按三颗卫星、六位用户重新计算图 2–13。修正了干扰交叉项、双时间尺度功率归一化和四阶矩。图 4、5 的用户数由作者确认。其他图保留此前的重建和六用户新结果。图 11、12 的单星自适应方案采用 4 × 12 排布时，72 个读数的误差均小于 0.001。正文没有明确单星阵列长宽比，6 × 8 对照同样公开。

[热点卫星论文](replay/origins/hotspot/README.md)已按原始仿真材料核对历史评分。图 4 有 47/48 个可比较均值落在读图区间。图 10 有 50/54 个点相符，另有一处偏差和三处缺失。加入全部波束干扰和接收机噪声后，修正方案在 33 个可行设置中完成 4,950 次起点计算。两次触及迭代上限，均已保留。MATLAB 独立复核了 165 个设计及其 16.5 万次信道评估。

[逐图核验表](replay/coverage/README.md)列出每幅图、每张表在两种语言中的已核数量、退出原因和缺项。[复核指南](replay/README.md)提供命令、输入和误差。六篇论文都保留了与原图不符的结果。部分原始信道、仿真设置和实测数据无法获得，当前没有一篇标为全面严格通过。

<details>
<summary>查看此前的原文参数重建与独立核算</summary>

[热点卫星六用户 20 dB](replay/strict/validation/hotspot-instantaneous-20261229/README.md) 已各算 1,000 组，原始步数上限内 Python 通过 981 组，MATLAB 通过 985 组。[图 7 两档信道的速率分布](replay/strict/validation/hotspot-instantaneous-20261229/factor-ten/README.md)按文件名和图注两种标法分别核对。用图 7 的用户均值推算图 4 总速率，按文件名配对时六项均符合，按子图说明配对时六项均不符。10 dB 下，Python 有 988 组、MATLAB 有 979 组满足全部停止条件。重建信道下图 4b 的六用户点及图 9 共 40 个读数超出计算上界。[按重建信道分布计算](replay/strict/validation/hotspot-instantaneous-20261229/population/README.md)，即使允许接收端合作，图 4、8、9 中有 58 个读数仍超过 180 项均值的联合 95% 上界。[图 4、8](replay/strict/validation/hotspot-instantaneous-20261229/axes/README.md) 另有 518 组信道保障受保护用户就超出功率预算。[图 9](replay/strict/validation/hotspot-fig9-20261229/aperture/README.md) 七档各 1,000 个样本，Python 和 MATLAB 分别有 6,973、6,967 组满足全部停止条件。图 10 的十八个场景均已独立计算。可移动天线图 5、6 各 900 组，图 7、8、11 合计 3,400 组，图 9、10 各 1,800 组，图 12 另有 1,200 组。图 11 与论文最大相差 7.042 bit/s/Hz。图 12 最大相差 4.882 bit/s/Hz。[图 13–16](replay/strict/validation/two-timescale-ma-20261229/models/README.md) 每种语言各核过 474,290,000 个样本速率。[图 17、18](replay/strict/validation/two-timescale-ma-20261229/models/POSITIONS.md) 各核对 2,040 万个样本速率。[图 19、20](replay/strict/validation/two-timescale-ma-20261229/sets/README.md) 每种语言各核 2,600 组统计排序，另附 3 × 3 网格上两组完整的有序排列对照。MIS 通信图 7、8 两种语言的起点记录已核齐，图 8 的四条 MIS 曲线均有偏差。[通信预印本](replay/strict/validation/mis-communications-20261229/preprint/README.md)中，按文中行列坐标，图 9、10 共 19 个读数超出计算上界。MIS 感知已逐起点核算，[预印本](replay/strict/validation/mis-sensing-closed-20261229/preprint/README.md) 另核了 108 个闭式读数。在单 PRI 和共享相位假设下，212 个 SINR 读数中有 145 个超过[位置约束上界](replay/strict/validation/mis-sensing-closed-20261229/pairs/README.md)。多星协作已比对期刊图 2–12，ISAC 已重算关键失败点并核对[图 2 至 17 的读数](replay/strict/validation/rotatable-isac-20261229/curves/README.md)。固定基站且关闭反射时，两种语言的 [2,000 组计算](replay/strict/validation/rotatable-isac-20261229/fixed/README.md)各有 1,886 组满足内外层停止条件。[图 17 固定基站直达对照](replay/strict/validation/rotatable-isac-20261229/weights/README.md)的 37 档权重每档各 100 组，Python 和 MATLAB 各有 3,645 组满足全部停止条件。六篇论文尚未全部通过严格复现。旧参数、失败和推测分开记录，`papers/` 中的缩减预览不计入严格结果。

</details>

## Numerical findings

<details>
<summary>Hotspot · earlier independent model and journal settings</summary>

[Six users at 20 dB](replay/strict/validation/hotspot-instantaneous-20261229/README.md) now have 1,000 instantaneous-CSI solutions per language, including 19 Python and 15 MATLAB phase runs that reached the original limit. [The 10 dB setting](replay/strict/validation/hotspot-instantaneous-20261229/factor-ten/README.md) adds 1,000 draws per language, with 988 and 979 full stops respectively. For Figure 7 the file names and subcaptions reverse the Rician factors. All six comparable legend means agree with the Figure 4 totals by file name and none by subcaption. Both comparisons treat users on a single channel as a cluster. [Figures 4 and 8](replay/strict/validation/hotspot-instantaneous-20261229/axes/README.md) include 518 reconstructed draws whose protected users alone need more than 100 W. In 22 settings without these failures, 78 of 110 readings exceed calculated upper bounds. The [rate bounds](replay/strict/validation/hotspot-instantaneous-20261229/BOUNDS.md) fall below the five Figure 4b readings at six users and all 35 Figure 9 readings for this particular reconstruction. Under the [channel law](replay/strict/validation/hotspot-instantaneous-20261229/population/README.md), 58 of 180 means exceed a simultaneous 95% upper bound even with cooperating receivers. [Figure 9](replay/strict/validation/hotspot-fig9-20261229/aperture/README.md) now has 7,000 endpoints per language with 6,973 complete stops in Python and 6,967 in MATLAB. The independent Twister bound excludes 35 of 35 chapter readings. Four earlier interruptions and their continuations are retained. All 18 journal Figure 10 cases have independent Python and MATLAB solutions at 0 dB terrestrial Rician factor and +3 dB protected-user SINR. Together the two implementations cover 486 starts, 108,000 rates and 383 solver precision warnings. One of 54 sample means per language falls within the journal reading allowance. The largest mean discrepancy between languages is 0.001814 bit/s/Hz.

</details>

<details>
<summary>Movable antennas</summary>

[User and antenna position errors](replay/strict/validation/two-timescale-ma-20261229/models/POSITIONS.md) each cover 204 means and 20.4 million sample rates per language. Their largest differences from the paper are 8.092535 and 7.934270 bit/s/Hz. Both include geometry 41, where nearby MRT designs give measurable sample differences. The [eight-antenna](replay/strict/validation/two-timescale-ma-20261229/models/pair14/README.md) and [six-antenna](replay/strict/validation/two-timescale-ma-20261229/models/pair16/README.md) scattering comparisons cover 474,290,000 rates in each language. The same-state means agree to within 1.2 × 10⁻¹². At three separately optimized ZF terminals, individual draws differ by more than 10⁻⁶. [Figures 9, 10 and 12](replay/strict/validation/two-timescale-ma-20261229/AREA.md) cover 4,800 paired geometries. Their largest plot discrepancies are 4.480447, 2.708725 and 4.881944 bit/s/Hz. At the largest Figure 12 sample discrepancy, both implementations and a separate scalar check stopped after 601 sweeps. [Figures 19 and 20](replay/strict/validation/two-timescale-ma-20261229/sets/README.md) include 2,600 statistical searches per scheme in each language. On one grid and geometry for each array, the [fixed-draw comparison](replay/strict/validation/two-timescale-ma-20261229/finite/README.md) ranks 3,024 and 60,480 ordered placements. Figures 7, 8 and 11 cover 3,400 pairs of geometries. Of the 34 million stored rates, 21.47 million have new independent numerical checks. The largest plot difference is 7.041817 bit/s/Hz at eight antennas and seven users. Figures 3–6 and the [published reference coordinates for Figures 13–20](replay/strict/validation/two-timescale-ma-20261229/models/README.md) are also available.

</details>

<details>
<summary>MIS communications</summary>

[Two users and all possible offsets](replay/strict/validation/mis-communications-20261229/preprint/README.md) give a way to check the preprint independently. The two implementations agree on 17,033 ordered pairs. With the stated axes, 8 allocation readings and 11 user-count readings exceed power bounds. Check 75,452 start summaries, all 758 configurations and 16,606 same-state field values. Figures 7 and 8 have complete optimization records in both languages. At the Figure 8 extended cap the projected criterion passes, while all four MIS patterns miss the source curves. The 4,000-step failures and the partial Figure 11 index are separate.

</details>

<details>
<summary>MIS sensing</summary>

[Figure 4 at the initial phases](replay/strict/validation/mis-sensing-closed-20261229/pslr/README.md) includes all 6,000 starts, 25 placements, 14 smoothing levels and 70 derivative checks. The phase optimization remains open. The [first preprint](replay/strict/validation/mis-sensing-closed-20261229/preprint/README.md) has 229 curve coordinates and a different target-count sweep. At equal layer sizes, two readings exceed the four-target interference limit even with no noise. With [one position for each direction](replay/strict/validation/mis-sensing-closed-20261229/pairs/README.md), 145 of 212 readings exceed the conditional limit. [Recompute 27 angular maps and 90 closed forms](replay/strict/validation/mis-sensing-closed-20261229/README.md). Two equal-size settings are singular. With [separate RIS phases per target](replay/strict/validation/mis-sensing-closed-20261229/ris/README.md), all 18 RIS readings exceed the corresponding limits by at least 18.21 dB. All 24 Figure 15 readings exceed the coherent bound by 11.54–19.91 dB under the provisional single-PRI, inverse-watt convention. Recheck 12,000 saved residual sets and account for all 749 Python and 720 MATLAB nonpasses. Inspect the selected trajectories over 30 outer steps, including the inner cap of the MATLAB selection. The field comparisons cover 1,182,636 entries.

</details>

<details>
<summary>Satellite parameters</summary>

[Trace 36 source rows and 39 numeric bindings](replay/tables/README.md) across the chapter and journal versions. Both implementations reject 15 deliberate parameter changes each.

</details>

<details>
<summary>Cooperative satellites</summary>

The [six-user study](replay/origins/coop/README.md) compares two conventions for the array response, two single-satellite aspect ratios and different strategies for initializing phases. The [earlier study](replay/strict/validation/cooperative-figures-20261229/README.md) is available separately.

Recompute 1,128 positions per language from per-user data and compare with the journal plots. Six users are confirmed for Figures 4 and 5. The extra comparison on Figures 11 and 12 tests this assumption separately. Figure 13 lists the published timing data.

</details>

<details>
<summary>Rotatable ISAC</summary>

[When the surface is initially blocked](replay/strict/validation/rotatable-isac-20261229/gates/README.md), 1,127 existing fixed-BS designs also determine 2,254 reflecting-surface outcomes. All 70 comparable Python returns agree to within 1.12 × 10⁻¹⁶. [Figures 2–17](replay/strict/validation/rotatable-isac-20261229/curves/README.md) include 664 readings and markers, with 16 inconsistencies among the 66 utility checks on rotation widths. With the whole reflected path disabled, 18 out of 21 fixed-BS no-RIS sensing readings fall below the conditional NMSE bound. [All 2,000 direct cases per language](replay/strict/validation/rotatable-isac-20261229/fixed/README.md) have terminal states. Each solver passes all stopping tests on 1,886 cases, yet none of 63 displayed means matches. The [Figure 17 weight sweep](replay/strict/validation/rotatable-isac-20261229/weights/README.md) covers all 3,700 direct-link solutions in each language. Both solvers meet every stopping rule on 3,645 runs. The blocked paths extend this evidence to 7,844 of 22,200 scheme and channel combinations. The four original traces all include a reflecting surface. Inspect 27 available endpoints, the 2,005 cold-start outer steps in case 045 and 95 high-precision line-search checks. Failures and missing states remain visible.

</details>

## Earlier audits and scope

The current correction/execution ledger is [all-paper issues](strict/ALL_PAPERS_ISSUES.md).
The [MIS communications source-theory audit](strict/validation/mis-communications-line-search-theory-v1/README.md)
adds runnable exact raw-PR and stationarity counterexamples, including a true
MIS specialization. It does not change the algorithms or assign these generic
theory limits as the cause of current full-scene failures.
The [MA source-theory audit](strict/validation/two-timescale-ma-source-semantic-v1/README.md)
adds exact, runnable counterexamples to two supplied-source claims, without
changing the algorithms or presenting them as the cause of a curve discrepancy.
The [earlier command inventory](tools/full-controller/README.md) lists 73 numerical figures and two parameter tables, or 150 language tasks. The final cooperative paper adds Figures 12 and 13 beyond that chapter inventory, for 75 numerical figures and two tables across six papers. Figure 13 is a timing comparison. The [controller tests](strict/validation/all-paper-full-controller-v1/README.md) check 16 controls for planning and metadata. They do not establish numerical reproduction.

The [full-scene investigation checkpoint](strict/validation/full-scene-audit-checkpoint12-v1/README.md)
adds an actual full-size ISAC raw-PR non-ascent failure, a same-model numerical
cancellation repair checked at all 91 cooperative endpoints, and qualifications
to MA stopping/historical-input and saved-benchmark evidence. These actual
findings do not change the incomplete full-reproduction status.

The newer [checkpoint 13](strict/validation/full-scene-audit-checkpoint13-v1/README.md)
adds actual all 68 native analytical comparisons, an independent scalar audit of
all 7000 saved states in one complete MA instance, retained all 183 cooperative
failures, all 24 high-precision ISAC terminal checks (including failed additional
stationarity gates), and an unfitted plot from the complete stored 900-case MA bank.
Each result has an explicit scope; none certifies all papers or all original
figures. Unexpectedly interrupted campaigns retain their data and failure flags.

The [complete MA Figure 3 verification bundle](strict/validation/ma3-complete200-release-v1/README.md)
now has an actually completed fresh one-command test: all 200 saved dual-language
cases passed independent physical, original-stop and coordinate-certificate
checks, followed by both Python/MATLAB plots. All1044 archived files are kept in
eight complete parts. This is a runnable saved-result verification package, not
a new optimizer/Monte Carlo run or a claim of close historical figure agreement.
The whole six-paper reproduction remains incomplete.

## Current original-algorithm implementations — work in progress

| Package | Implemented original method | Outstanding full-reproduction work |
| --- | --- | --- |
| [MIS communications](strict/mis-communications) | Product-manifold RCG and smoothing; relaxed scheduling and final hardening | Full sweeps and original-figure agreement |
| [MIS sensing](strict/mis-sensing) | Original RALM/RCG, echo SINR, PSLR and separate closed-form design | Remaining multi-start scans, convergence and figure agreement |
| [Rotatable-array ISAC](strict/rotatable-isac) | QT/Lipschitz-MM QCQP, raw-PR RCG and PGA/BB rotation | All six schemes and full 100-channel figure banks |
| [Two-timescale MA](strict/two-timescale-ma) | MRT AO/SCA, ZF AO/MM with certified exact coordinate subproblems; explicit original-model Schur/Laplace correction for correlated ZF | Remaining parameter scans, exhaustive search certificates and published-figure agreement |
| [Cooperative SatCom](strict/cooperative-satcom) | Finite-Rician moments, AP/MR QT, RMO and two-stage design | [Six-user study](replay/origins/coop/README.md) with independent controls. Historical array aspect ratios and machine timings remain conditional |
| [Hotspot SatCom](strict/hotspot-satcom) | Instantaneous QT/SOCP, AO/SDR, original RGD/QT; explicitly corrected vector-QT statistical QoS | Instantaneous-CSI panels and the discrepancy with the final Figure 10 curves |

Each current package has its own MATLAB entry point, Python entry point, full configuration and source/equation contract. Necessary sign/typographical corrections and numerical safeguards are disclosed, with literal-source diagnostic modes where applicable. No undefined analytical expression is filled in using an unrelated model.

For current dependencies and commands, use the [strict implementation guide](strict/README.md). Actual execution outputs and dual-language comparisons are under [strict/validation](strict/validation); earlier machine-readable status is in [strict/status.json](strict/status.json). **No package has yet passed complete published-figure reproduction.**

To inspect the full original scenario first, then actually run every configured
start for communication Fig7 (not a reduced demonstration):

```sh
python -m pip install -r strict/requirements.txt
python strict/reproduce.py --paper mis-communications --figure 7
python strict/reproduce.py --paper mis-communications --figure 7 --execute --language python --output-dir strict/outputs/full-communication-fig7
```

The first figure command is a read-only plan; `--execute` is a full 12,000-start
calculation and may take a long time. The explicit two-element axis correction,
all original baselines, stopping failures and reference checks stay visible.
Other figure/language commands are in the strict guide. The newly verified
[native recording and portable runtime entry](strict/validation/mis-communications-native-runtime-subset-v3/README.md)
also separates saved-state replay from a fresh MATLAB optimization run.
Historical preview launchers now refuse to run unless explicitly opted into;
they are never the default route to these original figures.

The [source-qualified parameter-table audit](strict/validation/parameter-tables-source-qualified-v1/README.md)
checks all 36 source rows and 34 numeric parameter bindings without an optimizer.
For example, `python strict/reproduce.py --paper hotspot-satcom --table 1`
shows the plan; add `--execute` for the canonical-parameter replay. External
pattern references and final-publisher conformance remain explicitly unverified.

Original figures/tables, explicit full-budget execution and independent
reference comparisons now have a [figure reproduction guide](strict/FIGURE_REPRODUCTION.md).
The complete nine-target closed-form beam has actually run in both languages,
with full-grid numerical agreement; its original-figure agreement is still
unverified. A runnable plot must not be confused with a matching original plot.

Latest same-reference phase, explicit-noise-contract and dual-language evidence is collected in [sensing correctness v2](strict/validation/sensing-correctness-v2/); use the figure reproduction guide above to run the full-size plot, while original-figure certification remains pending.

```sh
python -m pip install -r strict/requirements.txt
python strict/validate_components.py --output-dir strict/outputs/components
python strict/rotatable-isac/test_metadata.py
python strict/two-timescale-ma/test_metadata.py
```

These are component and receipt-integrity checks, not full production commands. Full scenarios are separate, potentially expensive runs described in the package READMEs. MATLAB convex subproblems require a separately installed CVX toolbox; MIS and ISAC use base MATLAB.

<details>
<summary>Historical reduced previews — superseded, not the current reproduction work</summary>

## Superseded preview packages (not the strict implementations)

| Package | Paper DOI | Implemented core |
| --- | --- | --- |
| [MIS communications](papers/mis-communications) | [TWC.2025.3621083](https://doi.org/10.1109/TWC.2025.3621083) | Two-layer aperture, exact scheduling, soft-min phase optimization |
| [MIS sensing](papers/mis-sensing) | [JSTSP.2026.3681476](https://doi.org/10.1109/JSTSP.2026.3681476) | Fourth-order echo SINR, exact scheduling, reduced augmented-Lagrangian optimization |
| [Rotatable-array ISAC](papers/rotatable-isac) | [JSTSP.2026.3693227](https://doi.org/10.1109/JSTSP.2026.3693227) | Rotation-aware channels, rate/NMSE model, disclosed alternative AO subsolvers |
| [Two-timescale movable antennas](papers/two-timescale-ma) | [TCOMM.2025.3585515](https://doi.org/10.1109/TCOMM.2025.3585515) | MRT statistical AO/SCA position optimization; ZF evaluation only |
| [Cooperative SatCom](papers/cooperative-satcom) | [JSAC.2024.3460068](https://doi.org/10.1109/JSAC.2024.3460068) | Noncoherent MR LoS limit, RIS phase optimization, restricted power allocation |
| [Hotspot SatCom](papers/hotspot-satcom) | [TWC.2023.3309957](https://doi.org/10.1109/TWC.2023.3309957) | Thesis-cross-checked RIS decorrelation core + separate ZF/QoS baseline; historical preview settings |

The npj Wireless Technology perspective is not a numerical-algorithm package and is not included. Every package contains `README.md`, `source_map.json`, `fixture.json`, a Python entry point, and a uniquely named MATLAB entry point.

## Preview dependencies

Python 3.10 or later and NumPy. MATLAB implementations use base MATLAB unless a paper README explicitly states otherwise. Optional plotting uses Matplotlib. No proprietary solver or third-party MATLAB toolbox is bundled.

```sh
python -m pip install -r requirements.txt
```

## Run and validate historical previews only

From this repository's root, run all Python examples and checks:

```sh
python scripts/run_python.py --legacy-preview
python scripts/validate_python.py
python -m unittest discover -s tests -v
```

In MATLAB, from this repository's root:

```matlab
addpath('scripts');
run_all_matlab('all', '', true); % explicit superseded-preview opt-in
```

Only after actually running both languages:

```sh
python scripts/validate_parity.py
python scripts/plot_histories.py
```

For one historical preview: `python scripts/run_python.py --legacy-preview --paper mis-communications` and `run_all_matlab('mis-communications', '', true)`. The `outputs/` folder is generated and ignored by Git. The checked-in [validation evidence](validation) records actual local outputs, parity thresholds, runtime versions, and fixture/source SHA-256 hashes. It is not a substitute for running your own changed fixture.

The initial local checks use Python 3.12, NumPy, and MATLAB R2025b. Numerical parity uses absolute tolerance `1e-7` plus relative tolerance `1e-6` on complete outputs, including iteration histories. Machine-scale deterministic tie breaking is documented in the MIS packages. GitHub Actions reruns Python core checks only; MATLAB parity is a separate licensed-runtime local check.

![Reduced-fixture optimization histories](validation/iteration-traces.png)

These are newly computed iteration traces, **not published paper figures**. Metrics and units differ between panels and cannot be compared across papers.

</details>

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
