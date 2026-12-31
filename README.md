# Wireless paper reproductions

[中文导读](#中文导读) · [75 figures and 2 tables](replay/coverage/README.md) · [Verification](replay/README.md) · [MATLAB](replay/MATLAB.md) · [MIT for original code](LICENSE) · [Citations](#license-and-citations)

Six papers by Ziyuan Zheng and collaborators, with Python and MATLAB experiments. The numerical work separates three questions.

1. **What did a historical program compute?** Reread a saved state, check units, dimensions and random samples, then reconstruct the score.
2. **Does the described model produce the reported performance?** Use the printed assumptions where possible, label inferred settings and retain any differences. Published graphics are evidence of a reported value, never ground truth for the solver.
3. **What changes after correcting the computation?** Build fresh figures from calculated states and numerical tables. Keep a separate record when a method gets a larger budget, extra candidates or a changed service requirement.

## Downlink designs from six-user simulations

**[Three satellites and six reflecting surfaces](replay/origins/coop/updated/README.md)** · [Figures 2–13](replay/origins/coop/updated/README.md#figures) · [Computed values](replay/origins/coop/updated/curves.csv) · [Parameters](replay/origins/coop/SOURCES.md) · [Power allocation](replay/origins/coop/METHODS.md)

How much does cooperation help at fixed total power and antenna count? With the single satellite at 1.25°, the three-satellite design gives better worst-user SINR in all 96 paired comparisons. At 2.5° it wins 12 of 96. Signed direction cosines, consistent power coefficients and simultaneous per-user scores matter. MATLAB rechecks all 1,152 retained designs. Five local decreases as budgets expand remain visible. A [second search](replay/origins/coop/updated/continuation.csv) tests phase reuse separately.

![Minimum SINR against the ground interference limit, across three design families](replay/origins/coop/updated/figure-04.svg)

## Reproducing the array studies

**[Movable antennas on two time scales](replay/origins/ma/README.md)** · [Experimental design](replay/origins/ma/MATH.md) · [Figures 3–20](replay/origins/ma/GUIDE.zh.md) · [Simulation tables](replay/origins/ma/curves/)

A slowly updated layout changes the instantaneous digital beamforming problem. The revised plots evaluate rates on common channel draws, check mechanical separation and keep the sample used to choose a design separate from the independent comparison. The first two grid sizes include exhaustive checks. Larger discrete searches give attainable lower bounds. MATLAB independently replays 39,682 individual position moves across ten trajectories.

![Moving the array and allocating transmit power](replay/origins/ma/plots/power.svg)

**[Rotatable arrays for sensing and communication](replay/origins/isac/README.md)** · [Figures 2–17](replay/origins/isac/REVISED.md) · [All 706 values](replay/origins/isac/revised.csv) · [Independent runs](replay/origins/isac/RESULTS.md) · [Further optimization](replay/origins/isac-polish/README.md)

With directional elements at 30 dBm, independent joint rotation improves mean utility by 2.160 over rotating just the base station, with paired standard error 0.335. Each candidate transfer uses the same channel and compatible mechanical limits. The primary plots include this finite comparison. A separate study refines 16,210 transferred solutions. Of these, 15,558 improve by more than 10⁻⁸. The selected joint utility, rate and normalized sensing error always describe one feasible design.

![Communication and sensing trade-off under a shared candidate search](replay/origins/isac/charts/revised-17.svg)

## Hotspots and stacked surfaces

**[Hotspot satellite links](replay/origins/hotspot/README.md)** · [Historical scores](replay/origins/hotspot/HISTORY.md) · [Interference and noise](replay/origins/hotspot/METHOD.md) · [Scenario 13](replay/strict/validation/hotspot-fig10-case13-20261229/README.md)

The historical scoring rule explains 50 of 54 plotted points in Figure 10. There are three missing values and one disagreement. A separate study with the recovered arrays includes receiver noise and interference from every transmitted beam. The optimizer keeps all 4,950 starts across the 33 feasible cases, including two iteration caps. The [independent reconstruction](replay/strict/validation/hotspot-fig10-grid-20261229/README.md) uses different geometry and channel assumptions. Reproducing the old scores does not validate the old assumptions.

**[Movable intelligent surfaces for communication](replay/strict/validation/mis-communications-20261229/README.md)** · [Figure 8](replay/strict/validation/mis-communications-20261229/preprint/README.md) · [Line search checks](strict/validation/mis-communications-line-search-theory-v1/README.md)

The original reconstruction contains 75,452 start summaries and a two-user evaluation of 17,033 ordered placement pairs. The four Figure 8 MIS patterns differ from the readings. Figure 11 has incomplete solves in this reconstruction.

**[Movable intelligent surfaces for sensing](replay/strict/validation/mis-sensing-fig3-20261229/README.md)** · [Closed forms](replay/strict/validation/mis-sensing-closed-20261229/README.md) · [Power bounds](replay/strict/validation/mis-sensing-closed-20261229/pairs/README.md)

The Figure 3 replay covers 6,000 starts per language. A single pulse repetition interval is one possible noise convention. Under this convention and common phases, 145 of 212 readings from the first preprint lie above the placement bound. Interpretation depends on the noise scale, the sharing model and the version of the paper.

## Run a local check

Open `replay/coverage/explore.html` from the local checkout to search the findings and compare Python with MATLAB side by side. On GitHub, use the [same records in table form](replay/coverage/README.md).

Use Python 3.12 from the root of a checkout. After installing the dependencies, the following checks run offline.

```sh
python -m pip install -r replay/requirements.txt
python -B replay/coverage/inventory.py --paper hotspot-satcom --figure 10
python -B replay/verify.py
```

The [plot check](replay/coverage/proof_geometry.py) reads axis labels, maps simulation values into the displayed coordinates and checks the actual SVG strokes and marks. It covers the 36 main SVG files for 46 numbered figures across the two array studies and the cooperative satellite study. Run it separately with `python -B replay/coverage/proof_geometry.py`.

A successful replay checks the released data, constants and calculations. Full optimizer runs require the package-specific inputs and dependencies. Use [the numerical replay guide](replay/README.md) for the latest evidence. The legacy previews are opt-in only.

Use `python -B replay/verify.py --files-only` to check file integrity with the standard library, or add `--paper two-timescale-ma` to the full verification command to focus the numerical checks. For selected checks across all six papers, use base MATLAB in the `replay` directory and run `r = verify_native();`. The [MATLAB guide](replay/MATLAB.md) lists the states, controls and limitations.

## 中文导读

[多星多 RIS 图 2–13](replay/origins/coop/updated/README.md)从六用户场景独立重算。每条曲线都保留同一套可实现波束下的六个结果。图 4、5 用户数已由作者确认，其他图的六用户设置属于重建选择。[比较实验](replay/origins/coop/updated/continuation.csv)另看相邻预算间复用相位的效果。单星与三星谁占优，取决于卫星位置和阵列长宽比等条件。

[双时间尺度可移动天线图 3–20](replay/origins/ma/GUIDE.zh.md)保留慢时标选位置和快时标调波束的分工，分别检查最小间距、非负发射功率和独立样本性能。[旋转阵列通感图 2–17](replay/origins/isac/REVISED.md)分开比较独立求解、同信道候选复用，以及[增加搜索预算](replay/origins/isac-polish/README.md)后的效果。图中的数据来自状态重算。旧图仅用于核对历史读数。

[热点卫星](replay/origins/hotspot/README.md)按原程序口径核对了图 10 中的 50 个点，另列一处差异和三处缺失。纠正波束干扰和接收机噪声后，保留了两次触及上限的尝试。MIS 两文分别记录了[通信的历史起点](replay/strict/validation/mis-communications-20261229/README.md)和[感知的噪声假设](replay/strict/validation/mis-sensing-closed-20261229/README.md)。[图表索引](replay/coverage/README.md)区分数值验证、原文读数、求解器停点及未恢复的材料。请按对应实验的假设和预算解读结果。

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
