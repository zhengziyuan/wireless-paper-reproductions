# Wireless paper reproductions · 六篇无线通信论文复现

[整体验证方法](#如何验证六篇论文) · [六篇核心结果](#六篇论文分别验证了什么) · [按图找数据](replay/coverage/GALLERY.md) · [运行六个算例](#recompute-a-result) · [English](#english) · [论文与引用](#papers-and-earlier-implementations)

## 中文导读

**重新仿真后，六篇论文的核心设计思路都在相应的实验条件下得到了支持。** 修正原程序后，部分增益变小，个别算法的排名发生了变化。我们保留了原始结果、修正版和额外优化的结果，让读者能区分设计本身的作用和多花计算时间带来的收益。

## 如何验证六篇论文

我们对每一篇都先问同一个问题。**在资源和服务要求相同的情况下，加入这项设计，性能还能提高多少？**

1. **对照论文和原始代码。** 从公式、参数表、图注和作者留存的程序核对单位、坐标、功率、噪声和信道模型。原文没有交代的设置单独标为复现假设。有多种合理解释时，分别计算并说明结论是否改变。[参数来源](parameters/README.md) · [模型与推导](replay/THEORY.zh.md)
2. **从输入重新求解。** 根据场景生成信道，计算波束、相位、天线位置或移动方案。先保存数值结果，再制图。原图读数只用于比较差距。只能从旧记录恢复的结果单独标明。[逐图计算记录](replay/coverage/RECOMPUTED.zh.md) · [版本区别](replay/VERSIONS.zh.md)
3. **让比较双方享有相同条件。** 对齐功率、阵元数量和服务要求。随机试验尽量让两种方法使用同一批信道，逐次相减再看平均差和波动。分别检查增加起点、延长迭代、加强基线后，优势是否还在。[修改前后数值](replay/NUMBERS.zh.md)
4. **把解代回原来的物理模型。** 用同一组最终参数重算有用信号、干扰、噪声或回波，逐个检查用户和目标。总速率提高时还看最弱用户，通信变好时还看感知要求。没有可行解、提前停滞和达到迭代上限的情况分别记录。[问题与修正](replay/CORRECTIONS.zh.md)
5. **换一种方法复核。** 按问题选择 MATLAB 复算、独立公式、小规模穷举或理论上下界，再检查曲线上的点是否对应数表。每幅图都注明实际做了哪些检查。[数值核验](verification/README.md) · [图表核对](replay/coverage/GEOMETRY.zh.md)

**验证范围**　六篇共整理了 **75 个仿真图号**，每篇另有一个能从空目录独立求解的小算例。六篇均有 Python 和 MATLAB 核验记录，其中一部分使用相同输入复算，另一部分独立求解。[逐图证据表](replay/coverage/README.md)区分了两者。数值结果支持对应条件下的性能判断，不能据此保证所有场景都占优或算法总能找到全局最优解。

## 六篇论文分别验证了什么

每行选一组有明确比较对象的实验。点击论文名称可以查看具体条件和数据。

| 研究问题 | 如何单独检验这项设计 | 复算发现 |
|---|---|---|
| [卫星热点与 RIS](fig10/README.md) | 保持普通用户的保护要求，比较有无反射面，再检查每位热点用户的速率。 | 两种几何中，交替优化在 32 组可行设置里都提高了总速率。把资源集中给一人也能提高总量，因此另测了同时服务所有人的表现。 |
| [多星多 RIS 协作](replay/origins/coop/propagation/README.md) | 改变卫星与反射面的位置关系，分别沿用旧方案、只调发射端、联合调整两端，并核查地面站干扰。 | 在三星的 360 项比较中，分别有 0、264、360 项超过对应的直达方案。联合调整有价值，三星和同资源单星谁更好仍取决于几何位置。 |
| [双时间尺度可移动天线](replay/origins/ma/LOADING.md) | 先根据慢变化的环境选位置，再用新的随机信道测试。固定和移动阵列都能快速调功率。 | 六天线、五用户、1 W，采用最大比传输时，移动阵列比固定阵列平均高 2.881 bit/s/Hz，配对标准误为 0.182。 |
| [旋转阵列通感](replay/origins/isac-kkt/service/README.md) | 要求感知方向图误差不增、两个指定方向的照射功率不降，再比较旋转与固定阵列。 | 30 dBm、方向性参数为 2 时，两种方法各用两个起点，联合旋转平均提高通信速率 3.278 bit/s/Hz。 |
| [滑动超表面通信](replay/origins/mis/communication-theory/FOUR_CELLS.md) | 在同样四个方向上比较静止、按原分组移动、自由选择停点三种方案，并用解析上界复核。 | 最弱用户的线性信噪比依次为 0.05234、0.10766、0.13357。移动和重新分组都贡献了收益。 |
| [滑动超表面感知](replay/origins/mis/illumination/ceiling/comparison/README.md) | 在相同功率和传播模型下，比较两种设备对最弱目标的感知能力，用可行解和理论上界判断胜负。 | 每种模型下的 24 组中，滑动方案对一比特电子板赢 24 组，对二比特赢 4 组。电子板可逐目标改相位，未计切换开销。 |

## 目录

| 想了解什么 | 从这里开始 |
|---|---|
| 先读结论和代表性实验 | [8 页读本](start/Short-guide.pdf) · [六篇详细结果与新增实验](STUDIES.md) |
| 追溯一张图 | [按论文和图号查看](replay/coverage/GALLERY.md) · [参数表](parameters/README.md) · [图册 PDF](reading/Chartbook.pdf) |
| 原来哪里有误，修正影响多大 | [原程序问题摘要](reading/Findings.pdf) · [完整问题清单](replay/ISSUES.zh.md) · [数值对照](replay/NUMBERS.zh.md) |
| 自己复现或修改参数 | [六篇入门算例](quickstart/INSTRUCTIONS.md) · [可调参数实验](variations/README.md) · [完整求解命令](replay/RUN.md) |
| 深入检查算法 | [理论推导](replay/THEORY.zh.md) · [公式读本](reading/Derivations.zh.pdf) · [MATLAB 核验范围](replay/MATLAB.md) · [验证记录](verification/README.md) |

PDF 和下载包保留制作时的版本。新增实验与修订见[逐篇说明](STUDIES.md)。

## English

The six studies test a common question. **When resources and service requirements are held fixed, how much does each proposed design add?** We reconcile equations and code, solve from physical inputs, compare matched baselines, and evaluate the resulting controls against the original constraints. Depending on the study, cross-checks use independent implementations, analytical bounds or enumeration. The final check maps the numerical tables back to the plotted points.

The experiments support the central design ideas under the reported conditions. Some corrections change the size of the gain or the ranking of methods. The [study guide](STUDIES.md), [figure records](replay/coverage/RECOMPUTED.zh.md) and [verification report](verification/README.md) document which conclusions hold and which checks were performed.

## Recompute a result

下载[六篇算例包](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/quickstart/six-examples.zip)，解压后进入 `six-examples`，用 Python 3.12 执行以下命令。包中只有求解代码和必要输入。打开 `results.html` 查看自己算出的结果。在每篇的 `result.json` 里可以查看输入文件清单。[中文操作说明](quickstart/INSTRUCTIONS.md)

Download the [six-example source package](https://github.com/zhengziyuan/wireless-paper-reproductions/raw/main/quickstart/six-examples.zip), extract it, and run the commands below in `six-examples` with Python 3.12. Open `results.html` to inspect the output. Each example solves a small case from scratch. For a full figure, use the [per-study commands](replay/RUN.md).

```sh
python -m pip install -r replay/requirements.txt
python -B replay/independent_examples.py --check-files
python -B replay/independent_examples.py --output six-solves
python -B report.py six-solves results.html
```

## Run a local check

In a full checkout, follow the [verification instructions](verification/README.md) to check parameters, replay numerical results and compare charts with source tables. The [detailed guide](STUDIES.md#run-a-local-check) includes individual commands and explains what each checks. GitHub Actions cover selected components.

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
