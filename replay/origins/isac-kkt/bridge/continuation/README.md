# 桥径试验的停止复核与接续优化

[原桥径试验](../README.md) · [原模型、角度约定与统计量](../DERIVATION.zh.md) · [预算表](budget.csv) · [配对结果](paired.csv) · [逐个处理记录](selected.csv)

## 两步处理，分开统计成本

上游试验共有 36 个独立冷启动设置和 24 个共享候选起点设置，每组都是 100 条配对的随机信道。控制变量是 1 W 的数字波束、36 个单位模相位和机械盒中允许的角度。计分仍为 $U=R-10E$，$R$ 是和速率，单位 bit/s/Hz，$E$ 是按当前接收场重新拟合尺度的归一化图样误差。H、T、C 保留各自的桥矩阵。没有反射面时直接使用基站场。

这里重新读取上游完整复控制，重建场与每一个诊断。没有按收益排名截取子集。若当前侧法向残差或计入的松弛项大于 $10^{-5}$，或某个许可角度单独改变 $\pm2\times10^{-7}$ 弧度或 $\pm0.01^\circ$ 能使得分提高超过 $10^{-6}$，就列入续算。该规则重新找出冷启动 27 条、附加启动 193 条。原控制与原得分都保留。


**matched 统一最后一段的步数上限。** 冷启动原本就有 140 步信赖域预算，保持原指令。附加启动此前最多做了 24 步。对其中未过的 193 条，若实际已经接受了 $s$ 步，允许再接受至多 $140-s$ 步，重置信赖域半径，并保留原来的可行指令。前面的候选、分块优化和联合拟牛顿预算并未因此变成相同。这里对齐的是最后一段的上限，不把已通过的指令再迭代到固定步数。

**extra 另计处理可见性和机械接触的预算。** 对以上仍未通过的 42 条采用同一套角度试探、约束面修正和复核规则。每条至多两轮，每轮至多从三个候选接续，每次最多接受 140 个信赖域步。还剩 1 条在机械限位附近，另按极细网格检查相接的两个面。计数包含没有被最终选中的候选。全部操作只使用当前记录的通道和当前桥径约定。

| 设置与步骤 | 通过同侧与两档试探 | 普通残差达标 | 相对上游增加的信赖域步数 |
|---|---:|---:|---:|
| 冷启动，原值与 matched | 3,573 / 3,600 | 2,370 | 0 |
| 冷启动，extra | 3,600 / 3,600 | 2,370 | 1,908 |
| 附加启动，原值 | 2,207 / 2,400 | 1,457 | 0 |
| 附加启动，matched | 2,385 / 2,400 | 1,481 | 6,747 |
| 附加启动，extra | 2,400 / 2,400 | 1,481 | 7,497 |

普通一阶残差和同侧残差用不同的法向集合，表中两栏分别计数。**6,000 个最终控制通过同侧与两档试探，其中 3,851 个通过普通一阶残差。** 此处没有把同侧检验换成全空间驻点结论。冷启动原有 27 条未过，25 条最终效用提高超过 $10^{-6}$。附加启动原有 193 条未过，175 条提高超过该量。全部控制均无超过该量的下降。单条最大提升分别为 0.38462 和 1.45458。有限次可行更新和局部检验不提供全局最优证明。

## 哪一种代价换来了效用提升

![按两类起点和阈值列出的效用改善及分项代价](gains.svg)

[统计脚本](gains.py)只读[初值和终值](selected.csv)与[预算表](budget.csv)，运行 `python -B gains.py` 可复算这张图和[全部 21 组统计](gains.csv)。也可加 `--out 新目录名` 写出副本。先在每一档中筛出 $\Delta U>t$ 的控制，再分别计算 $\Delta R<-10^{-6}$ 和 $\Delta E>10^{-6}$ 的个数。由 $\Delta U=\Delta R-10\Delta E$，当 $t\geq0$ 时两类互斥。图中下栏仅对最后一档、$t=10^{-6}$ 的改善样本计数。

| 启动 | 效用提高 | 速率下降 | 误差增加 | 两者均无超阈退化 |
|---|---:|---:|---:|---:|
| 冷启动 | 25 | 5 | 2 | 18 |
| 共享候选 | 175 | 47 | 46 | 82 |

两类启动的 200 条改善里恰有一半出现一项超阈退化。即使改用 $t=0.1$，40 条改善里仍有 9 条牺牲速率，3 条牺牲精度。若任务要求最低速率，应显式加入约束或报告可行率。这里不更换原权重，不把 200 条当成 200 次独立信道抽样。

## 对原有结论的影响

下表给出两端都可旋转时的效用差 T 减 H。每行按同一信道配对，报告均值与一个配对标准误。镜像平均先在相同抽样号内求均值，独立抽样数始终为 100。原方位及镜像算法见[上游 B6](../DERIVATION.zh.md)。

| 来源与方向图 | 上游原方位 | extra 原方位 | extra 镜像平均 |
|---|---:|---:|---:|
| 冷启动，$b=2$ | −0.02461 ± 0.17167 | −0.02461 ± 0.17167 | +0.05510 ± 0.14023 |
| 冷启动，$b=0$ | +0.32612 ± 0.18459 | +0.33158 ± 0.18445 | +0.06296 ± 0.12838 |
| 附加启动，$b=2$ | −0.00131 ± 0.00242 | −0.00056 ± 0.00229 | −0.01451 ± 0.01513 |
| 附加启动，$b=0$ | +0.04765 ± 0.05222 | +0.05129 ± 0.05212 | +0.03675 ± 0.03233 |

[分设置表](cases.csv)把和速率、图样误差、效用和停止计数分开列出。例如 $b=2$、H、Rot+Rot 的冷启动与附加启动在 extra 后平均效用为 4.14288 和 6.58230。后者平均和速率从 10.01870 降到 9.78148 bit/s/Hz，而平均图样误差从 0.58758 降到 0.31992。效用上升来自感知改善覆盖了速率损失。

[旋转收益表](rotation.csv)中，当基站可转时，开放表面旋转相对固定表面的冷启动平均效用增益在 H、T、C 三个模型下分别为 2.243、2.227、2.295（$b=2$）和 1.050、1.301、1.350（$b=0$）。这里反映的是给定求解策略和 100 次抽样的结果。开放机械自由度时会筛选更多角度候选。不能据此给出纯几何自由度的全局增益，也不能判定哪个方向约定更接近一套没有实测标定的设备。

## 如何处理几类不同的未通过状态

- **重叠下限与姿态接触。** 冷启动设置 3、第 24 行没有可见桥径，重叠量 $A$ 约为 $1.0000315\times10^{-14}$。精确贴到机械面并重新搜索，使效用从 −0.094775 变为 −0.010146，同侧残差从 3.1226 降至 $2.13\times10^{-8}$。新的 $A$ 仍仅约 $1.00000031\times10^{-14}$，尺度对几何扰动依旧敏感。没有通过降低重叠下限来获得改进。
- **跨可见面。** 冷启动设置 21、第 90 行的同侧残差已达标，但 $0.01^\circ$ 的探针仍能提高约 0.10063。跨面候选重新优化后，效用从 1.01031 提高到 1.13418。只检查光滑区域内的梯度会遗漏这种情况。
- **机械盒与射线接近相交。** 冷启动设置 26、第 87 行，在两轮补充搜索后仍有一项同侧诊断未过。表面第一角距正限位约 $5.8\times10^{-15}$ 弧度。最后把这个角真正移到限位，并逐个检查另一个角最靠近的可表示值。按 36 位十进制数重算归一化控制，相对前一指令的效用提升约为 $1.44\times10^{-14}$，物理上可忽略。新指令的同侧残差为 $6.75\times10^{-7}$，与精确盒面接触后可以使用相应的约束法向。[保留的指令与比较记录](contacts.json)可独立复核。

详见[接触、重叠导数与局部界](METHOD.zh.md)。上述设置编号来自上游，不是论文图号。

## 复核与一处数值差异

[原生 MATLAB 复算](native.json)分别按原始、matched 和 extra 控制从 61 列原始通道参数重建接收场，核对 18,000 次端点评分。最大效用差小于 $5.07\times10^{-12}$，速率差小于 $5.00\times10^{-12}$，图样误差差值小于 $8.91\times10^{-14}$。功率、单位模和机械限位的数值偏离小于 $2\times10^{-15}$。此外，[弱回波表](weak.csv)给出跨三档计量时 135 条弱回波记录，36 位十进制归一化后重叠均高于 $10^{-14}$。

对最初入选的 220 个端点，MATLAB 还逐一重做三个阶段的两档角度试探。660 组中有一组的较大试探判定不一致。[明细](edges.json)指向附加启动设置 31、第 20 行的**续算前**控制。原同侧残差为 0.20286，两套试探判定下均需续算。该行补齐预算后效用从 2.91928 变为 2.93241，同侧残差约为 $1.45\times10^{-6}$，终态试探均通过。

差别来自 $b=0$ 的数值保护。物理正面判断是带符号方向余弦大于零，计算代码另在试探时要求最小绝对方向余弦大于 $10^{-9}$。上述原指令在 Python 双精度计算中比保护线高 $3.96\times10^{-17}$，在 MATLAB 中比保护线低约 $1.59\times10^{-17}$。两者都在同一物理半空间。MATLAB 拒绝了 Python 准入的一次试探，两边对给定指令的效用仍吻合。

[护栏敏感性表](guard.csv)对 $b=0$ 的 3,000 个控制全部重做试探。保留原判定、将数值保护线分别向两端移动 $2\times10^{-15}$、用存储方向向量或由输入角度恢复的方向做 36 位投影，五种判定下最终均无探针提升超过 $10^{-6}$。终态有 180 个控制的最小余弦绝对值落在上述微小区间内。按输入角度做 36 位投影时，第 31 号设置第 20 行的终态仍比原数值保护线低 $3.31\times10^{-17}$。因此不能声称这条内部试探保护线逐位跨平台一致。这个差异不改变实际前后半空间、机械限位或终态通过数。

## Reproduction commands

Run from this folder. Keep the [parent bridge directory](../README.md), the shared ISAC source modules and [channel inputs](../../../isac/draws/m4k2.csv) at their published relative locations. Use Python 3.12, NumPy and SciPy. One BLAS thread is recommended. Each case has 100 paired channels. A draw number is one-based. A case ID starts at zero. In numeric tables, family 0 denotes cold starts and family 1 denotes the common candidate restart. Levels 0, 1 and 2 mean original, matched and extra.

For a check of the released controls and all sparse corrections, run

```text
python -B test_follow.py
python -B replay_follow.py
python -B guard_sensitivity.py
```

The six tests cover first and second derivatives for H, T, C and direct links, weak target levels, visibility roots, box faces and normalized scoring. Replay reconstructs which controls were eligible, re-evaluates all 6,000 controls in each of the three stages, checks costs and numerical tie decisions, and compares the generated tables. The last command repeats the step-guard sensitivity check on every $b=0$ setting. Its output lists final failures by guard, and `--out` writes the three detailed tables. In MATLAB R2022b, use `out = check_follow()`. Its optional detailed rows correspond to [edges.json](edges.json). It scores all three stages and probes the 220 initially flagged controls at every stage. It does not run an optimizer.

For a fresh continuation using the released upstream commands, set `--root ..` where that argument appears in the last four commands below. For a complete run from the input CSV and code alone, use all six commands as printed. Choose new directory names. The first two commands never read the published numerical solutions. No historical score table is required.

```text
python -B ../solve_bridge.py fresh-controls
python -B ../bridge_restart.py --root fresh-controls
python -B continue_bridge.py fresh-updates --root fresh-controls
python -B box_contact.py fresh-updates
python -B replay_follow.py --root fresh-controls --records fresh-updates --out fresh-tables
python -B guard_sensitivity.py --root fresh-controls --records fresh-updates --out fresh-tables
```

`box_contact.py` takes only the updates folder. To split the continuation search, use `--parts` with different subsets of 0 through 5. Finish all six parts before the exact-face check. In MATLAB, run `out = check_follow('fresh-updates','fresh-controls','fresh-tables')`. Each new output is created exclusively. A solver path can vary at a nearly tangent direction or a nearly tied candidate. For fresh runs, compare physical commands, output metrics and diagnostics. The number of selected cases can vary. The six files named `updates-*.json` only store the selected commands. Apply `contacts.json` last. The upstream solutions remain unchanged.

### Reading the records

- [budget.csv](budget.csv) counts additional trust steps and trial evaluations cumulatively relative to the upstream controls. No change in the ordinary residual threshold is made. The matched stage limits accepted trust steps to 140 per original or restarted solve. It does not equalize the earlier initialization costs. Extra treatment is listed separately.
- [cases.csv](cases.csv), [paired.csv](paired.csv) and [rotation.csv](rotation.csv) give all stage means and paired standard errors. H-T denotes T minus H. The mechanical rotation contrast holds the base station limit fixed. These are finite-budget estimates with 100 common input draws.
- [registered.csv](registered.csv) contains paired post-treatment metrics for the independent MATLAB audit. Each `diagnostics-*.csv` includes every row in its case interval, including unchanged controls. [selected.csv](selected.csv) lists eligibility, intervention, spending, scores and local bounds for all 220 flagged controls.
- [native.json](native.json) records the initial MATLAB audit. [edges.json](edges.json) repeats it with detailed trial logs, including one threshold disagreement before continuation. The [cosine checks](guard-detail.csv) distinguish an internal guard near $10^{-9}$ from physical illumination at positive cosine. The [grouped data](guard-by-case.csv) cover all 30 uniform-front cases at each stage. No final probe exceeds the gain threshold in the five guard variants.
