# ISAC 桥径方向如何影响波束、相位和旋转

[数学说明与数值方法](DERIVATION.zh.md) · [主模型](../theory/README.md) · [复现命令与数据字典](#how-to-reproduce)

**同一组电子指令对桥径相位约定很敏感。重新选择表面相位后，大部分差异可以消除。允许重新优化时，两种约定下旋转的平均收益仍然存在。** 两条路径同时可见时，在固定姿态下精确恢复整个复信道要困难得多。

这是对图 2–7 中 30 dBm 截面的独立补充。主试验的随机路径模型保持不变。这里按统一但较短的预算重新求解，不能直接把下面的效用换进[主结果](../receiving/final/README.md)。两端随机方向在生成时分别抽取。缺少联合几何位置、延迟和校准数据，无法判定其中哪一套约定更接近特定硬件。

## 如何读这个对照

同一行信道、同一套方向和相同的正面遮挡判断，分别用三种反射面侧桥径相位。H 是主模型的共轭转置。T 只改用普通转置，对应把表面两段方向都理解为由阵心指向散射点时的同号位移项。C 在 T 的基础上恢复 H 的阵心相位。给定机械姿态时，三者的桥径可见性相同。

基站 $2\times2$，表面 $6\times6$，两名用户，共 6 个数字波束，发射功率 1 W，通信噪声功率 $10^{-3}$ W。感知图包含 66 个方向。效用 $U=R-10E$，其中 $R$ 为 bit/s/Hz 表示的和速率，$E$ 为按本次接收场重新拟合尺度后的归一化均方误差。表中第一项是基站、第二项是反射面的机械自由度。Rot 允许三个欧拉角各在 $[-90^\circ,90^\circ]$ 内，Fix 固定为零角。两者都允许调电子相位。$b=2$ 使用余弦正面振幅，$b=0$ 使用正面常振幅，背面均为零。

## 分清指令失配与重新优化

下表只看 Rot+Rot，每栏都是同一批 100 个信道的目标效用减去原 H 控制效用，均值后标出一个配对标准误。数字波束更新和相位拟合分别从原指令出发，互不叠加。图中的横线显示两侧各两个标准误。

| 从 H 切换到 T | $b=2$ | $b=0$ |
|---|---:|---:|
| 原波束、相位与姿态不动 | −5.0024 ± 0.4635 | −6.0750 ± 0.4046 |
| 只更新数字波束 32 次 | −4.3024 ± 0.4042 | −5.2822 ± 0.3668 |
| 只按桥矩阵的列拟合相位 | −0.0066 ± 0.0045 | −0.0951 ± 0.0460 |
| 各自等预算冷启动 | −0.0246 ± 0.1717 | +0.3261 ± 0.1846 |
| 冷启动后按原方位和镜像方位配对 | +0.0551 ± 0.1402 | +0.0591 ± 0.1284 |

![数字波束、相位补偿和同预算重算的配对结果](effects.svg)

以 $b=2$ 为例，原 H 控制的平均和速率为 10.0187，平均误差为 0.58758，平均效用为 4.14288。直接换到 T 后，和速率平均减少 1.4987，误差增加 0.35037，合计损失 5.0024 个效用单位。反过来沿用 T 控制切回 H 也损失 4.9132。改成保留阵心参考的 C 时，直接沿用 H 控制仍损失 5.0035。可见损失主要说明**指令需要随通道约定调整**。

[常振幅条件下的分解](paired.csv)也说明要把两个指标都列出来。在各自冷启动的 Rot+Rot 上，T 的平均效用高出 0.3261，和速率实际低了 0.1301，误差降低了 0.04563。仅比较效用不能得出和速率更高的结论。

## 哪些场能由相位补偿恢复

在 Rot+Rot 的 H 控制下，$b=2$ 的 100 行中有 36 行双径均被挡、55 行只通一径、9 行双径都通。$b=0$ 时分别为 24、69、7。没有桥径时改变相位约定不影响复信道。只有一条径时，可以把该径转置与共轭转置之间的比值吸收到每个单元的相位中，同时保留所有用户和感知场。这解释了为什么一次列拟合就能消除大量失配。

![桥径在当前姿态下的可见性及双径完整复信道分离计数](visibility.svg)

对 [H 到 T](hardware-h-t.csv)、[T 到 H](hardware-t-h.csv)、[H 到 C](hardware-h-c.csv) 各 800 次配对复评，共有 185 次两径同时可见，其中包含重复使用同一 H 控制的两种干预。每一次的数值下界都超过 $10^{-6}\max(1,\|y\|_2)$。这里 $y$ 是原反射场的向量化。即使允许每个单元任意选择模长不超过 1 的复数，保持这两个姿态也无法精确恢复全部 $4\times68$ 个复系数。这是 [B5](DERIVATION.zh.md) 给出的双精度证据，不能据此断定任意其他波束或姿态都达不到原效用。

## 旋转结论与初值敏感性

在[旋转增益表](rotation.csv)里，保持基站可转，比较反射面允许转动与水平固定两种设置。下列是冷启动效用之差，按同一行信道配对。每一行的机械条件独立筛选起点，旋转后的配置有更多可试姿态。要区分角度本身的贡献与有限搜索的差异，还可以查看表中标为 `nested` 的行。

| 表面桥径 | $b=2$ | $b=0$ |
|---|---:|---:|
| H | +2.2438 ± 0.3389 | +1.0512 ± 0.3283 |
| T | +2.2279 ± 0.3310 | +1.2967 ± 0.3117 |
| C | +2.2958 ± 0.3285 | +1.3510 ± 0.3032 |

三种约定下样本平均增益均为正。具体到每个信道，允许转动也可能搜到较差的局部解。例如 $b=0$ 采用 H 时，57 条记录有明显正增益，23 条明显下降，其余差异不超过 $10^{-6}$。小角度盒的可行控制可以直接用在大盒中，所以按本档得分保留可行基线能避免这类下降。

[镜像配对](mirror.csv)给出一个校验。当表面水平固定时，表面侧两条桥径的方位各加 $\pi$，H 和 T 恰好互换。逐行取原方位和镜像方位的差值平均，结果精确为零。这个等价不能直接延伸到倾斜的表面。仅转方位时法向可见性可能改变。同时改两个倾角虽能还原桥矩阵，表面到用户和感知网格的响应一般已变。$b=2$ 的 Rot+Rot 第 95 行在这种干预后不满足感知重叠条件，相应的 turn 统计仅使用 99 行。表首的直接复评、电子调整和完整冷启动均保留全部 100 行。

为检查局部初值影响，H 和 T 各自获得一次[相同预算的额外启动](bridge_restart.py)，使用两边同一行的候选控制，再加基于桥径、用户与感知方向的几何初值。每档从候选中保留按本模型打分的最优可行起点，最多再做 180 步联合拟牛顿和 24 步信赖域搜索。两边这时共享候选来源。这个试验单列成本、单列结果，不能算作两次独立抽样。

| 例子 | 同预算冷启动 | 共同候选与续算 |
|---|---:|---:|
| Rot+Rot，$b=2$，H 平均效用 | 4.14288 | 6.58224 |
| 同条件，T 平均效用 | 4.11828 | 6.58093 |
| 同条件，T 减 H，原方位 | −0.02461 ± 0.17167 | −0.00131 ± 0.00242 |
| Rot+Rot，$b=0$，T 减 H，原方位 | +0.32612 ± 0.18459 | +0.04765 ± 0.05222 |
| Fix+Rot，$b=2$，T 减 H，镜像配对 | +0.30529 ± 0.10444 | −0.00023 ± 0.00963 |

最后一行尤其值得注意。若只看一次冷启动，会以为两种约定的效用有明显差别。补充的同预算搜索可把这个差距大幅缩小。这里既有额外起点和步数的影响，也有两边共享候选的影响。没有做多重检验校正，不能据此确定哪一套物理约定更好，也不能用小分差证明全局等价。可直接复查[所有配对差值](restart-pairs.csv)和[每行候选及停止情况](restart-tests.csv)。

## 验证范围和没有通过的检验

[MATLAB 独立复核](native.json)从 61 列输入重建阵元、通道和接收场，复核 3,600 个独立冷启动端点、2,400 个附加启动端点、2,400 个换模型对照和 2,400 个数字波束调整终态。这里的“独立冷启动”指各条件之间不传递控制，全部试验都共享 100 行随机输入。与 Python 相比，最大效用差 $5.01\times10^{-12}$ 以内，最大归一化误差差值 $6.27\times10^{-14}$ 以内，功率、模长和角度约束的最大数值偏离小于 $2\times10^{-15}$。4,800 次单径核验的最大场偏差 $1.94\times10^{-14}$ 以内。双径不等式分别由最小二乘与奇异值分解构造见证，超过阈值的判定全部一致。

所有端点均符合物理约束，但有限步数不保证驻点。下表使用 [B7](DERIVATION.zh.md) 的诊断口径。普通残差按当前光滑区域求导。可见侧检查另计近掠射方向的单侧法向和乘子松弛。角度扰动用 $2\times10^{-7}$ 弧度和 $0.01^\circ$ 两档，每个自由坐标都查正负方向，其他电子控制不动。所有未通过的行都保留在主统计中。

| 诊断 | 冷启动 | 附加启动 |
|---|---:|---:|
| 可见侧及两档试探都通过 | 3,573 / 3,600 | 2,207 / 2,400 |
| 仅可见侧未过 | 3 | 74 |
| 仅较大角度试探未过 | 15 | 10 |
| 两项都未过 | 9 | 109 |

冷启动的普通残差有 2,370 项通过。27 个联合诊断未通过的端点分布在 13 个抽样号上。第 24 行在 $b=2$ 下未通过检验的 6 个端点均无可用桥径，均在 140 步停止，感知重叠约为 $1.00003\times10^{-14}$，非常接近当前采用的数值下限。这种控制有有限尺度，但对姿态高度敏感。$b=0$ 第 90 行中，较大角度试探就能再提升约 0.10063 个效用单位，在无反射面对照下也有相同现象。其余档位也保留真实停止记录。附加启动未通过的 193 个端点中，181 个达到 24 步上限。两批均无小试探提升超过 $10^{-6}$ 的情况。上述检验没有排除多角度同步变化或更远的可行改进。

### 接续后的结果

[停止诊断和接续优化](continuation/README.md)保留以上原始数据。先给附加启动的 193 个未过项补齐至多 140 步，再对冷启动和补足后仍未过的项分别作额外处理。6,000 个最终控制通过同侧和两档试探，3,851 个通过普通一阶判据。不同预算的计算量、同一行复核中出现的一处舍入分歧和最终的角余量都单列。

## 复现入口

在本目录运行下方命令。第一组检查现有记录，第二组只从公开输入和代码重新生成控制及表图。主模型和本试验的控制互不借用。后者的额外启动读取本次生成的冷启动控制。先读数值判定和停止信息，再比较均值与标准误。不同平台下近掠射和近似并列的候选可能引起后续搜索路径变化。

### Findings in English

Changing the surface-side bridge convention with all commands held fixed reduced mean utility by 5.0024 for the directional and 6.0750 for the uniform front pattern when both arrays could rotate. An analytic per-element phase fit reduced the losses to 0.0066 and 0.0951. In all 185 comparisons with two visible paths the numerical lower bound excluded exact recovery of the full complex field by rephasing at the source pose. Equality of utility remains possible. The mean benefit of allowing the surface to rotate was positive under H, T and C. The H/T difference after reoptimization was sensitive to initialization. Exchanging and rescoring a common bank of starts narrowed some apparent gaps substantially.

All controls passed the independent physical checks. Of 3,600 cold and 2,400 extra-start endpoints, 27 and 193 respectively failed at least one of the same-side or coordinate tests. The paired results retain these endpoints. The tests use 100 common draws, two probe sizes in both directions, and finite local searches. They do not certify global optima or determine the correct angle convention for a measured link.

## How to reproduce

This is a supplementary experiment on the 30 dBm, 4-transmit-antenna, 2-user slice. It leaves the main study and its optimization budget intact. Keep the surrounding tree when copying it. The only numerical input to the cold solve is [m4k2.csv](../../isac/draws/m4k2.csv), with 100 rows in the published order. The shared source modules are [isac](../../isac) and [isac-kkt](..). The figures are drawn from the numerical results in this experiment.

Use Python 3.12, NumPy and SciPy. Run from this folder. Single-thread BLAS helps speed and reproducibility on these small matrices. Set `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1` and `OMP_NUM_THREADS=1` in your shell before starting Python. Use the default verification commands first.

```text
python -B test_bridge.py
python -B bridge_results.py
python -B bridge_sensitivity.py
```

The first command checks the synthetic identities, visibility, the derivatives and the untouched shared bindings. The second reconstructs all 3,600 cold terminal fields, the local diagnostics and the paired comparisons. It also carries out the digital updates again and compares the numeric tables, digital endpoints and drawings. The third rebuilds each restart menu, checks the choices and scores the saved endpoints. These commands reuse released commands and do not repeat the nonlinear searches.

For an input-only run, choose new names for `fresh`, `fresh-tables` and `fresh-pairs`. Run the following commands in order. Each search writes full controls. Generation and verification use separate output paths.

```text
python -B solve_bridge.py fresh
python -B bridge_results.py --states-root fresh --out fresh-tables
python -B bridge_restart.py --root fresh
python -B bridge_sensitivity.py --root fresh --out fresh-pairs
```

A smaller cold run such as `python -B solve_bridge.py pilot --cases 0 1 2` produces the first three cases only. Use new case numbers with the same destination to complete a partial run. The paired reports require all 36 cold cases, and the second report needs 24 additional H/T cases. The candidate pool for that second search uses the newly produced cold states. It does not read published controls or historical scores. Existing command files are never replaced. Floating-point differences, especially when an angle is very close to a visibility change, may affect a local search. A fresh run should be assessed by feasibility, recomputed statistics and stopping diagnostics.

In MATLAB R2022b, from this same folder, use `out = check_bridge()` for the released commands. Use `out = check_bridge('fresh','fresh-tables')` for a new run. The independent scalar implementation [check_bridge.m](check_bridge.m) needs only base MATLAB. It rebuilds the arrays from the input file, checks target normalization, energy and angle constraints, the single-path formula and the mirror identity, and computes a numerical separation bound using an independent SVD construction. If `fresh/restart` contains any records it expects all 24. It does not repeat the optimizer.

## File guide

| File | Unit of observation | Interpretation |
|---|---|---|
| [states](states), [restart](restart) | one file per 100 rows | Complex quantities use trailing real and imaginary components. Mechanical commands are in radians. Stream order is two communications and four sensing columns. |
| [solves.csv](solves.csv), [tests.csv](tests.csv) | case or physical draw | Raw endpoint, visible paths, solver status and two coordinate probes. The visibility count is zero for off controls. |
| [paired.csv](paired.csv) | paired method and setting | `contrast=H-T` means destination T minus source H. Mean and standard error of utility, rate in bit/s/Hz and dimensionless NMSE. Up/down counts use $10^{-6}$ in utility. |
| [activity.csv](activity.csv), [mirror.csv](mirror.csv) | setting or draw | Visibility before reoptimization, numerical mismatch witnesses and azimuth/tilt interventions. |
| [rotation.csv](rotation.csv) | rotation contrast | Allowing RIS rotation minus keeping it fixed, at a specified BS limit. `change` compares two such gains. |
| [H to T](hardware-h-t.csv), [T to H](hardware-t-h.csv), [H to C](hardware-h-c.csv) | one physical draw | Original, fixed-command, phase-only, digital-only and reoptimized scores, guard flags, field distances, witness and digital update counts. `digital-*.json` saves all adjusted beam matrices. |
| [restart.csv](restart.csv), [restart-pairs.csv](restart-pairs.csv), [restart-tests.csv](restart-tests.csv) | case or matched pair | Candidate counts and winners, continuation stages, stopping data and sensitivity to initial states. |
| [native.json](native.json) | MATLAB run | Aggregate counts and maximum discrepancies. |

The labels `Rot` and `Fix` refer to mechanical freedom. Fix still permits electronic control. The first label is the base station. The second is the RIS. Case IDs 0–17 use $b=2$ and 18–35 use $b=0$. Within each block the first 12 rows are four RIS-equipped schemes crossed with H, T and C. The next four are fresh H/T solves with mirrored bridge azimuths and a rotatable RIS. The last two switch the RIS off. Horizontal fixed-RIS mirror controls are obtained exactly by swapping H and T. The matched data have 100 independent input rows throughout. Combining mirrored and original draws first preserves the intended sampling unit.

`fixed`, `digital` and `align` all start from the same source. The latter two are separate interventions. `cold` optimizes with the same cap on each side. `cold_both_pass` conditions on both local diagnostics passing and is only a descriptive subset. `nested` takes the largest utility among the controls at the same and tighter mechanical limits, then selects the rate and NMSE from that same state. A larger mechanical set gets more candidates. `turn` changes the azimuths and the compensating tilt, keeping the original electronic command. An invalid overlap is indicated by the corresponding `ok` field. A limiting score for such a row is excluded from its paired estimate. See [the derivation](DERIVATION.zh.md) for B1–B9 and all admissibility tests.
