# 多星协作的安装高度与球面净空

[English](#english) · [几何证明与功率核查](GEOMETRY.zh.md) · [站点](sites.csv) · [六用户结果](performance.csv) · [高度差分](height-effects.csv) · [三星与单星](architecture.csv)

两个抬升方案使理想平板和相关视线离开了名义球面。降低用户高度后，384 对结果中有 356 对的最小 SINR 与和速率同时降低。三星与所配单星之间的排序保持不变，优势取决于单星的纬度与阵形。[直接查看实测结果](#实测结果)。

## 问题与对照设计

旧[共同倾转方案](../mount/NORMAL.zh.md)在球面上放置用户与 RIS 参考角点。对六块有面积的面板逐点检查时，最深处进入名义球面约 4.054 m。这个补充试验保留旧解，用两个高度组合重新计算图 4、5、11、12 的共同配置。所有高度都是相对于理想球面的径向高度。

| 代号 | 用户 | RIS 角点 | 用途 |
|---|---:|---:|---|
| `tilted` | 0 m | 0 m | 既有倾转实验，保留作参考 |
| `A` | 6 m | 6 m | 两端同步抬升 |
| `B` | 1.5 m | 6 m | 较低的接收终端 |

GT 仍在球面上。各 RIS 取 $5\times5$ 个子面，1 m 节距，使用第一个子面中心作不动的局部角点。每个站点用四条可能的 LEO 入射方向，最大化最小的入射与出射余弦乘积，方向指数 $q=1$。安装法向对同一高度下的所有功率、保护门限、星数和算法固定。两套新方案都重算直达、卫星至 RIS、RIS 至用户、GEO 干扰及保护站链路。RIS 末段 0.02 幅度校准保留。

每种高度有 120 个配置。LEO 莱斯因子取 0、20 dB，末段取 10 dB，GT 门限为 0.01 至 0.12，步长 0.01，单位为噪声功率。三星共 24 个配置，每星 50 W、$4\times4$ 发射阵列。单星共 96 个配置，150 W、纬度 $1.25^\circ$ 或 $2.5^\circ$，阵形 $6\times8$ 或 $4\times12$。两种体系的总预算都是 150 W、48 个阵元。三星还要满足各星独立的平均功率约束。

## 从空结果目录复算

在本目录打开终端。沿用[项目数值环境](../../../RUN.md)。下列三个目录名均应尚未使用。

```sh
python -B check.py --copy-code minimal
python -B minimal/elevated/deploy.py solved
python -B check.py --run solved --dense --save compared
```

第一条命令只复制 19 个 Python 文件。第二条命令在没有图、旧相位、旧波束或预计算矩阵的情况下，重求两个抬升方案和零高度对照，依次写出 `geometry.json` 和每组 20 个配置的状态文件。最后一条命令从本次解重构矩阵、计算六用户表现，随后才读历史记录。在 `compared/differences.csv` 查看全部 1,152 个终态。几何和解记录完全一致时，程序才将已测的 MATLAB 跨实现误差用于本次数据，重新生成四张表与汇总。若数值环境影响迭代轨迹，程序会列出不一致的组并返回非零状态。

已有仓库可直接执行以下命令。第一条只使用 Python 标准库，复核两次求解的摘要、全部配置和表格。第二条还使用 NumPy 和 SciPy，重建几何并对已存解做矩阵复评。两条命令都不重求波束和相位。另可用 `python -B check.py --test-prices` 检验单星资源价格的三个解析例子。

```sh
python -B check.py
python -B check.py --dense
```

[独立 MATLAB 函数](check_heights.m)从坐标和角度证书重建阵元、链路和接收矩阵，逐项复评 A、B 的 768 个终态。不需要 CVX。以下第一行读取本目录的结果，第二行可用于刚完成的复算。

```matlab
check_heights()
check_heights('solved')
```

## 怎样核对表里的每一行

- [站点表](sites.csv)给出 12 份站点几何证书的关键数值。`frame_m` 是矩形外框的最小带符号高度，`support_m` 是包括整块外框与相关视线的保守净空下界。GT 单列在 [geometry.json](geometry.json) 中。
- [逐方法表](performance.csv)的 `minimum` 是六个线性 SINR 的最小值，`sum_rate` 是同一设计上的 $\sum_i\log_2(1+\gamma_i)$，单位为 bit/s/Hz。`case` 的 `M` 和 `S` 分别表示三星、单星。三星行的 `latitude=0` 为配置标识，三颗卫星实际在 $-2.5^\circ,0^\circ,2.5^\circ$。`selected` 和 `stop` 仅适用于自己执行相位搜索的方法。
- [高度差分](height-effects.csv)逐项给出 A 对 `tilted`、B 对 `tilted`、B 对 A。每组包括三星的 8 种方法和单星的 2 种方法，均含 384 个同条件配对。`_percent` 是左值除以右值减一后的百分比。`_vote` 按相对差判断，绝对相对差不超过 $10^{-7}$ 记为持平。`_floor` 与 `_ceiling` 给出考虑两种实现和指定回缩后，左值减右值的区间。`_check` 的 `overlap` 表示区间不足以定序。
- [体系对照](architecture.csv)左边为三星，右边为配对单星。逐项保留两种单星阵形，`best_minimum=1` 标记同一纬度上最小 SINR 较高的单星阵形，和速率也用同一设计。`_flip` 计入相对未抬升对照发生严格反转的行，`_separated_flip` 还要求两次排序均通过回缩区间核验。反转均固定同一单星阵形。
- [汇总](summary.json)按高度、算法和体系分组。每个比例都是确定性场景间的配对结果。同一三星解可与多个单星配置比较，这些条目不构成独立统计样本。

[每次求解](deploy.py#L61-L103)使用一个直达对齐起点和两个固定种子的随机起点。`AP-AO` 联合调整相位与统计波束，`MR-S-TS` 与 `MR-TTS-TS` 分别按统计匹配与快速匹配设计。`PA` 沿用当次 AP 相位重配功率，`NoRIS` 去掉级联路径。胜出规则优先选择满足停止判据的记录，再比最小 SINR。固定相位的相对价格间隙为 $(U-L)/\max(1,U)$，上限 $2\times10^{-7}$。若一轮 AP 的功率求解未达到该精度，调用[受检功率步](../mount/stage_prices.py#L34-L51)，保留补充不等式和重置价格的尝试。阶段历史在各配置的 `history` 中，异常详情在 `corrections` 中。价格上界只约束该组固定相位的功率内问题。外层相对目标变化小于 $10^{-5}$ 并不能证明全局最优或最终相位梯度为零。

## 实测结果

### 几何和独立校核

按理想球面的坐标定义，两组高度都消除了原先约 4 m 的穿入。最小净空按**整条线段**计算。下表最后一列还覆盖卫星发射矩形、GEO、整块平板与对应用户。GT 保留为球面端点，单独检查，各射线一离开该点就向球外延伸。

| 高度 | 子面中心相关线段最小净空 | 外框最小净空 | 整体保守下界 |
|---|---:|---:|---:|
| A | 1.946484 m | 1.439795 m | 1.439793 m |
| B | 1.500000 m | 1.419919 m | 1.419918 m |

B 的 24 个“用户方向与卫星方向”夹角中有 12 个为钝角。第 3 个站点若让面板直指用户，四个卫星方向都会落在面板背后。重新选取法向后，最弱余弦乘积达到 0.419417，与混合上界一致。该安装证书仅针对角点方向的前向增益。详见[几何证明](GEOMETRY.zh.md)。

[MATLAB R2022b 的独立回代](native.json)覆盖 768 个抬升方案终态和 2 个单列的中间状态。每种高度中，三星以及按纬度与阵形区分的四种单星布局各 24 项。矩形、中心线段和支撑下界的跨语言差均小于 $10^{-9}$ m。终态逐用户 SINR 最大绝对差为 $2.52\times10^{-7}$ 以内，和速率差为 $4.59\times10^{-8}$ bit/s/Hz 以内。`maxima` 依次记录逐用户 SINR、最小 SINR、价格上界、每星功率和 GT 泄漏的最大绝对差，以及直接复评的功率与 GT 约束最大正超量。抬升试验中的这两项超量分别不超过 $4.24\times10^{-8}$ W 和 $1.07\times10^{-9}$ 个噪声功率。以 0.999999 统一回缩发射功率后两种实现均有正余量。本文的数值余量没有覆盖地形、楼宇、支架厚度、真实反射方向图、阵元耦合、相位量化或菲涅耳区遮挡。

### 数值重算与停止条件

两次独立运行都从仅含 19 个求解源码文件的新目录开始。第二次由 `check.py --copy-code` 导出求解源码。使用单线程 Python 3.12.16、NumPy 2.3.5、SciPy 1.18.1。同一计算环境下，两次得到的 `geometry.json` 和 18 组状态文件逐字节相同。复算后再核对，零高度的 120 项记录与[原先保留的解](../mount/states/tilted/)一致，因此这里不再复制该目录。两次运行使用同一套 Python 求解方法。MATLAB 独立完成物理复评，没有另行搜索最优解。

每个高度有 264 个相位设计，每个设计三个起点，均满足相应停止条件。B 的 AP-AO 共遇到 7 次初始价格间隙超限。其中 M065、M066 的 6 次由现有修正解决，S078 的第 3 个起点在首轮需另做一次[单星价格平衡](price_balance.py)。该步最小 SINR 下界从 6.751276 升至 7.275170，全方向上界从 222.890347 收紧到 7.275170。继续迭代后，三个起点的最终结果都为 7.275231，差异在 $5\times10^{-14}$ 内。修正前后的价格和波束功率均可在同一组相位上复评。详见[单星算例](GEOMETRY.zh.md#真实算例)。

A、B 各有 822 次 AP 外层功率更新。修正后最大阶段相对间隙分别为 $1.734\times10^{-7}$ 以内和 $2.340\times10^{-8}$ 以内。重新配波束后，入选 AP 解中的最大用户相位梯度范数分别约为 0.003615 和 0.003501。这里满足的是外层目标变化停止条件，不能据此认定联合驻点。Python 稠密矩阵回代的最大绝对差为 $5.58\times10^{-12}$ 以内。

### 抬升后有多少项提高或降低

下面按未回缩数值的相对差计次。每行 384 个同方法、同预算的配对，包含 72 个无 RIS 的三星参考设计。此组数据中最小 SINR 与和速率恰好有相同的升、平、降计数。两项指标的变化幅度不同。

| 左侧相对右侧 | 升 / 平 / 降 | 最小 SINR 变化中位数 | 和速率变化中位数 |
|---|---:|---:|---:|
| A 对 `tilted` | 242 / 0 / 142 | +0.0041% | +0.0022% |
| B 对 `tilted` | 55 / 0 / 329 | −0.7717% | −0.3941% |
| B 对 A | 28 / 0 / 356 | −0.7817% | −0.4032% |

考虑跨语言复评差异与统一回缩，A 对 `tilted` 的 M058、MR-TTS-PA，以及 B 对 `tilted` 的 M055、AP-NoRIS 各有一项无法定序。B 对 A 的 384 个方向都通过区间核验。只看其中含 RIS 的 312 项，7 项提高，305 项降低。所有 120 项 AP-AO 都降低。B 对 A 的最小 SINR 变化范围为 −2.838% 至 +0.692%，和速率变化为 −2.003% 至 +0.390%。少数反向变化中，M058 的 MR-TTS-TS 达到这两项的上端。完整数据在[高度差分表](height-effects.csv)。

调整高度会改变直达与反射路径的相位差、法向和方向损耗。无法从这种成组变化推出单一因果机制。即使保持面板角点与全部卫星不动，用户高度改变也会改变直达线和 GEO 干扰。因此无 RIS 参考设计同样需要重算。

### 哪种体系在这些安装条件下占优

**三组高度给出相同的配对方向。** 同一门限、莱斯因子和方法下，逐项比较三星与单星的 192 对结果。最小 SINR 与和速率的配对区间均可分离，A 和 B 相对 `tilted` 均无同阵形反转。下表中左侧为三星。最后一行是前两行中特定选择的子集，不能相加。

| 单星参照 | 三星高 / 平 / 低 | 如何选择 |
|---|---:|---|
| 纬度 $1.25^\circ$ | 96 / 0 / 0 | 两种阵形分别比较 |
| 纬度 $2.5^\circ$ | 12 / 0 / 84 | 两种阵形分别比较 |
| 两个纬度合并 | 48 / 0 / 48 | 每个纬度只取最小 SINR 较高的阵形 |

纬度 $2.5^\circ$ 的 12 项三星优势都来自 20 dB、MR-TTS-TS 对 $4\times12$ 单星。这 12 项若改与同纬度的 $6\times8$ 单星相比，均由单星占优。以 B、20 dB、门限 0.06 的 AP-AO 为例，三星 M040 最小 SINR 为 5.333099，和速率为 15.977470 bit/s/Hz。对照同样为 150 W、48 个阵元的单星，得到

| 单星配置 | 纬度与阵形 | 最小 SINR | 和速率，bit/s/Hz |
|---|---|---:|---:|
| S068 | $1.25^\circ$，$6\times8$ | 1.179351 | 6.743391 |
| S069 | $1.25^\circ$，$4\times12$ | 1.153806 | 6.641329 |
| S070 | $2.5^\circ$，$6\times8$ | 5.491738 | 16.191628 |
| S071 | $2.5^\circ$，$4\times12$ | 5.421939 | 16.098053 |

因此此处的协作收益要同时注明单星位置、阵形、方法和预算。方向排序对这两种抬升有稳定性，数值本身仍随几何变化。用户 3 与 GT 共用经纬度，模型把两者视为理想端点，不讨论设备之间的实际遮挡。

## English

These controls test a deployment assumption behind Figures 4, 5, 11 and 12. At zero height, a tilted panel has cell centres up to 4.054 m inside the nominal earth sphere. The original `tilted` records stay available. A raises both the terminals and the reference corners to 6 m. B keeps those corners at 6 m and uses terminals at 1.5 m. GT stays on the sphere. The code checks the exact minimum radius of each centre ray and a half-space containing the entire ideal frame, the receiver and the orbital transmit apertures.

Each panel keeps the same 25 cells at 1 m pitch. Its normal maximizes the weakest product of positive incidence and departure cosines over four possible LEO directions. The upper bound for any weighted mean direction $d$ is $(\|d\|+u^{\mathsf T}d)/2$, where $u$ points to the terminal. The code verifies a positive feasible value matching this upper bound, even with obtuse ray pairs. The GEO interferer gets its own angular factor. The terminal-leg amplitude calibration stays at 0.02. The last leg uses exact cell ranges, with a first-order array approximation on the long links. See [the geometry and power derivation](GEOMETRY.zh.md).

Use the three shell commands above to export just 19 Python files, solve all 360 configurations and compare the 1,152 endpoints. The solver takes no input tables or archived states. The local checks are `python -B check.py` for files, settings, prices and tables and `python -B check.py --dense` for physical replay. `check_heights()` in MATLAB rebuilds the two raised profiles independently from geometry and saved policy parameters. It evaluates the policies without running a second optimizer.

In [height-effects.csv](height-effects.csv) the change is relative to the right-hand profile. In [architecture.csv](architecture.csv) it is relative to the specified single-spacecraft array. `minimum` is the smallest of six linear SINRs. `sum_rate` uses the same beams in bit/s/Hz. The `_vote` fields use a $10^{-7}$ relative tie tolerance. The `_check` fields account for the observed implementation differences and a common power multiplier of 0.999999. `overlap` means the intervals cannot resolve the ordering. These deterministic comparisons have reused cases. They do not quantify sampling uncertainty, hardware tolerances, terrain or local optima.

A and B have whole-frame and ray clearance lower bounds of 1.43979 and 1.41991 m, excluding the fixed surface endpoint GT. For B versus A, the minimum SINR increased in 28 and decreased in 356 of 384 matched comparisons, with a median change of −0.782%. The corresponding sum-rate counts were identical and the median change was −0.403%. At each height the three-spacecraft design led in all 96 comparisons with the $1.25^\circ$ single-spacecraft reference and only 12 of 96 with the $2.5^\circ$ reference. No same-array comparison reversed after raising the sites.

Both isolated Python runs produced the same 19 files byte for byte. Seven AP stages in B required price corrections. The original numerical solver returned a nominal success flag on one intermediate step of S078 with a 0.970 relative gap. [A two-resource check](price_balance.py) closed the gap to $1.51\times10^{-14}$ or less at the same angles. All three starts finished at virtually the same value. The repair verifies an intermediate step, with no claim of an added final performance gain.
