# 入射方向、相位字与滑动层的性能边界

[推导 H1–H9](DERIVATION.zh.md) · [电子相位和滑动相位对照](comparison.csv) · [全部停点的严格界](ceiling/README.md) · [程序入射的原版重算](../ECHO.md) · [独立生成命令](#rebuild) · [English](#english)

**图 15、16 的建议读法。** 按给定发射机位置和出射方向，先看下面两张图。上排是逐目标合成回波后的最弱 SINR，下排只改变入射斜率，比较电子板的最弱成绩。所有目标轮流照射，每次都计入其他目标的干扰。电子 RIS 可逐次改写，滑动 MIS 的两张相位板在所有照射中保持不变。评价目标是最弱 SINR，不包含两种硬件切换时间或成本。

![图 15，两种回波系数下的功率扫描](physical-15.svg)

![图 16，两种回波系数下的目标数扫描](physical-16.svg)

## 改了什么，保留了什么

- **入射相位。** 发射机在 $(-10,0,0)$ m。用负传播相位，沿行每移动一个单元，来波斜率为 $-2\pi/3$。原程序取正号。[原功率图](../figures/echo-15.svg)和[原目标数图](../figures/echo-16.svg)保留程序定义和求解预算。新图的 `path` 用两段距离展开，`program` 取原程序入射，`normal` 给出法向入射。三种均从头求电子相位。连续 MIS 可在第一层补偿入射，三者的**可行域等价**。改进 MIS 的增益来自新的相位与停点搜索。
- **几何。** 图 15 用 4 个目标，方位角 0°、90° 与极角 30°、70° 取直积，功率在 15 至 30 dBm 间每 3 dB 一点。图 16 用 30 dBm、极角 50°、1 至 6 个目标，方位均匀覆盖 0° 至 90°，单目标取 45°。第一层与电子基准均为 10×10，第二层为 8×8，共 9 个停点。按相位响应程序，以行号乘 x 方向余弦。两层同时转置即可换用另一种阵元编号。
- **绝对标度。** `archived` 采用程序归一化 $4.096\times10^{-6}$ 每瓦，`declared` 暂按单 PRI 的 $10^{-7.388}$ 每瓦。分别乘 $10^{(P_{\rm dBm}-30)/10}$ 得到 $p$。两种解释重新求解，计算 $\gamma_k=p|F_k|^4/(1+p\sum_{i\ne k}|F_i|^4)$ 后才转 dB。设备链路的绝对标定仍缺独立证据。
- **优化。** 所有有限比特电子设计先做连续松弛、相位投影和一至两单元交换，再用干扰价格筛选和枚举可能追平的字。滑动板按七组出射几何，遍历互异停点分配的对称代表。对所选功率下可能共用停点的情形，另验两目标算子界。用一次二次相位拟合和三组固定种子的随机初值做幅度对齐，再用真实干扰梯度筛选并精修相位。固定路线后还会重新选择全部停点，最后在同方向的不同功率和增益间交换初值。

## 哪些结论能由数据支撑

以下均为 dB，按两段路径的一阶模型。每个电子列都能写出实际的相位指令。原 MIS 也按同一有效相位坐标系复评，每档的信道、噪声、孔径和目标数不变。

| 实验 | 旧 MIS | 新 MIS | 1 比特 | 2 比特 | 连续 RIS |
|---|---:|---:|---:|---:|---:|
| 图 15，存档，15 dBm | 6.9869 | 7.4505 | 3.4581 | 9.2637 | 11.0317 |
| 图 15，存档，30 dBm | 20.7760 | 21.2798 | 18.3601 | 23.8117 | 25.6946 |
| 图 16，存档，1 个 | 26.1236 | 26.1236 | 18.3464 | 24.3189 | 26.1236 |
| 图 16，存档，2 个 | 25.3175 | 25.4654 | 18.6042 | 24.4887 | 26.1234 |
| 图 16，存档，6 个 | 17.9402 | 18.0247 | 16.3163 | 20.7260 | 22.2113 |
| 图 15，单 PRI，30 dBm | 2.1562 | 2.5567 | −1.5389 | 4.3081 | 6.0825 |
| 图 16，单 PRI，2 个 | 5.4134 | 5.4637 | −1.3994 | 4.4859 | 6.1200 |
| 图 16，单 PRI，6 个 | −0.5019 | 0.4860 | −1.7412 | 4.1433 | 5.8577 |

**换传播符号。** 在其他参数和新算法都一致时，`path` 相对 `program` 的最弱成绩，一比特最大绝对变化为 1.08181 dB，二比特为 0.12103 dB，连续时约为机器舍入量。最大的一比特变化来自图 16 单目标，存档系数下从 19.42823 降至 18.34642 dB。没有改变两版中电子板与滑动板的胜负。但把法向替代真实斜入射会改变两个结果。图 16 双目标时，滑动板相对二比特板的存档差值从法向的 −0.57693 变成按路径的 +0.97677 dB，单 PRI 从 −0.57533 变为 +0.97775 dB。差值为可行设计之间的比较，下面另列严格上界的范围。

**加大求解力度。** [相位和停点搜索](improvements.svg)使 24 个滑动设置中的 22 个提高超过 $10^{-7}$ dB，最大提高 1.58556 dB，出现在单 PRI 的图 16 四目标。原始入射、法向、按路径共 540 个有限相位问题，30 个目标的成绩在首轮字之后提高超过 $10^{-7}$ dB。统一增加求解预算后再比较入射，避免把搜索带来的增量算给符号修正。

![固定传播口径比较增加搜索带来的改善](improvements.svg)

**区分可行值和上界。** [相对电子上界](margins.svg)用已实现的滑动成绩减去电子上界。正值能支持滑动方案优势，负值本身不能证明电子板占优。反向结论要用电子板的一组可行字超过任意两层相位与停点的上界。

![已实现的滑动设计减去电子板上界](margins.svg)

每种物理模型都有 24 个设置。[独立的区间核验](ceiling/README.md)给出以下双向结论。

- [一比特](ceiling/opposite.csv)的 24 项均有一对连续滑动相位高于全部逐目标电子相位字。这不代表滑动硬件只需一比特精度。
- [二比特](ceiling/ceilings.csv)在图 15 的 12 项、图 16 三至五目标的 6 项、图 16 六目标单 PRI 的 1 项，能用可实现的电子指令超过任意滑动设计。图 16 一至二目标的 4 项严格支持滑动方案。存档系数下六目标的可行值有利于二比特板，基本上界仍有重叠。在每个停点纳入其他五个方向的干扰，[新的全局上界](ceiling/priced/README.md)在三种传播模型下均低于二比特可行值。[全部比较与优势下限](ceiling/comparison/README.md)保留基本界和后续推导。
- 连续电子板可在各个目标时隙直接复制当时 100 个位置的等效相位。在没有电子切换约束的模型内，它的理论最优成绩至少等于任何两层滑动设计。单目标时两者可以完全对齐。

## 对 10 m 传播距离有多敏感

[相位曲率](phase.svg)和[相对扩散](spread.svg)均把每个收发端至单元的长度直接代入。先测试平面波指令原样用于新模型的成绩，再允许针对新模型调相。两种模型中，旧物理指令的滑动成绩最多分别下降 0.05537、0.05453 dB。允许重新调相以后，与平面波新解的差异在 0.00708 dB 内。这个量随口径和传播距离变化。新模型也假定理想单元，未对掠入射损失、互耦、遮挡或仪器进行标定。

![两段距离加相对球面扩散](spread.svg)

[直接传播数据](distances.csv)和[条件差值](effect.csv)保留所有原样指令、再优化成绩与配对差值。[迁移证书](ceiling/nearby.csv)用范围界传递平面波的保守上界，和直接重算的结果相互校验。

## 表格与核验范围

| 文件 | 每行是什么意思 |
|---|---|
| [comparison.csv](comparison.csv) | 72 行，按图号、从 0 起的点号、标度和入射分组。所有 `mis_` 及 `b0_`、`b1_`、`b2_` 前缀的成绩或差值用 dB。0 表示连续相位。`before` 保留前一算法，`after` 是最终可行值，`upper` 是逐目标上界中的最小值。`margin` 为滑动方案减上界。 |
| [plane-controls.csv](plane-controls.csv) | 810 个逐目标电子控制，线性 SINR。`holder` 是第一次的 Hölder 上界。`early_` 表示前两轮之后。`flips` 计前两轮与原相位字相比的改动，`extra_flips` 只计补算。允许整体旋转一个相位格的整数倍后再计数。 |
| [plane-mis.csv](plane-mis.csv) | 24 个滑动设置的分配数、对称类数、同停点上界、首次与转用后的成绩。`level`、`transfer_dB` 用 dB。`local_log` 为半径 $10^{-4}$ 弧度内自然对数增量的浮点上界。 |
| [sphere-controls.csv](sphere-controls.csv) | 540 个逐目标电子控制，线性 SINR。`fixed` 原样使用平面指令。`fresh` 为直接传播求解。`final` 保留两者较好值。 |
| [distances.csv](distances.csv) | 48 个直接传播设置。`mis_fixed`、`mis` 分别是沿用和允许更新后的成绩。各硬件在同一模型中比较，均用 dB。 |
| [effect.csv](effect.csv) | 24 组差值。`path_minus_program` 和 `path_minus_normal` 的顺序与字段名一致。`low`、`high` 允许两边各自到达求解区间的端点。 |

滑动设计按 `0,1,...,8` 逐行编号，停点行、列为编号除以 3 的商、余数。7 个方向组的代表分配数依次是 768、4、21、135、768、3,816 和 15,144。24 个选中解均通过规定的一阶残差和互补松弛阈值。按 H8 计算的最大局部增益上界为 $6.77\times10^{-9}$ 自然对数单位，不能代替全域上界。

<a name="rebuild"></a>
## 从空目录生成

在本文件所在目录运行。安装 [Python 依赖](../../../requirements.txt)，在**启动 Python 之前**将 `OPENBLAS_NUM_THREADS`、`MKL_NUM_THREADS`、`OMP_NUM_THREADS` 设为 `1` 以复用参考线程数。两个输出目录均须是新路径。

```sh
python -B isolated.py fresh-echo
python -B rebuild.py report fresh-echo/result compared-echo --full --check
```

第一条只复制求解用的 Python 源文件，重新生成十二个几何设置，阻止读取外部实验数据。计算三类入射、全部相位字搜索、两层初值、停点优化和两组直接距离模型。`run.json` 记录脚本与结果摘要。优化阶段没有历史控制、旧图、曲线、存储解或缓存排序输入。

第二条先形成对比表。只在此时才读 `../power` 中的四个旧版求解块，给 MIS 补入比较列，并确认旧解没有胜过新解。`--full` 启用独立候选展开，`--check` 最后对照存档，要求记录内容一致和 12 份图表逐字节相同。不同数学库可能改变相位相等时的选择。跨平台比较应保留差异并核对实际成绩，可省去 `--check`，仍保留约束检查。`--power` 可替换对比用的上游相位目录。

[实际重算记录](regeneration.json)列出 16 个脚本的各自摘要和合并摘要。求解 352.031 秒，产生配置一份和 154 个数值块。后续补入历史对照、候选复核和比较用时 68.313 秒。154 个数值块逐项一致，6 张图和 6 张表逐字节一致。这里的时间只描述这台机器的一次运行。

也可在一个新的工作目录名下分三次运行优化。第一条新建文件夹，后两条只使用前面生成的文件。

```sh
python -B rebuild.py solve work-echo --stage electronic
python -B rebuild.py solve work-echo --stage movement
python -B rebuild.py solve work-echo --stage distances
python -B rebuild.py report work-echo paired-echo --full
```

已有数据的针对性检查如下。

```sh
python -B alphabet.py
python -B projected.py
python -B offset_search.py
python -B echo_tables.py --full
python -B illumination_plots.py
python -B illumination_plots.py --out fresh-svg
```

若指定 `--power`，文件名和分组必须与 `mobile_finish.BANK` 一致。`stops/` 只含新增的负斜率控制，另外两个斜率的初始控制分别来自上层目录的 `ris-*.json` 和 `pulse-*.json`。`search/`、`last.json`、`sphere-last.json` 保留逐相位字可核验的改进。`seeds/`、`polish/`、`distances/` 包含完整相位、停点与求解状态。多次重算采用独立目录，保留前两轮仍有缺口时的上下界。

MATLAB 从此目录运行 `report = check_illumination();`。它按逐元复场复算 810 个平面电子设计和 540 个直接距离设计，检查全部离散字、首次支撑界和 48+48 对滑动相位，另算最优停点及相位导数。大规模枚举和整数区间程序在 Python 中完成。只读表格和画图不能替代求解或枚举。

## English

A [second run](regeneration.json) copied only 16 solver files into a fresh directory. It generated the settings and 154 numerical blocks in 352.031 seconds. Only then did the reporting step add the old controls, verify the word searches and compare all blocks. That step took 68.313 seconds. All 12 chart and table files matched byte for byte on the test machine.

For the physical sign use **path**. A BS at $(-10,0,0)$ m and an outgoing positive steering exponent give the row slope $2\pi(u_x-1)/3$. **Program** retains the positive incoming ramp. **Normal** removes that ramp. Continuous first-layer phases can absorb any of these changes. A finite alphabet generally cannot. The electronic sheet can be programmed independently for every target. The sliding design uses one fixed pair of phase maps, with a choice among all nine offsets on each illumination.

The [two commands](#rebuild) first solve without numerical inputs, then attach the earlier feasible MIS states for comparison. The full verifier independently expands all surviving phase words. The search visits 100,717,350 planar candidates and 11,143,514 candidates for the two spherical models combined. Counts can include repeats in overlapping sectors. The independent checker uses a slightly narrower positive guard and a different accumulation order. It verifies the scores and remaining bounds, without requiring identical list lengths.

The [integer bounds](ceiling/README.md) are separate from these double-precision searches. They compare realizable controls against upper bounds over the opposing hardware class. The model does not include hardware efficiency at grazing incidence or switching latency. Neither gain setting has been calibrated against instruments for this test.
