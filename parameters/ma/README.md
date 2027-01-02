# 可移动天线双时间尺度设计 · 逐图参数索引

[全部设置 CSV](settings.csv) · [只读核对程序](index.py) · [图与实验总览](../../replay/origins/ma/README.md) · [参数来源](../../replay/origins/ma/PROVENANCE.md) · [公式推导](../../replay/origins/ma/theory/README.md) · [从输入重新求解](../../replay/origins/ma/regeneration/GUIDE.zh.md)

想改变发射功率看[图 5](#图-5)和[图 6](#图-6)，想区分阵元可移动范围与初始间距看[图 9](#图-9)和[图 10](#图-10)。评估硬件定位精度时，请先分清[用户坐标观测误差](#图-17)与[天线执行误差](#图-18)。后者还会影响阵元能否装得下。

| 研究问题 | 图号 | 横轴 |
|---|---|---|
| 逐天线更新能改善哪一个目标 | [3](#图-3) · [4](#图-4) | 已完成的整轮数 |
| 提高功率、加强视距分量 | [5](#图-5) · [6](#图-6) · [7](#图-7) · [8](#图-8) | 总功率 dBm 或莱斯因子 dB |
| 扩大移动窗口、增减用户 | [9](#图-9) · [10](#图-10) · [11](#图-11) · [12](#图-12) | 窗口参数 $A$ 或用户数 $M$ |
| 同一位置轨迹换用相关散射 | [13](#图-13) · [14](#图-14) · [15](#图-15) · [16](#图-16) | 已完成的整轮数 |
| 观测和执行精度 | [17](#图-17) · [18](#图-18) | 每个坐标分量的最大绝对误差 |
| 连续位置与离散位置 | [19](#图-19) · [20](#图-20) | 每轴候选点数 $D$ |

## 找一个设置

在本目录使用 Python 3.12 标准库。第一条只读核对全部设置。后四条还分别显示功率点、窗口点、指定轮次所在的曲线和网格点。另可运行 [测试程序](test_index.py) `python -B test_index.py`，逐图核对下文 18 个对读值、链接和参数异常提示。

```sh
python -B index.py
python -B index.py --figure 5 --x 30
python -B index.py --figure 10 --panel 6 --x 0.9
python -B index.py --figure 15 --panel 10 --x 400
python -B index.py --figure 20 --x 12
```

`--panel` 按 `panel_kind` 解读。图 10 中 `6` 表示线性莱斯因子，图 15 中 `10` 表示 dB，图 11 中 `6` 表示发射天线数。也可用 `--key m-8-100-7` 查共享设置。查询返回参数和文件位置，速率请从对应数据表取。`--export new-settings.csv` 可从同一冻结版重新生成一份索引，只写新文件。路径不同可指定 `--replay` 指向含 `origins` 和 `strict` 的目录。

**怎样读表。** [settings.csv](settings.csv) 共 346 行设置，覆盖 18 幅图的 9,930 个分组横坐标和 29,628 行数表记录。相同参数会重复出现在不同图中。图 3–18 只涉及 100 个基础求解键，另有位置误差试验。图 19、20 共有 26 种网格。以上都不能当作独立样本数。

| 字段 | 含义 |
|---|---|
| `paper`、`figure`、`panel_kind`、`panel` | 研究标识、原文图号、分组变量和分组值。面板等于数表分组，图 13–16 用颜色区分这些分组。 |
| `x_name`、`x_unit`、`x_values`、`x_count` | 横轴名称、单位、全部取值和数量。迭代图每个分组一行，以竖线列齐 1–600。其余每个分组每个横坐标一行。 |
| `setting_key`、`N`、`M`、`kappa_linear`、`power_W` | 基础求解键、天线数、用户数、线性莱斯因子和总功率。图 17、18 的键标识无误差基础设置。网格直接用 `N` 与 `D` 寻址，键留空。 |
| `A_lambda`、`xmin_lambda` 至 `ymax_lambda` | 普通窗口参数和物理位置边界，单位为波长。图 19、20 自定义矩形，$A$ 留空。 |
| `dmin_lambda`、`boundary_reserve_lambda`、`command_dmin_lambda` | 物理间距下限、每个边界的预留量、指令位置间距下限。图 18 才启用预留。 |
| `start_pitches_lambda`、`fixed_pitch_lambda` | 确定性格点初值的间距列表和图中固定阵列对照的间距。逐天线终点作为联合求解初值时另计。图 19、20 的间距列表只描述连续对照。 |
| `layout_count`、`stored_draws_per_layout`、`fresh_draws_per_layout` | 布局数、每布局的存档散射数和另行生成的散射数。 |
| `slow_policy`、`ma_beams`、`fixed_beams`、`scoring` | 位置规则、移动与固定波束族、评价口径。竖线分隔多项。没有固定阵列曲线时固定列留空。 |
| `input_record`、`config`、`table`、`chart` | 参数或过程记录、主要配置代码、主数据表和图。路径从 [MA 实验目录](../../replay/origins/ma/) 起算。过程记录用于核对，重新求解仅需下面列出的基础输入。 |

`index.py` 从主表检查每个分组、方法、横坐标、单位和评价标签，交叉读取求解记录的 `setup` 和布局编号、误差试验的实际记录、网格集合与计分样本数。还按[从头复算记录](../../replay/origins/ma/regeneration/verification.json)核对 48 个源码与输入文件的 SHA-256，统一使用 LF 换行。它不导入仿真模块、不运行优化，也不从历史图片读取参数。若改变了模型，冻结版的一致性检查会提示差异。可在自己的工作副本中进行新实验，保留原版作基准。

## 共同输入和单位

- **传播。** 波长 $\lambda=0.05$ m。用户距阵列参考点 $r=50$–$70$ m，1 m 路径增益为 $10^{-4}$，损耗指数 2.8，噪声功率 $10^{-11}$ W 即 $-80$ dBm。[geometry.json](../../replay/origins/ma/inputs/geometry.json) 中 `gain` 已等于 $b_i=10^7 r_i^{-2.8}$，未乘发射功率。散射文件 [00](../../replay/origins/ma/inputs/fields-00.json) 和 [25](../../replay/origins/ma/inputs/fields-25.json) 分别含 25 组布局，已带 $\sqrt{b_i}$。不要重复除噪声。改功率只改总功率 $P$。改距离、损耗或噪声还须同步按 $\sqrt{b_i'/b_i}$ 缩放对应散射列，并更新图 17 的距离反推。
- **几何。** [channels.py](../../replay/origins/ma/channels.py) 的 `population` 按 `folded` 取 $(Y/r,|Z|/r)$，阵列响应为 $\exp(2\pi\mathrm{i}\,t^\mathsf{T}u)$。这里 $t$ 以波长为单位。改用 `xy` 对应 $(X/r,Y/r)$，应对所有方法重新选位、评分并检查图 17 的坐标重建和全网格的方向读取。两种方向约定另有[独立布局对照](../../replay/origins/ma/plots/validation.svg)。
- **位置。** 图 3–18 默认 $A=2$，在 $[-NA/4,NA/4]\times[-A,A]$ 内放置 $N$ 个天线，最小距离 $0.5\lambda$。居中的初始阵列为两行、每行 $N/2$ 列，先按列递增，再换行。展开起点间距默认 $2\lambda$，紧凑起点和普通固定阵列间距均为 $0.5\lambda$。改变间距要联合检查 [lattice](../../replay/origins/ma/channels.py)、[region 与 inspect_feasible](../../replay/origins/ma/archive.py) 及[逐天线约束](../../replay/strict/validation/two-timescale-ma-20261229/models/block_moves.py)。初始间距与移动后的最小允许距离有不同作用。
- **配对。** 每种慢决策看同一组用户几何和长期增益，位置确定后在这组的 10 个散射时隙分别更新数字波束。主图用编号 0–49 的 50 组，先在组内平均对数速率，再跨布局平均。用户、天线数变化时取同一随机场的前 $N$ 行、前 $M$ 列。图 19、20 增加每组 1,000 次新散射，仍用相同布局。`se` 是 50 个布局均值的样本标准差除以 $\sqrt{50}$。比较两法要先按布局相减。不同横坐标、共用键和同一轨迹上的 600 轮都存在依赖。
- **来源。** [论文与程序的参数对照](../../replay/origins/ma/PROVENANCE.md) 说明了预印本第 VI 节、不同仿真驱动和存档尺寸之间的区别。旧程序有单布局、少量布局和不同扫描范围，公开主图统一选择前 50 组，无法据此确认论文所有点当时用了哪一组随机数。[较早的独立重建](../../replay/strict/validation/two-timescale-ma-20261229/README.md) 用 100 组新布局、每组 1,000 次散射及另一种方向生成法。图上读数只进入[历史对照](../../replay/origins/ma/tables/)，不参与主图拟合、筛选或停止。

## 选位、功率和统计界

[主表生成规则](../../replay/origins/ma/curves.py) 按每个图号指定求解阶段。图 3–18 的 `value` 单位为 bit/s/Hz。图 3、4 另有两条统计模型曲线，只有 `MC` 来自逐时隙对数速率。图 19、20 使用 [fullgrid](../../replay/origins/ma/fullgrid/README.md) 中的专用表。

| 方法 | 位置与快时标功率 | 适合比较的量 |
|---|---|---|
| MA-MRT | 慢时标最大化四阶矩构造的代理目标。瞬时信道矩阵整体归一化，用户功率按列范数平方分配。 | 比较 MRT 保持共用归一化时的位置影响。代理目标一般没有速率下界保证。 |
| MA-ZF | 慢时标最大化独立散射下的统计下界。快时标逐列归一化置零，每用户 $P/M$。 | 下界约束给定布局和阵列时的期望，不约束个别信道或十次样本均值。 |
| FPA-MRT | 固定半波长阵列，沿每个用户的 MRT 方向，逐时隙在幅度二次变换和非负功率搜索的可行候选中择优。 | 固定阵列有功率优化自由度，直接减 MA-MRT 时混入了功率规则的差别。 |
| FPA-ZF | 固定半波长阵列，逐流 ZF，在非负功率上注水。弱流可关闭。 | 与等功率 MA-ZF 也有功率差异。 |
| FPA-OPT | 图例为 FPA joint。逐时隙比较多起点、二次变换及延续解，也保留 MRT 和 ZF 可行对照。 | 固定位置时的较强联合波束候选，不保证非凸问题全局最优。 |

[固定候选构造](../../replay/origins/ma/regeneration/source_point.py) · [逐时隙保留](../../replay/origins/ma/retain_fixed.py) · [同功率策略对照](../../replay/origins/ma/LOADING.md) · [大样本配对与误差](../../replay/origins/ma/robust/README.md)

**停止条件有三层。** [逐天线更新](../../replay/origins/ma/archive.py) 以最后一个阵元子问题的下模型值比较相邻两轮，首次相对变化小于 $5\times10^{-5}$ 时保留该组位置，最多 10,000 轮。迭代曲线另实做 600 轮。[联合优化](../../replay/origins/ma/improve.py) 用本次逐天线首停、展开和紧凑初值，重复间距只取一次。按统计目标择优，不能看测试信道。[SLSQP 及独立停止检查](../../replay/origins/ma/accelerate.py) 每起点上限 320 次，`ftol=1e-12`。首轮检查最坏可行松弛不低于 $-2\times10^{-9}$、一阶与互补残差至多 $10^{-4}$，还查预算触顶。图 5–12 未通过项另做[二阶复核](../../replay/origins/ma/curvature.py)及[接触约束复核](../../replay/origins/ma/contacts.py)。即使统计目标改善，样本和速率也有可能下降。

## 重新计算与调参

在 [regeneration](../../replay/origins/ma/regeneration/) 中，按[依赖版本](../../replay/requirements.txt)与[单线程建议](../../replay/origins/ma/regeneration/GUIDE.zh.md)准备环境。下面是数值求解命令，与本页的只读索引检查分开。每次给出新目录。

```sh
python -B regenerate.py --key p-100-30 --output point_30
python -B regenerate.py --figures 5 6 --output powers
python -B compare_figures.py powers
python -B audit_endpoints.py powers
```

`--key` 只重算一个基础设置。`--figures` 会自动带上与所选图共用一张 SVG 的其他图号，图 19、20 分别可选。图 17、18 需用选图入口才运行完整误差试验。图 19、20 还需 `--library`，见[图 19](#图-19)。`compare_figures.py` 用于核对原条件，改变条件后应单独保存新图和新表。

**想加一个不同的参数值。** 在实验副本的 [plan.py](../../replay/origins/ma/plan.py) 同时检查 `plan()` 中的物理设置和 `axes(f)` 中的图号映射。再检查[作图刻度](../../replay/origins/ma/plots.py)、[基础求解与引用键](../../replay/origins/ma/regeneration/source_point.py)、[分组范围](../../replay/origins/ma/regeneration/regenerate.py)。例如给图 5、6 增加 36 dBm，两个功率循环的 `range(9, 34, 3)` 均需包含 36，可改成 `range(9, 37, 3)`，并延长刻度。原 30 dBm 键仍被其他图复用，应保留。新键如 `p-100-36` 的总功率由表达式换算。原有图表和检查阈值只适用于原条件，单改 CSV 不会重新设计阵列。

若要改散射库、用户分布、损耗或噪声，另建输入版本并保留生成规则、维度与摘要。[输入清单](../../replay/origins/ma/regeneration/make_snapshot.py) 对三份基础文件逐字节核对，重新求解原实验时请保持 LF 换行。[输入校验](../../replay/origins/ma/channels.py) 还会检查增益范围、方向恒等式和散射维数。自定义样本要相应调整这些条件并重新验证，避免沿用原表的样本数和标准误。

以下每图给一个快速对读值，均取自主表并按显示精度舍入。涉及误差的横轴均含零点和最大端点。

## 图 3

**逐阵元更新的 MRT 收敛轨迹。** [图](../../replay/origins/ma/plots/convergence.svg) · [表](../../replay/origins/ma/curves/fig03.csv) · [更新和首停](../../replay/origins/ma/archive.py) · [每轮评分](../../replay/origins/ma/metrics.py)

- 横轴为已完成的 1–600 轮，步长 1。每轮按序移动 6 根天线各一次。$N=6$、$M=5$、$P=1$ W、$A=2$。两组线性 $\kappa=6,100$ 分别对应 `p-6-30`、`p-100-30`。
- `MC` 是 50 组布局各 10 个对数速率的平均。`minorant` 是最后一个阵元的局部下模型，`statistical` 是整轮更新后重算的统计目标。三者都取同一轮。线性 $\kappa=6$ 第 600 轮的 `MC` 为 **12.0629**，两条模型曲线四位小数均为 11.7734。
- 一份旧 MRT 驱动只取第 5 组布局。这里统一为前 50 组。若增加轮数，要同步改 [plan.py](../../replay/origins/ma/plan.py) 的 `trace`、`axes(3)`、[curves.py](../../replay/origins/ma/curves.py) 的迭代范围和刻度。存档轨迹另有下标 0 的初态，作图从 1 开始。

## 图 4

**逐阵元更新的 ZF 收敛轨迹。** [图](../../replay/origins/ma/plots/convergence.svg) · [表](../../replay/origins/ma/curves/fig04.csv) · [ZF 统计目标](../../replay/origins/ma/MATH.md) · [下界证明](../../replay/origins/ma/theory/README.md)

- 横轴同为 1–600 轮，步长 1。$N=6$、$M=5$、$P=1$ W、$A=2$，线性 $\kappa=6,100$。与图 3 共享输入，改为 ZF 统计目标并为各流等分功率。旧 ZF 驱动有只取第 46–50 组的版本。
- 线性 $\kappa=100$ 第 600 轮的 `MC` 为 **32.5663**，`minorant` 为 20.4698，`statistical` 为 20.4699。后两者接近，只说明该轮的下模型和重算统计量接近。独立散射下 ZF 统计下界还包含逆矩与 Jensen 两步，和平均速率的差可以很大。
- 改 `archive.STOP` 会改变首停位置和后续联合优化初值。固定长度的轨迹仍继续执行，不能把停止轮次直接当作绘图长度。改轮数时与图 3 同步。

## 图 5

**强视距条件下的功率扫描。** [图](../../replay/origins/ma/plots/power.svg) · [表](../../replay/origins/ma/curves/fig05.csv) · [30 dBm 算例](../../replay/origins/ma/theory/example.json) · [波束保留](../../replay/origins/ma/retain_fixed.py)

- 横轴为 **9、12、15、18、21、24、27、30、33 dBm**。$P_{\rm W}=10^{(P_{\rm dBm}-30)/10}$，这是基站总功率。$N=6$、$M=5$、$\kappa=100$、$A=2$，键为 `p-100-功率档`。移动两种、固定三种方法都采用相同的 50×10 信道。
- 30 dBm 的 MA-ZF 为 **33.6385**，固定 ZF 为 **17.8848**。旧固定 ZF 的放松公式允许负功率，该点 500 个信道中有 71 个出现负分配，放松值约 17.9331。修订曲线用非负注水，详见[功率复核](../../replay/origins/ma/GUIDE.zh.md)。
- 固定联合波束保留的 30 dBm 结果为 **23.6279**，只运行单个多起点候选约为 23.2244。调初值或迭代预算时要连同 [fixed_cases](../../replay/origins/ma/regeneration/source_point.py) 的候选并集重新比较。

## 图 6

**中等视距条件下的功率扫描。** [图](../../replay/origins/ma/plots/power.svg) · [表](../../replay/origins/ma/curves/fig06.csv) · [功率设置](../../replay/origins/ma/plan.py) · [历史覆盖](../../replay/origins/ma/PROVENANCE.md)

- 横轴为 **9、12、15、18、21、24、27、30、33 dBm**。$N=6$、$M=5$、$A=2$，线性 $\kappa=6$，约为 7.78 dB。键为 `p-6-功率档`。五条曲线的功率规则与图 5 相同。
- 在 30 dBm，MA-MRT 为 **12.4777**，固定 MRT 为 **12.6760**。固定端另优化了功率，不能据此断言移动位置降低了性能。见[图 12](#图-12)的同功率策略比较。
- 旧记录中有 MRT 仅扫 24–33 dBm、ZF 仅算 33 dBm、固定联合波束仅扫 9–21 dBm 的版本。这里在完整功率序列上重新求解。改变 $\kappa$ 时要同步检查共享的收敛图、窗口图、用户数图和引用该功率点的键。

## 图 7

**六天线莱斯因子扫描。** [图](../../replay/origins/ma/plots/factor.svg) · [表](../../replay/origins/ma/curves/fig07.csv) · [参数映射](../../replay/origins/ma/plan.py)

- 横轴为 **−20、−15、−10、−5、0、5、10、15、20、25、30 dB**。$N=6$、$M=5$、$P=1$ W、$A=2$。五条曲线沿用图 5 的配置。输入转换为 $\kappa=10^{x/10}$。`k-6-` 后的数字通常为 $x+20$，20 dB 直接复用 `p-100-30`。
- 20 dB 时 MA-ZF 为 **33.6385**，与图 5 的 30 dBm 逐项对应。5、10、15 dB 还须打开 `spatial` 和 `trace=600`，因为图 15、16 使用相同键的逐天线轨迹。图 7 本身用联合优化并复核的位置。

## 图 8

**四天线莱斯因子扫描。** [图](../../replay/origins/ma/plots/factor.svg) · [表](../../replay/origins/ma/curves/fig08.csv) · [样本截取](../../replay/origins/ma/channels.py)

- 横轴为 **−20、−15、−10、−5、0、5、10、15、20、25、30 dB**。$N=4$、$M=3$、$P=1$ W、$A=2$。取每布局前 3 位用户、散射前 4 行与前 3 列。位置半宽、半高都为 $2\lambda$。
- 20 dB 对应 `k-4-40`，MA-ZF 为 **21.2641**。这个键还提供图 17、18 的四天线基准。要改天线数，请同步更新 `n`、`m`、阵列维数许可、基础键和窗口。图 7 对图 8 同时改变了天线数、用户数以及阵列半宽，不能将差异全归于增加天线。

## 图 9

**六天线窗口和初始展开间距。** [图](../../replay/origins/ma/plots/area.svg) · [表](../../replay/origins/ma/curves/fig09.csv) · [位置约束](../../replay/origins/ma/archive.py) · [初值](../../replay/origins/ma/improve.py)

- 横轴 $A=$ **0.5、0.6、0.7、0.8、0.9、1.0、1.1、1.2、1.3**，单位为波长。$N=6$、$M=5$、$P=1$ W，分线性 $\kappa=6,100$。只比较 MA-MRT 和 MA-ZF。半宽 $1.5A$、半高 $A$，展开间距 $A$，紧凑间距 0.5。
- 键 `a-6-6-9` 对应 $\kappa=6$、$A=0.9$，MA-ZF 为 **29.7794**。若只改起点，须保持 `aperture` 不变并单设 `pitch`。已有 `pitch-6-6-9` 对照固定 $A=2$，见[历史对照表](../../replay/origins/ma/tables/fig09.csv)中 `alternative`，属于不同求解阶段。要单独隔离窗口效果，还需匹配求解预算与起点规则。

## 图 10

**四天线窗口和初始展开间距。** [图](../../replay/origins/ma/plots/area.svg) · [表](../../replay/origins/ma/curves/fig10.csv) · [仅改间距的对照](../../replay/origins/ma/tables/fig10.csv)

- 横轴 $A=$ **0.5、0.6、0.7、0.8、0.9、1.0、1.1、1.2、1.3**，单位为波长。$N=4$、$M=3$、$P=1$ W，线性 $\kappa=6,100$，两轴范围均为 $[-A,A]$。`a-4-100-9` 的 MA-ZF 为 **20.3561**。
- 旧 MRT 有 $A=1.1,1.2,1.3$ 同步改窗口与间距的版本，旧 ZF 有固定 $A=2$、只设间距为 1 的版本。主表统一改变窗口与展开间距。在 $A=0.5$ 时紧凑、展开两个初值重合，代码不会把同一间距当两项独立证据。

## 图 11

**强视距条件下的用户数。** [图](../../replay/origins/ma/plots/users.svg) · [表](../../replay/origins/ma/curves/fig11.csv) · [功率搜索](../../replay/origins/ma/user_policy.py) · [独立新散射对照](../../replay/origins/ma/robust/paired.csv)

- $N=6$ 时横轴 $M=$ **1、2、3、4、5**，$N=8$ 时为 **1、2、3、4、5、6、7**。$\kappa=100$、$P=1$ W、$A=2$。移动与固定各有 MRT、ZF，未画 FPA-OPT。$N=6,M=5$ 复用 `p-100-30`，其他键如 `m-8-100-7`。
- 八天线七用户的 MA-ZF 联合位置结果为 **44.5440**，历史逐天线复算为 42.47184。若变更用户数范围，保留 $1\le M<N$，同步检查散射库的 8×7 上限。$M=1$ 且散射独立同分布时，位置不改变信道范数的总体分布，有限的十次配对仍可能产生差异。

## 图 12

**中等视距条件下的用户数。** [图](../../replay/origins/ma/plots/users.svg) · [表](../../replay/origins/ma/curves/fig12.csv) · [功率规则分解](../../replay/origins/ma/LOADING.md) · [逐设置结果](../../replay/origins/ma/loading-checked.csv)

- $N=6$ 时 $M=$ **1、2、3、4、5**，$N=8$ 时 $M=$ **1、2、3、4、5、6、7**。线性 $\kappa=6$、$P=1$ W、$A=2$。四条曲线与图 11 同口径。六天线五用户复用 `p-6-30`，MA-ZF 为 **32.0317**。
- 同一设置，主图 MA-MRT 减固定 MRT 为 $-0.1983\pm0.2545$。固定和移动都按列范数平方分配时差为 $+6.5764\pm0.2531$，双方都优化瞬时功率时为 $+2.8808\pm0.1817$。这里的加减量是一个布局配对标准误。改功率策略要同时改两端，并保留同一组移动位置，才能判断额外增益来自哪里。

## 图 13

**八天线 MRT 对空间相关的敏感性。** [图](../../replay/origins/ma/plots/spatial.svg) · [表](../../replay/origins/ma/curves/fig13.csv) · [空间核](../../replay/origins/ma/metrics.py) · [MRT 四阶矩](../../replay/origins/ma/correlation.py)

- 横轴为 **1–600 轮，步长 1**。$N=8$、$M=5$、$P=1$ W、$A=2$，$\kappa_{\rm dB}=5,10,15$。对应键 `s-8-5`、`s-8-10`、`s-8-15`，线性值分别约 3.1623、10、31.6228。这里八天线只服务五名用户。10 dB 第 600 轮的独立散射速率为 **16.4653**。
- 图 13–16 的每种波束、每个因子都先生成一条慢时标位置轨迹，再把相同位置和基础散射送入三种评分模型。两根天线间距为 $r$ 个波长时，`iid` 用单位阵，`bessel` 用 $J_0(2\pi r)$，`sinc` 用 $\sin(2\pi r)/(2\pi r)$，零点取 1。用对称正平方根在天线侧左乘散射矩阵。改核函数要检查维度、单位对角和正定性。
- 图中三者都对十个时隙逐次取对数后求均值。相关 MRT 的[矩近似记录](../../replay/origins/ma/conditional/s-8-10.json)采用同一归一化规则，但矩的比值与对数速率的样本均值有区别。

## 图 14

**八天线 ZF 对空间相关的敏感性。** [图](../../replay/origins/ma/plots/spatial.svg) · [表](../../replay/origins/ma/curves/fig14.csv) · [条件投影与积分](../../replay/origins/ma/correlation.py) · [公式修正](../../replay/origins/ma/MATH.md)

- 横轴为 **1–600 轮，步长 1**。$N=8$、$M=5$、$P=1$ W、$A=2$，$\kappa_{\rm dB}=5,10,15$，使用图 13 相同键的 ZF 轨迹和三种核。10 dB 第 600 轮的 Bessel 速率为 **34.9899**。
- 天线协方差为 $8\times8$，用户功率矩阵为 $5\times5$，直接相乘维度不相容。修订的 ZF 条件计算先固定其他用户列，用 $Q$ 表示其正交补的一组标准正交基。$Q^\mathsf{H}S_aQ$ 的维数为 $N-M+1=4$，可在这个空间处理天线相关性。
- 写 $X=(P/M)\lVert Q^\mathsf{H}h_i\rVert^2$，$h_i$ 已按噪声标准差归一化。下式的期望都给定其他用户列。两侧分别来自倒数变量的凸性和对数的凹性。

$$
\log_2\!\left(1+\frac{1}{\mathbb E[1/X]}\right)
\leq \mathbb E[\log_2(1+X)]
\leq \log_2(1+\mathbb E[X]).
$$

[补充记录](../../replay/origins/ma/conditional/s-8-10.json) 的 `ZF` 下 `means` 每行依次为条件下界、积分速率、条件上界对其他列样本平均后的和。主图仍画全部时隙的实际仿真均值，单次样本不受这个区间限制。

## 图 15

**六天线 MRT 对空间相关的敏感性。** [图](../../replay/origins/ma/plots/spatial.svg) · [表](../../replay/origins/ma/curves/fig15.csv) · [轨迹设置](../../replay/origins/ma/plan.py) · [矩近似对照](../../replay/origins/ma/conditional/k-6-30.json)

- 横轴为 **1–600 轮，步长 1**。$N=6$、$M=5$、$P=1$ W、$A=2$，$\kappa_{\rm dB}=5,10,15$ 分别复用图 7 的 `k-6-25`、`k-6-30`、`k-6-35`。10 dB 第 600 轮的 sinc 速率为 **13.6775**。
- 旧程序另有线性 $\kappa=6$、取第 11–15 组的版本，与这里的 dB 扫描不同。想加一个 20 dB 相关性分组时，请留意原 `p-100-30` 只有独立散射轨迹。需要启用相应的相关评分，并在 `axes`、`curves.panel` 和 `plots.correlation` 中保持键名、分组和图例一致。

## 图 16

**六天线 ZF 对空间相关的敏感性。** [图](../../replay/origins/ma/plots/spatial.svg) · [表](../../replay/origins/ma/curves/fig16.csv) · [旧参数复评](../../replay/origins/ma/variant.json) · [条件积分记录](../../replay/origins/ma/conditional/k-6-30.json)

- 横轴为 **1–600 轮，步长 1**。$N=6$、$M=5$、$P=1$ W、$A=2$，$\kappa_{\rm dB}=5,10,15$，键同图 15。ZF 投影的复维数为 2。10 dB 第 600 轮的 Bessel 速率为 **31.6864**。
- 一份旧版本取第 26–50 组、15 dB、间距与窗口参数 1.5，只在时隙循环后计算末次相关散射速率。该条件下第 600 轮，末次 Bessel 比十次平均高约 0.2498。主图在默认 50 组、间距和窗口参数均为 2 的条件下用全部十次。要诊断最后一次与全部平均的差异，查看 `results` 对应键的 `ZF.trace.curves.bessel.last` 与 `mean`，保持其他参数不变。
- 调[积分精度](../../replay/origins/ma/correlation.py)时对照 24、48 阶计算和截断误差。该步骤只改条件核验，无法降低图中十次散射带来的抽样不确定度。

## 图 17

**用户位置观测误差。** [图](../../replay/origins/ma/plots/position.svg) · [表](../../replay/origins/ma/curves/fig17.csv) · [生成观测并重新选位](../../replay/origins/ma/measurement.py) · [扰动分布](../../replay/origins/ma/sensitivity.py)

- 横轴为 **$a=i/50$ m，$i=0,1,\ldots,50$**，即 0 至 1 m，步长 0.02 m，共 51 档。$(N,M)=(6,5),(4,3)$，线性 $\kappa=100$、$P=1$ W、$A=2$，MRT 和 ZF 均画。六天线 $a=1$ m 时的 MRT 为 **17.3623**。
- $a$ 限制每个用户的三个笛卡尔坐标分量，每个分量独立均匀取于 $[-a,a]$，因此三维误差范数可达 $\sqrt3a$。在折叠方向下使用 $X,Z$ 的非负代表，分量对称扰动使其分布等价。随机种子分量为 `[241005912,17,N]`，每个布局的单位扰动方向跨幅度和两种波束共用。每个用户每档只有一份观测误差，十次散射并不提供十份位置误差。
- 慢决策看到带误差的位置，重算方向与增益并重新做逐天线首停。快决策在真实位置与即时信道上评估。零点取 `p-100-30`、`k-4-40` 的逐天线首停解。图 5、8 的联合优化终点有不同预算。固定位置命令后再移动用户的实验单列在 [drift.json](../../replay/origins/ma/drift.json)。
- 改分辨率时联动 `measurement.experiment`、`read_rows`、`regeneration/regenerate.py` 中的 `scan_cases` 分块和刻度。图 17 与图 18 都用 0–50 的索引，两者除数和横轴单位不同。

## 图 18

**阵元执行误差。** [图](../../replay/origins/ma/plots/position.svg) · [表](../../replay/origins/ma/curves/fig18.csv) · [预留与复评](../../replay/origins/ma/sensitivity.py) · [单位和过期波束对照](../../replay/origins/ma/check_units.py)

- 横轴为 **$\delta=i/1000$ 个波长，$i=0,1,\ldots,50$**，即 0 至 0.05，步长 0.001。最大误差对应每轴 **2.5 mm**。$(N,M)=(6,5),(4,3)$，线性 $\kappa=100$、$P=1$ W、$A=2$。每根天线两个坐标分量的误差各均匀分布在 $[-\delta,\delta]$，基础随机数沿用图 17 同一生成器后续的二维抽样。
- 先确定命令位置，叠加执行误差，再更新瞬时波束。所有横坐标包括零点都按 `MAX_JITTER` 即 $\delta_{\max}=0.05$ 预留。边界内缩 0.05，指令间距至少为 $0.5+2\sqrt2\,\delta_{\max}\approx0.641421$。两根天线可各自移动 $\sqrt2\delta_{\max}$，故执行后仍满足半波长间距。联合求解从间距 2 和该指令下限两个确定性阵列出发。
- 六天线 ZF 最大误差下，图中有预留的平均速率为 **33.3677**，50 组均可行。未预留对照约 33.531，有 18 组违反间距或边界。请用 `guarded.antenna` 读主图。修改最大误差时要同时调整 `MAX_JITTER`、实际扰动 `shift`、边界、起点可行性和刻度。保留旧间距却扩大实际扰动会失去保护保证。

## 图 19

**四天线全网格与连续位置。** [图](../../replay/origins/ma/fullgrid/fig19.svg) · [表](../../replay/origins/ma/fullgrid/fig19.csv) · [网格定义与筛选](../../replay/origins/ma/fullgrid/fullgrid_search.py) · [完整复算](../../replay/origins/ma/fullgrid/GUIDE.zh.md)

- 每轴点数 $D=$ **3、4、5、6、7、8、9、10、11、12、13、14、15、16、17、18**。$N=4$、$M=3$、$P=1$ W、线性 $\kappa=100$。方形区域 $[-1.6,1.6]^2$，两端都计入，点间步长为 $3.2/(D-1)$ 个波长。网格允许比半波长更密，所选的四个点仍必须两两至少相隔半波长。
- 每个 $D$ 分别按 MRT、ZF 的统计目标全搜索无序集合。天线按站点编号递增部署，先固定编号再用原 10 次和新 1,000 次散射评分。$D=18$ 有 **319,433,884** 个可行集合，完整网格 MRT 的 `fresh` 为 **16.3838**。
- [逐天线连续对照](../../replay/origins/ma/continuous.py) 从 1.6 起步，[联合连续对照](../../replay/origins/ma/grids.py) 从 0.5 和 1.6 两个起点求解。两者均留在同一个方形窗口，位置随用户布局变化，不随 $D$ 变化。早期 `curves/fig19.csv` 在 $D\ge5$ 只搜索局部位置，读主图请用本节链接的 `fullgrid/fig19.csv`。
- 新增更密的网格时检查 `divisions`、[网格评分](../../replay/origins/ma/fullgrid/fullgrid_rates.py)、[曲线刻度](../../replay/origins/ma/fullgrid/fullgrid_plot.py)和 [C 搜索库](../../replay/strict/validation/two-timescale-ma-20261229/sets/sets.c) 的维数及计数范围。全量求解需 x86-64 AVX2，在 [regeneration](../../replay/origins/ma/regeneration/README.md) 按系统编译本地库。例如已生成 Linux 共享库时，可运行 `python -B regenerate.py --figures 19 --library ./sets_local.so --output grid4`。无库仍能用本页索引做只读核对。

## 图 20

**六天线长方形全网格与连续位置。** [图](../../replay/origins/ma/fullgrid/fig20.svg) · [表](../../replay/origins/ma/fullgrid/fig20.csv) · [统计搜索与并列规则](../../replay/origins/ma/fullgrid/METHOD.md) · [连续多起点补充](../../replay/origins/ma/restart/README.md)

- 每轴点数 $D=$ **3、4、5、6、7、8、9、10、11、12**。$N=6$、$M=5$、$P=1$ W、线性 $\kappa=100$。横向 $[-1.6,1.6]$、纵向 $[-1.6,2.4]$，中心为 $(0,0.4)$。步长分别为 $3.2/(D-1)$ 和 $4/(D-1)$。最小间距和连续起点与图 19 相同。改变窗口还须同步修改 `grids.bounds`、`fullgrid_search.python_model`、十分之一波长整数距离判定 `spacings` 和 [MATLAB 几何](../../replay/origins/ma/fullgrid/grid_fields.m)。
- $D=12$ 有 **5,042,436,754** 个可行集合。完整网格 ZF 的 `fresh` 为 **33.0576**，两起点连续对照为 **32.6470**。连续问题包含这些网格点，但两起点算法只给出局部解。额外预算的多起点结果放在补充实验，未混入此图。
- [主图程序](../../replay/origins/ma/fullgrid/fullgrid_plot.py) 画 `original` 与 `fresh` 两列。前缀 `sorted_prior_` 表示将早期局部解按同一站点排序，`source_` 和 `refined_` 表示逐天线与联合连续对照。`stat` 是选位目标。`fresh_se` 衡量布局均值间的不确定度，`conditional_se` 只衡量固定布局下的快衰落抽样误差，两者不要相加。
- `fullgrid_search.decide` 先对入围位置按冻结的双精度操作数比较精确乘积，再从统计目标损失至多 $10^{-11}$ 的近并列项中按字典序取第一项。`strict` 与 `chosen` 分开保存。全搜索针对离散统计目标，未承诺连续全局最优或有限时隙的速率最优。新散射用每布局种子 `[241005912,2,布局编号]`，从同一 8×7 复随机场截取。仅在 [D=3 排列实验](../../replay/origins/ma/fullgrid/ordering.svg)另试了用十次散射挑选行序的策略，避免把这类额外信息带入慢决策。
