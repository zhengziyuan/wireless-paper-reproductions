# 卫星热点｜图 2–10 的输入参数

**图 10 的两组条件。** 本页登记通用门限 +3 dB、地面因子 0 dB，以及另行计算的共同门限。期刊表 I 的 LoS 栏给出 −3 dB、20 dB，见[三版对照](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/main/fig10/README.md)。本页 CSV 保留原参数和编号。

[418 行设置](settings.csv) · [核对程序](index.py) · [从输入重算](../../replay/origins/hotspot/replicate/README.md) · [版本差异](../../replay/origins/hotspot/HISTORY.md) · [推导](../../replay/origins/hotspot/CHANNELS.md)

先选图号，再按 `panel`、`method` 和 `x` 选行。`table_axis` 是 CSV 中的索引量，分布图按百分位反查横坐标。`source` 与 `table` 是相对 `replay/` 的路径。设置表按曲线或离散设置汇总 2,698 行绘图数据。`table_rows` 是每条设置代表的数表行数。`draws` 指独立的信道抽样次数。`start_recipes` 是每次瞬时求解的初始化流程数或每种统计方案的起点数。`stops` 只填主表另有停止计数的行。失效、停步和门限不满足是不同的事件。

### 公共工作点

| 量 | 复算采用的值 | 参数来源和改动时需要联动的量 |
|---|---|---|
| 馈源与用户 | 4 × 4，间距 0.2 m，高度 550 km，方向图参数 $D=0.5$ m。16 人中 $U$ 位热点、$16-U$ 位受保护 | [存档布局](../../replay/origins/hotspot/instant-inputs.json)的 `layouts[5+U]` 取馈源和保护用户坐标。$D$ 与间距分开。[间距对照](../../replay/origins/hotspot/pitch/README.md)需要重算信道和准入 |
| 热点位置 | 圆心 (8000, 0, −5) m，单人在中心，多人时半径 10 m 等角排列 | [transfer.parameters](../../replay/origins/hotspot/transfer.py) 使用的重建选择。原先部分单独程序的热点更宽。`4a` 和 `4b` 用同一布局才能单独比较莱斯因子 |
| 发射与噪声 | 卫星 100 W，200 MHz，235.3 K，合并线性增益 $10^5$，波长 0.025 m | [channel.wave](../../replay/origins/hotspot/channel.py) 以 $k_BT B$ 归一化，约 $6.49733\times10^{-13}$ W，归一化后分母噪声为 1。早期瞬时程序为 25 W、500 MHz、$10^6$。两种口径的 $P G_R/B$ 相等，不能再额外乘一次接收增益 |
| RIS | 中心 (8400, 0, 0) m，5 × 5 子面，每子面通常 28,000 个阵元 | 理想相干孔径。幅度用 400 m 公共距离，传播相位用实际中心距离。`elements_per_cell` 记录场景的尺寸。`reflected=False` 表示该行未采用反射路径，含未准入行 |
| 信道与门限 | 地面莱斯因子 0 dB。保护要求 $10^{3/10}\simeq1.99526$，线性量 | [瞬时保护](../../replay/origins/hotspot/instant_solver.py)用当前信道，求解时由 `limits` 覆盖早期 25 W 和线性 2 的模块默认值。[统计保护](../../replay/origins/hotspot/shared_model.py)按二阶矩。降低统一门限另设一组 |
| 随机输入 | 1,000 组，三类散射和初相分别用 MT19937 种子 $3309957+100j$，$j=1,2,3,4$ | [channel.scatter 和 link](../../replay/origins/hotspot/channel.py) 先按固定 `TOTAL` 生成两批均匀数，再截取。直接改变 `TOTAL` 会改变第二批随机数的起点。做配对试验时应固定总长度、形状和截取顺序 |

[瞬时入口](../../replay/origins/hotspot/physical_sweep.py)的 `Direct` 关闭反射，`Random` 固定随机相位，两者仍优化有源波束。`Trust` 的相位阶段最多 240 步，再做最多 600 步的有源更新。`AO20` 是最多 100 轮的 `Alternating` 的中间状态。`Joint` 最多 600 步。相位与功率更新的残差判据见 [alternate](../../replay/origins/hotspot/alternating.py)、[joint](../../replay/origins/hotspot/joint.py) 和 [两阶段相位步](../../replay/origins/hotspot/trust_phase.py)。[成表代码](../../replay/origins/hotspot/corrected_rows.py)保留了各方法的预算，不会丢弃首次未通过的状态。

## 图 2

六热点、卫星因子 20 dB。横轴 0–120 步。交替法另做 120 轮，前 100 轮与图 4b 对照。100 轮后有 224/1,000 通过，120 轮后是 410/1,000。另三法取各自 600 步记录的前 121 个值。比较运行开销时不能把各方法的一步当作等价工作。

[图](../../replay/origins/hotspot/figures/fig02.svg) · [逐步均值](../../replay/origins/hotspot/figures/fig02.csv) · [延长记录](../../replay/origins/hotspot/duration.json)

## 图 3

横轴 $U=1,\ldots,6$，卫星因子 20 dB。每种算法每次处理 1,000 条信道，重复三遍并轮换执行顺序。每信道毫秒数按整批摊分。`total` 和 `phase` 取 CPU 时间，`elapsed` 取墙钟时间。120 轮的额外轨迹不计入这里的计时。

[图](../../replay/origins/hotspot/figures/fig03.svg) · [时间记录](../../replay/origins/hotspot/figures/fig03.csv) · [计时范围](../../replay/origins/hotspot/measure.py)

## 图 4

横轴同图 3。两面板分别取卫星因子 10 dB 和 20 dB，线性为 10 和 100。早期文件中还出现线性 15 和 99。数据编号 00–05 与 06–11 一一配对。增加一名热点用户同时减少一名保护用户。

[图](../../replay/origins/hotspot/figures/fig04.svg) · [均值、标准误与停止数](../../replay/origins/hotspot/figures/fig04.csv) · [10 dB 六人](../../replay/origins/hotspot/transferred/case-05.json) · [20 dB 六人](../../replay/origins/hotspot/transferred/case-11.json)

## 图 5

沿用 4b 的六人设置。横轴是**和速率**，纵轴是经验累积分布。每次先求六人速率之和，再对 1,000 个和排序。CSV 用反向查表的方式按 0 到 100 的整数百分位列值，0 取最小样本，其余秩向上取整。

[图](../../replay/origins/hotspot/figures/fig05.svg) · [秩和取值](../../replay/origins/hotspot/figures/fig05.csv)

## 图 6

沿用 4b 的六人设置，横轴为用户 1–6。每人按同一批 1,000 次信道求平均。低于 $10^{-7}$ bit/s/Hz 的样本计入静默频率，同时保留在均值中。

[图](../../replay/origins/hotspot/figures/fig06.svg) · [均值与静默频率](../../replay/origins/hotspot/figures/fig06.csv) · [逐样本表](../../replay/origins/hotspot/transferred/users-11.json)

## 图 7

横轴改为**单人速率**。六人、10 与 20 dB 各有 6,000 个用户值。表格采用与图 5 相同的百分位索引。六位用户共享同一信道设计，估计不确定性时以信道为单位。历史文件名和停步预算的歧义见[证据说明](../../replay/strict/validation/hotspot-instantaneous-20261229/EVIDENCE.md)。

[图](../../replay/origins/hotspot/figures/fig07.svg) · [秩和取值](../../replay/origins/hotspot/figures/fig07.csv) · [10 dB 逐样本表](../../replay/origins/hotspot/transferred/users-05.json)

## 图 8

横轴为卫星莱斯因子。六人取 0、3、…、24 dB，一人取 0、3、…、21 dB。每点按 $10^{d/10}$ 生成。早期程序采用 $2^i$，有缺档和额外点。新版直接生成整组信道。

[图](../../replay/origins/hotspot/figures/fig08.svg) · [逐点数据](../../replay/origins/hotspot/figures/fig08.csv) · [早期因子取值](../../replay/origins/hotspot/channel.py)

## 图 9

六人、12 dB。横轴取每子面 $4000i$ 个阵元，$i=1,\ldots,7$。每子面为 $200\times20i$，阵元间距 1 cm。全阵共有 $100000i$ 个阵元。幅度系数 $0.04i$ 与子面中心要一起改。原来的 20 子面、总计 $600i$ 的扫描另行保留。第七点与图 8a 的 12 dB 输入完全相同，共用记录 16。

[图](../../replay/origins/hotspot/figures/fig09.svg) · [逐点数据](../../replay/origins/hotspot/figures/fig09.csv) · [几何和增益](../../replay/origins/hotspot/transfer.py)

## 图 10

横轴为 $U=1,\ldots,6$，卫星因子取 0、10、20 dB。先检查 18 个设置的保护能力。`requested` 的 +3 dB 只在 20 dB 且 $U=6$ 时能同时服务。`common` 取 0.5 与各设置在 50 W 下的保护下界中最小者，约 0.38726228，仍用 100 W 设计。它是放宽后的对照。不可行处没有速率，保留空值。

每个获准的设置对 NoRIS、TwoStage、AO 分别做 50 次初始化。由 `default_rng([3309957,U,i])` 生成初相与功率份额。起点 0 均分，1 至 $U$ 分别只给一人，其余用对称 Dirichlet 分配。选择矩目标最大的控制，随后固定它，在同一批 1,000 个信道上计算速率。AO 最多更新 200 次相位并复评有源波束。报告停止时同时要求相位与有源残差，并对 AO 要求相对改变量小于 $10^{-4}$。门限通过与每次衰落下都达标的含义不同。

[图](../../replay/origins/hotspot/figures/fig10.svg) · [完整精度表](../../replay/origins/hotspot/precision/fig10.csv) · [起点生成](../../replay/origins/hotspot/optimize.py) · [准入、选择与复评](../../replay/origins/hotspot/shared_study.py) · [场景 13](../../replay/origins/hotspot/CASE13.md) · [分时和中断约束](../../replay/origins/hotspot/RELIABILITY.md)

### 复查与另设实验

从仓库根目录运行 `python -B parameters/hotspot/index.py`，可复核 35 个瞬时设置、6 组计时和 19 个获准统计设计的输入记录。`--output other.csv` 把同一版参数写入新文件。核查不运行优化。要改变参数，请另建实验目录，在 [transfer.py](../../replay/origins/hotspot/transfer.py) 和 [shared_model.py](../../replay/origins/hotspot/shared_model.py) 中同步改模型，再更新[复算流程](../../replay/origins/hotspot/replicate/README.md)中的研究设置、接纳检查与输出标签。原始登记文件保留用于交叉检查。
