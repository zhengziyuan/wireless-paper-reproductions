# 多星多 RIS 协作下行 · 图 2–13 参数索引

[原论文](https://doi.org/10.1109/JSAC.2024.3460068) · [逐点参数表](settings.csv) · [索引程序](index.py) · [论文参数依据](../../replay/origins/coop/SOURCES.md) · [信道和功率推导](../../replay/origins/coop/theory/README.md) · [图集](../../replay/coverage/GALLERY.md)

| 要改变的量 | 图号 | 入口变量 |
|---|---|---|
| 每颗低轨卫星的平均功率上限 | [2](#图-2)、[3](#图-3) | `power`，以 W 传给求解器 |
| 保护站能容许的总干扰 | [4](#图-4)、[5](#图-5) | `limit`，以噪声为 1 |
| 每个用户的可调反射子面数 | [6](#图-6)、[7](#图-7) | `cells`，每块 RIS 固定 5 行 |
| RIS 到用户的莱斯因子 | [8](#图-8)、[9](#图-9)、[10](#图-10) | `ground_db`，dB |
| 卫星数、纬度与阵形 | [11](#图-11)、[12](#图-12) | `single`、`antenna_shape`、`power` |
| 每次调用的实际耗时 | [13](#图-13) | `clock9/timing9.py` 的 `layouts` 和 `measure` |

## 快速定位

在仓库根目录运行以下查询。Python 3.12 标准库即可。无参数时核对原始配置、三套曲线的参数列、计时记录和本目录 CSV。选定图号、工况或方法时打印匹配行。`--dump` 跳过本地 CSV 比对，仍执行公开基准的参数及覆盖检查。若将数据分开放置，可用 `--replay` 指定含 `origins/coop` 的目录。

```sh
python -B parameters/coop/index.py
python -B parameters/coop/index.py --figure 4 --x 0.06 --method AP-AO
python -B parameters/coop/index.py --case M040
python -B parameters/coop/index.py --figure 13 --case T0
python -B parameters/coop/test_index.py
```

- **图 2–12** 每行是一个图号、横坐标、物理配置、方法的组合。共 1,360 行，行号与 [propagation/curves.csv](../../replay/origins/coop/propagation/curves.csv) 对应。`source` 相对于 `replay/origins/coop/`。只需核对输入时可忽略曲线纵坐标。六人的原始结果在曲线表的 `sinr_1` 至 `sinr_6`。
- **图 13** 每个布局和方法各有墙钟、CPU 两行，`x` 是图上实际的毫秒中位数，`group_min_ms` 和 `group_max_ms` 给出线段两端。两行使用同一批调用，`calls` 只能计一次。
- `M000`–`M119` 是三星工况，`S000`–`S095` 是单星工况。`solve_index` 是 [wave_solve.py](../../replay/origins/coop/propagation/wave_solve.py#L86-L101) 的零起点 `--case` 参数，单星编号需加 120。`T0`–`T3` 是图 13 的计时布局，没有对应的 `--case` 序号。
- 同一工况会被多张图引用。例如 [M040](settings.csv#L325) 是图 4 的 0.06、图 6 的 25 个子面及图 11、12 的同档三星对照。图 4、5 的六用户人数由作者确认，`users_basis=confirmed`。其余图沿用这组六用户作重建假设，标为 `extended`。这个字段只说明人数依据。

## 共同的物理条件

**噪声与约束。** [几何参数](../../replay/origins/coop/geometry.py#L8-L38) 给出噪声温度 235.3 K、带宽 100 MHz。每颗卫星有自己的平均发射功率上限。所有卫星、所有用户流共用一个保护站干扰预算。若 $b$ 是表中的 `limit_over_noise`，则

$$
P_N=1.380649\times10^{-23}\cdot235.3\cdot10^8
=3.248667097\times10^{-13}\ {\rm W},\qquad
I_{\max}=bP_N .
$$

例如 $b=0.06$ 时，干扰上限为 $1.9492002582\times10^{-14}$ W，相当于比噪声低约 12.22 dB。论文表 I 的名义噪声为 −94 dBm，这里用温度和带宽计算得约 −94.883 dBm。改动噪声时，若要求保持同一绝对保护功率，须按新噪声重算 `limit`。`per_leo_W` 和 `total_cap_W` 是预算，曲线表中的 `max_power` 是各星实际平均功率的最大值。三星不能自由借用邻星未花掉的预算。`gt` 是实际总干扰除以噪声。

**位置与增益。** [卫星和板面坐标](../../replay/origins/coop/propagation/propagate.py#L35-L46) 采用半径 6,378 km 的球形地球和波长 0.025 m。三星分别在纬度 −2.5°、0°、2.5°，经度 100° E，高度 550 km，各带 $4\times4$ 天线，间距 0.25 m。GEO 在赤道 100° E、高度 36,000 km，莱斯因子 30 dB。保护站在赤道 100° E，与第 3 位用户同址，散射相互独立。保护站只计 LEO 的直达干扰。

六用户按程序次序的（纬度，东经）为 $(-2,102),(-2,100),(0,100),(0,102),(2,102),(2,100)$，单位为度。每人有独立面板，参考角点向东移 0.001°，距离约 111 m，区别于表 I 的名义 100 m。子面间距 1 m。每块 RIS 的形状为 $5\times(M/5)$。`active_RIS=0` 表示直达对照，索引中仍保留它所配对的面板尺寸。

[长链增益](../../replay/origins/coop/geometry.py#L120-L149) 使用线性 LEO 单元增益 100 和用户增益 10。GEO 的 $10^6$ 是与方向图配合的综合量，不能直接当成发射瓦数。末段的[功率增益](../../replay/origins/coop/moments.py#L40-L56) 固定为 $0.02^2\times10=0.004$，直达对照设为 0。修改面板高度或距离时，这个校准值不会自动随距离变化。名义球面上的角点布局未保证机械净空，安装问题见[抬升与方向增益对照](../../replay/origins/coop/elevated/README.md)。

**相位与统计。** 图集的 `propagation` 采用统一的共轭信道列约定、保留符号的两个方向余弦、正向角点、轨道长链一阶阵列相位和 RIS 到用户的逐子面球面相位。保存的复反射指令是物理反射系数的共轭。旧程序用反余弦确定方位时会丢失横向分量的符号，早期重建还存在 GEO 路径相位配合差异。换几何要重新设计指令，详见[相位迁移实验](../../replay/origins/coop/propagation/REPORT.zh.md)。单星内直达与反射场有相干交叉项。不同卫星传独立数据流，有用功率相加。

## 方法、起点和配对

图 2–10 各有八种方法。图 11、12 只比较 AP-AO 和 MR-TTS-TS。图 13 计六种方法。这里的统计性能用解析二阶及四阶矩计算，随机起点用来考察相位搜索，对应同一个信道统计模型。没有把三起点当成三次独立信道测量。

| 标记 | 发射端 | 相位及预算 |
|---|---|---|
| AP-NoRIS、MR-S-NoRIS、MR-TTS-NoRIS | 可调波束、统计均值匹配、瞬时信道匹配的各自直达对照 | 关闭反射，无相位搜索 |
| AP-AO | 交替更新发射波束与各用户相位 | 每个工况试 3 个起点 |
| MR-S-PA、MR-TTS-PA | 用对应匹配方向重分配功率 | 直接使用同一工况的 AP-AO 相位，不单独搜相位 |
| MR-S-TS、MR-TTS-TS | 用本方法直达功率开始，更新相位后刷新功率 | 各自试相同的 3 个起点，再做第二阶段和最终功率分配 |

MR-TTS 需要快变的瞬时信道，功率系数在较慢时标上更新。发射功率和保护约束均按期望核对，单次实现可以超过平均限额。速率没有扣除训练、反馈和控制开销。

1. [起点 0](../../replay/origins/coop/experiment.py#L33-L57) 按每位用户最强直达链路对齐。起点 1、2 分别用 `default_rng([3460068, i])` 产生单位圆均匀初相位，再做[同一末段旋转](../../replay/origins/coop/propagation/wave_solve.py#L51-L83)。相同尺寸重用种子，面板尺寸改变会改变向量维数。优先选通过内部检验的起点，同类取最低 SINR 较高者。
2. [角度子问题](../../replay/origins/coop/angles.py#L10-L39) 用 L-BFGS-B，每个子问题至多 3,000 步，梯度二范数门限 $10^{-6}$。[AP 外层](../../replay/origins/coop/angles.py#L92-L125) 最多 100 轮，最低 SINR 变化量除以上一轮值与 $10^{-8}$ 的较大者，低于 $10^{-5}$ 时停止。[两阶段 MR](../../replay/origins/coop/angles.py#L128-L146) 先用平滑参数 1，刷新一次功率，再从 1 每步减半，执行到 $1/512$ 后重算功率。
3. [固定相位功率检验](../../replay/origins/coop/power.py#L204-L221) 比较功率步上界 $U$ 和可行最低 SINR $L$。`relative_gap` 为 $(U-L)/\max(1,U)$，门限 $2\times10^{-7}$，允许 $10^{-9}$ 的反向浮点偏差。它不能证明全相位最优。最终一次刷新波束后，原相位也可能仍有改进空间。
4. `phase_trials`、`trials_ok`、`winner0` 表示本方法独立搜索的起点总数、通过数与入选起点编号。图 2–12 按配置去重后有 120 个三星、96 个单星输入，1,152 个方法终点、1,656 个相位起点。原始检验有 5 个起点未过，详见[起点审计](../../replay/origins/coop/propagation/audit.json)。`price_rounds` 只计选定相位后额外的价格修正。计时记录没有保存分起点的状态，这些统计列留空。1,152 个终点都通过了最终功率检查。

**逐图链接的版本。** 每图的“主图”与[图集](../../replay/coverage/GALLERY.md)一致。另给[全链逐单元模型](../../replay/origins/coop/spherical/curves.csv)与[联合精修](../../replay/origins/coop/spherical/pool/finish/curves.csv)的对应图。三张曲线表的名义输入、行序和配置编号一致，后者把 AP-AO、两种 TS 换为相应的 Joint 搜索，PA 跟随更新后的 AP 相位。联合精修[另用相容预算档的候选](../../replay/origins/coop/spherical/pool/README.md#两次筛选如何工作)，搜索量高于表中列出的三起点。主图的起点数、角度检验和耗时不能套给它。

## 图 2

[参数](settings.csv#L2-L129) · [主图](../../replay/origins/coop/propagation/figure-02.svg) · [数值](../../replay/origins/coop/propagation/curves.csv#L2-L129) · [全链逐单元](../../replay/origins/coop/spherical/figure-02.svg) · [联合精修](../../replay/origins/coop/spherical/pool/finish/figure-02.svg)

**每星发射功率，0 至 15 dBW，步长 1 dB。** 16 档 × 8 方法。每星功率上限为 $10^{x/10}$ W，端点为 1 W 与约 31.623 W。LEO 与末段莱斯因子同为 20 dB。固定保护比 0.06、每块 25 子面。纵轴是最低线性 SINR。

图 2、3 的因子顺序按原刊图注。早期按图顶点推断的半倍频程网格到 32 W，不能把它的整数索引当 dBW。[旧基线的 10 dB 诊断](../../replay/origins/coop/SOURCES.md#figure-2-direct-control)只作历史比较。6 dBW 的 [M006](settings.csv#L53) 三个 AP 起点都留下了超限记录，固定胜出相位后另做 14 轮价格修正。

## 图 3

[参数](settings.csv#L130-L281) · [主图](../../replay/origins/coop/propagation/figure-03.svg) · [数值](../../replay/origins/coop/propagation/curves.csv#L130-L281) · [全链逐单元](../../replay/origins/coop/spherical/figure-03.svg) · [联合精修](../../replay/origins/coop/spherical/pool/finish/figure-03.svg)

**每星发射功率，0 至 18 dBW，步长 1 dB。** 19 档 × 8 方法。最高每星约 63.096 W。两段莱斯因子同为 0 dB，线性值都是 1。0 dBW 也对应 1 W。固定保护比 0.06、25 子面，纵轴为最低线性 SINR。

与图 2 配对比较时使用共同的 0–15 dBW 段，两段莱斯因子同时变化。每个功率档独立搜索，个别局部解会回落。[保留相邻可行指令](../../replay/origins/coop/propagation/retained-03.svg)另加了求解，不计入本表的起点预算。

## 图 4

[参数](settings.csv#L282-L377) · [主图](../../replay/origins/coop/propagation/figure-04.svg) · [数值](../../replay/origins/coop/propagation/curves.csv#L282-L377) · [全链逐单元](../../replay/origins/coop/spherical/figure-04.svg) · [联合精修](../../replay/origins/coop/spherical/pool/finish/figure-04.svg)

**保护比 0.01 至 0.12，步长 0.01。** 12 档 × 8 方法。每星 50 W、25 子面，LEO 20 dB、末段 10 dB。横轴是归一化总干扰上限，纵轴是最低线性 SINR。M035–M046 按门限从小到大排列。

图 4、5 按作者确认使用六名用户。旧存档的末段因子默认值 1 是线性量，按正文图 4、5 的 10 dB 要设置 `ground_db=10`。0.12 档可按[独立算例](../../replay/origins/coop/theory/README.md)将八个数值拆到逐用户功率与干扰。

## 图 5

[参数](settings.csv#L378-L473) · [主图](../../replay/origins/coop/propagation/figure-05.svg) · [数值](../../replay/origins/coop/propagation/curves.csv#L378-L473) · [全链逐单元](../../replay/origins/coop/spherical/figure-05.svg) · [联合精修](../../replay/origins/coop/spherical/pool/finish/figure-05.svg)

**保护比 0.01 至 0.12，步长 0.01。** 12 档 × 8 方法。每星 50 W、25 子面，LEO 0 dB、末段 10 dB。纵轴为最低线性 SINR，编号 M055–M066。与图 4 的同档比较只改变 LEO 因子。0.06 档 M060 在图 7、11、12 中复用。图 4、5 的[额外相位精修](../../replay/origins/coop/polish-figures/README.md)单列额外搜索成本。

## 图 6

[参数](settings.csv#L474-L545) · [主图](../../replay/origins/coop/propagation/figure-06.svg) · [数值](../../replay/origins/coop/propagation/curves.csv#L474-L545) · [全链逐单元](../../replay/origins/coop/spherical/figure-06.svg) · [联合精修](../../replay/origins/coop/spherical/pool/finish/figure-06.svg)

**每块 RIS 的子面总数为 5、10、15、20、25、30、35、40、45。** 9 档 × 8 方法。5 行固定，列数 1–9。每星 50 W、保护比 0.06，LEO 20 dB、末段 10 dB。纵轴为最低线性 SINR。25 档与图 4 的 M040 相同。

子面间距始终是 1 m，所以改变子面数也会改变孔径。六块板各自使用横轴给出的数量。无 RIS 的三个对照关闭末段，理论上不受子面尺寸影响。

## 图 7

[参数](settings.csv#L546-L617) · [主图](../../replay/origins/coop/propagation/figure-07.svg) · [数值](../../replay/origins/coop/propagation/curves.csv#L546-L617) · [全链逐单元](../../replay/origins/coop/spherical/figure-07.svg) · [联合精修](../../replay/origins/coop/spherical/pool/finish/figure-07.svg)

**每块 RIS 的子面总数为 5、10、15、20、25、30、35、40、45。** 9 档 × 8 方法。5 行固定，列数 1–9。每星 50 W、保护比 0.06，LEO 0 dB、末段 10 dB。纵轴为最低线性 SINR。25 档与图 5 的 M060 相同。比较图 6、7 要同时对齐方法和子面数。子面数增大时球面相位补偿也要按新坐标计算。

## 图 8

[参数](settings.csv#L618-L737) · [主图](../../replay/origins/coop/propagation/figure-08.svg) · [数值](../../replay/origins/coop/propagation/curves.csv#L618-L737) · [全链逐单元](../../replay/origins/coop/spherical/figure-08.svg) · [联合精修](../../replay/origins/coop/spherical/pool/finish/figure-08.svg)

**末段莱斯因子 −12 至 30 dB，步长 3 dB。** 15 档 × 8 方法。LEO 0 dB，每星 50 W、25 子面、保护比 0.06。纵轴为最低线性 SINR。这里扫的是镜面与散射功率之比。总末段功率增益仍为 0.004。该网格包含 9 dB 和 12 dB，未采样 10 dB，不能把相邻点直接当成 M060。

## 图 9

[参数](settings.csv#L738-L857) · [主图](../../replay/origins/coop/propagation/figure-09.svg) · [数值](../../replay/origins/coop/propagation/curves.csv#L738-L857) · [全链逐单元](../../replay/origins/coop/spherical/figure-09.svg) · [联合精修](../../replay/origins/coop/spherical/pool/finish/figure-09.svg)

**末段莱斯因子 −12 至 30 dB，步长 3 dB。** 15 档 × 8 方法。LEO 10 dB，每星 50 W、25 子面、保护比 0.06。纵轴为最低线性 SINR。6 dB 为 M096，9 dB 为 [M097](settings.csv#L797)。M097 的标称几何与图 13 的 T0 相同。图 13 主计时只用一个对齐起点。比较同预算时看[三起点计时](../../replay/origins/coop/clock9/three-starts.svg)。

## 图 10

[参数](settings.csv#L858-L977) · [主图](../../replay/origins/coop/propagation/figure-10.svg) · [数值](../../replay/origins/coop/propagation/curves.csv#L858-L977) · [全链逐单元](../../replay/origins/coop/spherical/figure-10.svg) · [联合精修](../../replay/origins/coop/spherical/pool/finish/figure-10.svg)

**末段莱斯因子 −12 至 30 dB，步长 3 dB。** 15 档 × 8 方法。LEO 20 dB，每星 50 W、25 子面、保护比 0.06。纵轴为最低线性 SINR。0 dB 的横坐标表示镜面与散射等功率。图 8、9、10 共同的对照保持网格和地面链路不变，仅改变 LEO 因子。更改因子时在 `Setup` 传 dB，由 `Channel` 内部换算一次。

## 图 11

[参数](settings.csv#L978-L1217) · [主图](../../replay/origins/coop/propagation/figure-11.svg) · [数值](../../replay/origins/coop/propagation/curves.csv#L978-L1217) · [全链逐单元](../../replay/origins/coop/spherical/figure-11.svg) · [联合精修](../../replay/origins/coop/spherical/pool/finish/figure-11.svg)

**保护比 0.01 至 0.12，步长 0.01，纵轴为最低线性 SINR。** 共 12 档 × 2 个 LEO 因子（0、20 dB）× 5 组阵形及纬度 × 2 方法。每块 25 子面，末段 10 dB。两种方法为 AP-AO 和 MR-TTS-TS。

三星各 $4\times4$、50 W。单星为北纬 1.25° 或 2.5°，每个纬度均列 $6\times8$ 与 $4\times12$ 两种阵形、150 W。发射单元总数固定为 48。论文未唯一指定 48 单元的长宽比，前者沿用重建假设，后者沿用早期尺寸实验固定四行的做法。两种都保留，不能逐点择优拼接。

例如 20 dB、0.11 档同方法的五组编号依次是 M045、S088、S089、S090、S091。[固定候选数量的对照](../../replay/origins/coop/spherical/pool/matched/README.md)和[任意相位的 AP 界](../../replay/origins/coop/spherical/pool/finish/global/interval/README.md)分别回答搜索公平性和理论最优排序。仅比主图两条曲线不能回答后一个问题。

## 图 12

[参数](settings.csv#L1218-L1361) · [主图](../../replay/origins/coop/propagation/figure-12.svg) · [数值](../../replay/origins/coop/propagation/curves.csv#L1218-L1361) · [全链逐单元](../../replay/origins/coop/spherical/figure-12.svg) · [联合精修](../../replay/origins/coop/spherical/pool/finish/figure-12.svg)

**保护比 0.01 至 0.12，步长 0.01，纵轴为频谱效率之和，单位 bit/s/Hz。** 共 12 档 × 2 个 LEO 因子（0、20 dB）× 3 组阵形及纬度 × 2 方法。每块 25 子面，末段 10 dB。只保留三星和北纬 1.25° 的两种单星阵列，均为 48 个发射单元、总上限 150 W。北纬 2.5° 不在本图。

按 `case` 与 `method` 复用图 11 的同一个公平设计，计算 $\sum_{i=1}^6\log_2(1+\gamma_i)$。无需另跑和速率优化。曲线表的 `minimum` 和 `fixed_upper` 仍是最低线性 SINR 及其定相位界，不能作为和速率界。

## 图 13

[参数及实测横坐标](settings.csv#L1362-L1409) · [主图](../../replay/origins/coop/clock9/figure-13.svg) · [数值](../../replay/origins/coop/clock9/clock-summary.csv#L26-L49) · [分组计时](../../replay/origins/coop/clock9/clocks.json) · [计时方法](../../replay/origins/coop/clock9/README.md)

**横轴是每次计算的毫秒数，按对数刻度画。** 纵向列出 AP-NoRIS、AP-AO、MR-S-PA、MR-TTS-PA、MR-S-TS 和 MR-TTS-TS。按原刊第 294 页图注设 LEO 10 dB、末段 **9 dB**，保护比 0.06，共六用户。表 I 默认末段 10 dB 的[旧计时](../../replay/origins/coop/propagation/figure-13.svg)单独保存。两次测量发生在不同时间。

| 面板 | 发射阵列 | 每星预算 | 每块 RIS 子面数 |
|---|---|---:|---:|
| T0 | 三星，各 $4\times4$ | 50 W | 25 |
| T1 | 三星，各 $4\times4$ | 50 W | 15 |
| T2 | 单星，1.25°，$6\times8$ | 150 W | 25 |
| T3 | 单星，1.25°，$4\times12$ | 150 W | 25 |

主图采用 `sphere_one`。含相位搜索的方法只用直达对齐起点。每个布局和方法先预热一次，再测五组，每组墙钟与进程 CPU 均累计至少 0.5 秒。分别用组耗时除以组内调用数，五个平均值取中位数和最小、最大值。区间表示实测范围。表内 `minimum` 是核对计时结果用的预热线性 SINR。`signed_one`、`sphere_three` 与主图交错测量，见[配对表](../../replay/origins/coop/clock9/clock-pairs.csv)。

[被计时的操作](../../replay/origins/coop/propagation/wave_clocks.py#L26-L61)从预建信道开始。AP-AO 已有直达波束，PA 已有 AP 角度，TS 已有各自的直达功率。PA 的时间不含生成 AP 相位的代价。计时不覆盖全链逐单元模型和联合精修。重测时在启动 Python 前把 OpenBLAS、MKL、OpenMP 线程数设为 1。软件版本、硬件与系统负载都会影响绝对耗时。

## 如何修改一档

查询索引不依赖求解环境。以下命令另需[求解依赖](../../replay/requirements-solve.txt)。先用 `--list` 看工况，再用 `--case` 访问一个固定设置。示例 40 对应 M040，208 对应 S088。

```sh
python -B replay/origins/coop/propagation/wave_solve.py --list
python -B replay/origins/coop/propagation/wave_solve.py --case 40
python -B replay/origins/coop/propagation/wave_solve.py --case 208
```

要测试网格外的门限，例如 0.075，可在仓库根目录打开独立 Python 进程，按下面的方式复制配置。原始功率实现曾在 [10 个单星工况](../../replay/origins/coop/guarded/skips.csv) 的中间步骤遇到全零边际。例子选用带[零边际保护](../../replay/origins/coop/guarded/README.md)的功率步，保留基准输入与结果文件。`-1` 只是临时记录编号。

```python
from dataclasses import replace
from pathlib import Path
import sys

coop = Path("replay/origins/coop").resolve()
sys.path[:0] = [str(coop/"propagation"), str(coop/"guarded")]
from wave_solve import codes, solve_one
from price_path import Prices

group, code, original = codes()[40]
assert (group, code) == ("multi", 40)
candidate = replace(original, limit=0.075)
with Prices().installed():
    result = solve_one(candidate, -1, "sphere")

for method, row in result["methods"].items():
    print(method, row["value"], max(row["power"]), row["gt"], row["certified"])
```

打印列依次是方法、最低线性 SINR、最大单星功率（W）、归一化总干扰和功率步验收状态。新配置要重新看预算余量、定相位间隙和各起点记录。比较两档时保持其余参数、起点规则和数值容差一致。

| 改动 | 修改位置 | 需要一起核对 |
|---|---|---|
| 默认值或横轴 | [Setup](../../replay/origins/coop/geometry.py#L14-L38)、[designs](../../replay/origins/coop/updated/clean_model.py#L35-L67) | 扫描循环会覆盖默认值。图 2、3 要同时指定两段因子。`sweep.py` 的旧幂次网格不控制这里的主曲线 |
| 位置、阵形或板间距 | [layout](../../replay/origins/coop/propagation/propagate.py#L35-L46)、[links](../../replay/origins/coop/geometry.py#L100-L149)、[Wide](../../replay/origins/coop/updated/clean_model.py#L24-L32) | 角点和参考链路两处须同步。`single=0` 选择三星。旧表三星行的 `latitude=0` 是选择标记。更改人数还涉及维数、用户顺序、保护站与曲线逐用户列 |
| 增加扫描点或方法 | [banks](../../replay/origins/coop/updated/clean_model.py#L62-L68)、[series](../../replay/origins/coop/propagation/wave_report.py#L62-L69)、[绘图](../../replay/origins/coop/updated/panels.py#L148-L196) | 重新建立物理工况去重、数量断言和横轴标签。试一组新输入时优先用单点调用，避免改变整套基准的编号 |
| 计时布局及预算 | [四种布局](../../replay/origins/coop/updated/clean_timing.py#L13-L16)、[9 dB 覆盖](../../replay/origins/coop/clock9/timing9.py#L24-L26)、[组计时](../../replay/origins/coop/grouped_time.py#L56-L76) | 变动后为全部方案重新计时，明确哪些输入在计时前准备 |

完整基准的[重新求解与核验](../../replay/origins/coop/guarded/README.md#检验与复算命令)另有入口。`index.py` 只静态解析程序常数和公开数据，按字段与组合检查来源。它不会运行上面的求解示例，也不验证新配置的性能。
