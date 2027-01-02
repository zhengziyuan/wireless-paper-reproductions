# 滑动阵面感知｜图 2–16 的输入、停点与对照

[449 行参数](settings.csv) · [核对脚本](index.py) · [图和表](../../replay/origins/mis/ECHO.md) · [回波模型](../../replay/origins/mis/ECHO_MODEL.md) · [从头复算](../../replay/origins/mis/regenerate/README.md)

**找设置。** 选 `figure` 和从零开始的 `point`。同一点可能有两档系数和多种入射方向，先看 `variant=main`。再用 `case` 对应[几何表](../../replay/strict/validation/mis-sensing-closed-20261229/settings.json)中的 `points` 下标。189 个图号与点号组合共用 92 个设置。展开求解分支后有 449 行，指向 725 条原始表行。图 4 的同一组相位在两档系数下各算一次 SINR，参数索引只计一次。`table` 和 `schedule_detail` 相对 `replay/` 定位。

### 目标、噪声和停点

波长 0.025 m，间距 $\lambda/3$。两层均为正方形，边长分别为 $m,n$ 个单元。取 $d=m-n$，允许 $(d+1)^2$ 个整格停点，行优先编号从零开始。`azimuth_deg` 和 `polar_deg` 是角度列表，极角从阵面法线量起。先固定极角遍历方位角，再换下一极角。方向余弦为 $(\cos\phi\sin\theta,\sin\phi\sin\theta)$，分别乘行、列坐标。

令 $F_{ks}$ 为停点 $s$ 对目标 $k$ 的单程复响应，$P=10^{(P_{\mathrm{dBm}}-30)/10}$ 为瓦数。相同相位下的双程回波、干扰和选择规则为

$$
\eta=gP,\qquad
\gamma_{ks}=\frac{\eta |F_{ks}|^4}{1+\eta\sum_{i\ne k}|F_{is}|^4},\qquad
t=\min_k\max_s\gamma_{ks}.
$$

$t$ 用于允许不同目标共用停点的自由调度。固定两层相位后，每个目标可单独选择自己的最优停点，因为其选择不改变其他目标的候选值。几何方案另按方向余弦乘 $d$、逐坐标四舍五入并取对应格。两层反号二次相位的曲率含 $1/d$，等尺寸时应直接求唯一停点下的相位。

| `scale` | $g$，每瓦 | 依据 |
|---|---:|---|
| `single_PRI` 或 `declared` | $10^{-7.388}$ | 把 −73.88 dB 暂按单个脉冲重复间隔解释 |
| `archive` 或 `archived` | $4.096\times10^{-6}$ | [宽角程序](../../replay/origins/mis/source-facts.json)的 $(0.04\times0.0016)^2/0.001$ |

两套标度各算一次。干扰也随功率增长，在非零干扰下 $\gamma_{ks}$ 趋于有用回波和干扰回波之比。把整条曲线竖移约 20 dB 会漏掉这种饱和。两种假设仍待原接收参数确认。

### 如何理解种子和工作量

- [相位初值](../../replay/origins/mis/ensemble.py)沿用状态 241219071、乘子 16807、模数 2147483647。每次先为 $K(d+1)^2$ 个位置变量保留随机数，再取两层相位。`trial_base` 说明起点编号从 0 或 1 开始。
- 图 3、5、6 的 6,000 个起点使用相同的前 30 轮，内层最多 8 步。图 3 接着做[全起点细化](../../replay/origins/mis/allstarts/README.md)。早期代码里有固定种子的循环入口，无法证明当年的独立试验数。
- 图 7–16 的[基础扫描](../../replay/origins/mis/sense_grid.py)每点先评 6,000 套相位。Python 取前三名加解析初值，等尺寸改用固定阵面初值。`scan_outer_cap` 和 `scan_inner_cap` 分别是数值设计前段的 20 和 100，后续精修上限为 600 步。另保留 MATLAB 解、跨功率传递和曲率修正。[最终候选](../../replay/origins/mis/power-summary.csv)可用 `case` 匹配其 `index` 列。`numerical_source` 指数值候选的起始来源，几何主线本身无需随机起点。
- 图 15、16 的新滑动设计采用[停点分配](../../replay/origins/mis/illumination/offset_search.py)。图 15 为第 0 组，图 16 按目标数分第 1–6 组。每组用 `default_rng(7331+group)`。每个互异停点分配的对称代表先试二次初值和三套随机相位，做 18 步对齐、48 轮筛选，再精修和重选停点。`route_classes` 是对称代表数。允许共用停点的情况另做[上界检查](../../replay/origins/mis/illumination/ceiling/README.md)。

## 图 2

方位角 $0,45,90$ 度，极角 $30,50,70$ 度，共九个目标。两层边长 20 和 16，25 个停点，30 dBm。图 2–6 共用这套设置。这里固定二次相位和几何停点。另见[只调一个公共相位的对照](../../replay/origins/mis/sensing-theory/README.md)。

## 图 3

两档系数分别延长所有起点，最多 900 步，未通过检查的再给最多 80 步曲率修正。按最弱目标的实际 SINR 选解，第 2993 和 237 号分别胜出。此处按零起编号。存档系数下最后的第一名在初筛只排第 317。更换求解路径后，同一几何还可以提高，见图 13 的 `point=7`。

## 图 4

用从 1 起算的第 851 组启动，固定九个停点和各自有用回波下限。角域为 $[0,90]\times[30,70]$ 度。对每个目标排除两坐标差同时不超过 $22.5$ 和 $10$ 度的矩形，另检查其余八个方向。旁瓣比值分母保留单 PRI 单位下的 $10^{-12}$。从 $60\times60$ 网格起步，复查 $121\times121$ 网格并在连续角域细分。比值与 SINR 分开验收，见[扇区计算步骤](../../replay/origins/mis/regenerate/SECTOR.md)。

## 图 5

初筛最强轨迹为 3071 号和 3777 号，各与同预算总体均值比较。`outer` 为 1 至 30，每档各有 30 条个例和 30 条均值。实际最弱 SINR、历史最佳和辅助变量分列。

## 图 6

沿用图 5 的起点和步数。检查公共目标超过各方向达成值的正部。按原量纲重算时，先在线性单位下计算差值与均值，再取对数。见[逐轮对照](../../replay/origins/mis/figures/echo-06-replayed.csv)。

## 图 7

取 $m=10$，$n=6,7,8,9$。方位角和极角分别取扇区两端，构成四目标。功率 15–30 dBm，步长 3 dB。每档 24 个数值优化点。

## 图 8

设置与图 7 配对。实线固定二次相位和几何停点。`used_slots` 从[逐停点表](../../replay/origins/mis/geometry-fields/settings.csv)的 `geo_slots0` 去重后计数。原混合表中的 `used` 对应优化解。图 8、10、14 共 136 行中有 46 行两者不同，另有保持相位只重选停点的中间对照。

## 图 9

四目标，30 dBm，$m=10,\ldots,14$。每个 $m$ 考虑 $n=m-d$，$d=1,2,3,4$。沿同一条曲线增大孔径时，可选停点数保持不变。

## 图 10

与图 9 共用 20 个设置。主线改为解析相位和几何取整，停点使用数与优化解分别记录。

## 图 11

四目标，30 dBm，$m=10,\ldots,15$，$n=8,9,10$。两档各求解 18 个数值点。$m=n=10$ 时保留单停点的数值结果。

## 图 12

四目标，30 dBm，$m=7,\ldots,12$，$n=5,6,7$。每档同样有 18 个优化点。早期目录的 17/18 是闭式对照的定义域，缺的一项为 $m=n=7$。主图在该点仍有数值解。

## 图 13

固定 $m=20$ 和 30 dBm，方位角数从 2 到 7。第二层边长与极角数依次为 $(17,2),(16,2),(15,2),(16,3)$。各角区间等距且含端点，目标数为两个角度个数之积。主线用数值解。

## 图 14

图 13 同样的 24 个组合，主线改用解析相位和几何停点。若多个目标取到同一格，`used_slots` 会小于目标数。

## 图 15

$10\times10$ 第一层配 $8\times8$ 第二层，对照可逐次改写的 $10\times10$ 电子板。四目标，15–30 dBm，每 3 dB 一点。电子相位为一比特、二比特或连续。`earlier` 保留原程序入射和原求解预算。`main` 按发射机 $(-10,0,0)$ m 展开两段距离，行向入射斜率为 $-2\pi/3$。`incidence-control` 使用相同的新预算，分别取程序的正号和法向。详见[相位符号与离散控制](../../replay/origins/mis/illumination/DERIVATION.zh.md)。

## 图 16

同图 15 的硬件，固定 30 dBm 和极角 50 度。方位角数从 1 到 6，单目标时取 45 度。用[24 项硬件比较](../../replay/origins/mis/illumination/ceiling/comparison/README.md)读两张图的胜负。每组目标和功率只计路径入射下的两档系数。独立验算保留可实现值与上界的区别。

### Check locally

Run `python -B parameters/sensing/index.py` at the repository root. The script reconstructs every grid, compares the two echo normalizations, checks trial numbering, counts the geometry-selected slots and validates the rows used by each illumination branch. Add `--output new.csv` to write a new file. Use the numerical entry points in [the replay guide](../../replay/origins/mis/regenerate/README.md) and [the incident-wave study](../../replay/origins/mis/illumination/README.md) to run the solvers.
