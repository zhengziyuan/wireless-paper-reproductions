# 滑动表面能否超过任意静止相位设计？

[中文推导 G1–G12](DERIVATION.zh.md) · [通信主图](../../../LINKS.md) · [行程约束](../README.md) · [代码与输入](#replay) · [English](#english)

以图 10 中的一种分配为例。第一层 $8\times12$、第二层 $6\times8$。8 名用户共用一组指令。把原来的指令限制在 12 步内，最弱用户 SNR 为 11.36974。允许在出发前同时调节两层相位，同样的 12 步达到 **31.47842**。把全部 144 个单元组成一个静止方阵，允许任意连续相位，其最优值也不超过 **29.45489**。[这条路线](joint.csv)对应 `figure=10, point=75, mode=joint_1`。下文将这种比较扩展到所有有多个可选停点的设置，并把计算舍入误差也计入上下界。

所有 SNR 都是线性数值。图 9 与 11 用**同一个第一层**作为静止对照。图 10 的主要对照让整个静止方阵使用**与两层合计相同的单元数**。这两个问题的上界不可互换。用比给定上界还高 $10^{-6}$ 的门限作严格比较，避免把读数相等和数值舍入计作优势。

![按图号和预算统计可严格分离的结果](separation.svg)

## 哪些情况有严格保证

下表统计[通过严格比较的条目](summary.csv)。每一项都有一条实际可走的路线，能超过给定阵面的任意静止方案。图 10 使用同总数的方阵。

| 预算和设计 | 图 9，共 591 项 | 图 10，共 72 项 | 图 11，共 48 项 |
|---|---:|---:|---:|
| 主图自由位移 | 587 | 50 | 45 |
| 固定相位，一份 | 138 | 5 | 18 |
| 联合设计，一份 | **582** | **41** | **45** |
| 固定相位，两份 | 541 | 38 | 40 |
| 联合设计，两份 | 587 | 50 | 45 |
| 固定相位，四份 | 587 | 50 | 45 |
| 联合设计，四份 | 587 | 51 | 45 |

若图 10 改问原来的第一层加一层是否有益，自由位移中 72 项全部越过相同第一层的上界。一份行程内，固定相位为 20 项，联合设计为 72 项。[同一批相位和路线](same-first.csv)换个静止对照就会回答不同的工程问题。

图中 `Fixed` 保持主图相位，只改路线。`Joint` 在行程约束下重新设计两层相位。二者都要求按用户方位顺序访问，允许复用停点，并回到起点。一份行程等于从左上角到右下角再返回的格数。自由位移保留主图的原解。提高路程预算会扩展可行集，但任一次数值搜索都可能停在不同局部解。

- **超过任意静止相位**要求移动路线的下界大于静止上界加余量。无需假设移动解已经达到最优。
- **本指令不及静止可行解**要求这对相位下即使允许任何合法路线，其上界也低于一个实际静止解减余量。其他相位仍可能改善。
- **全局相等**仅用于响应相同的解析情形。其他未能严格分离的情形保留为未决。

共 711 个图表项，705 套不同的几何与人数设置，26 种主要静止对照。每项检查七次，合计 4,977 条路线比较。图 10 另按相同第一层补做 72 种静止对照，复用同一批路线作 504 次比较。所有静止对照合计 98 种。六个共享设置分别出现在图 9 与 11 中。计数是固定参数表上的条目数，不能解释成面对随机用户时获胜的概率。

## 为什么有些比较仍然未决

[静止表](stationary.csv)同时给出半正定松弛的上下界。这个松弛把所有单位模相位组成的向量，扩展成每行单位范数的矩阵。不同的行能在更大的空间里选择方向，因此松弛的最优值可能高于实际可达的 SNR。把静止上界收紧到松弛的最优值，并不一定能决定胜负。

以开头的 144 单元、8 人设置为例。静止相位已达到至少 26.289346011278，半正定松弛的最优值在 29.454235442606 与 29.454884339006 之间。原主图移动相位不限行程时的最佳路线得分在 28.758256494520 与 28.758256494523 之间。它超过了静止可行值，却低于松弛下界。继续调价无法证明这组相位胜出。换用联合设计的相位，12 步就能以至少 **2.023539307016** 的余量超过静止上界。

98 种静止设置中，松弛上界与松弛最优值的相对差都不超过 $1.12336\times10^{-4}$。但以图 11 的单行阵面和 4 名用户为例，松弛最优值至少为 20.480724649300，而仅用相位时的真正最优值至多为 16.800088620038。利用相位结构有时能显著收紧上界。

[对照表](comparison.csv)的 `above_control` 表示超过确实可用的静止方案，`above_optimum` 表示超过任意静止方案。`open_below_sdp` 统计一类特殊的未决条目。对这些条目，即使重新优化全部用户和阵元价格、重选移动路线，也无法仅靠这类价格界证明这套移动相位有优势。本次所有未决条目都属于这一类。详见[相关矩阵的可行构造](relaxation.py)与[推导 G12](DERIVATION.zh.md)。

## 最少需要移动几步

对每个用户，先标出必定高于静止上界加余量的停点，再以所有可能高于这条线的停点做一次放松。如果两次最短行程相等，就能确定越过这条线的最少步数。[结果表](first-gain.csv)允许出发前从主图相位、透明第二层对照和三档行程的联合相位中选一种。路线中途保持两层指令不变。

| 图 | 主图可达 | 五套任选可达 | 其中可严格缩短行程 |
|---|---:|---:|---:|
| 9 | 587 | 587 | 465 |
| 10 | 50 | 51 | 40 |
| 11 | 45 | 45 | 28 |

最后一列只计原本能达标的条目。图 10 新增的一项是开头的 144 单元、8 人设置。从五套现成指令中任选一套，最快需要 12 步。选一份行程的联合指令 `B1` 时，按用户顺序停在 $0,5,6,11,11,12,13,14$，再返回 0。位置矩形有 3 行、5 列，到最后一个角点共走 6 步，返回再走 6 步。重复的 11 表示两位用户用同一停点。这是 `B1` 在该门限下唯一的最短停点序列。

[最短路计数](travel-counts.csv)中共 683 项可以达标。对每项选定的一套指令，保守和乐观计算得到的最短停点序列数全部相等。其中 171 项只有一个这样的序列。对五套指令合计，467 项还能把判据中的静止上界换成实际未知的静止最优值，最短步数仍然成立。另有 15 项即使用更宽松的门限也不能达标。这些最短步数仅针对这五套指令，其他相位可能更早达到目标。

`possible_from` 用更弱的静止可行下界作对照。如果这一列和非负的 `menu` 相等，便知道了在五套现成指令中，超过**真实静止最优值加余量**的最早步数。`routes_lo`、`routes_hi` 约束已选指令下不同最短停点序列的数量。同一对停点间先走行还是先走列，不另计一种序列。

## 九个全局最优行程问题

![两种有效方向时的完整步数曲线](two-travel.svg)

只剩两个独立方向时，可以把每个移动单元的两个落点连起来。有向边都指向相同的平移，形成不相交的路径。沿每条路径，移动相位在两方向的响应比中恰好抵消。一个角度变量就足以给出全部路径的上界。换段只有有限次，并且每组候选都能逐条路径反解为实际的两层相位。由此可在不读任何现成控制的情况下，穷举所有停点对，得到**对全部连续相位和全部路线**成立的界。

例如第一层 $1\times64$，第二层 $1\times36$，服务 4 名用户。全局静止值约为 16.80009。只用 **2 步** 已可严格超过它。要高于无限行程最优值的 95% 至少需要 **32 步**。若允许与最优值相差不到 $10^{-6}$，至少要 **50 步**。可行停点序列为 $0,25,25,0$，最弱用户的线性 SNR 至少为 35.784272843302，任意相位和路线都不会超过 35.784272843303。

换成第一层 $8\times 8$、第二层 $6\times6$，服务 2 名用户，同样在 2 步便能严格超过静止值。4 步可以高于无限行程最优值的 95%，6 步就能在 $10^{-6}$ 内达到它。这里一份行程为 8 步。实际需要的步数取决于阵面和方向。

[行程表](two-travel.csv)对每一个偶数步给出上下界和一条达到该精度的路线。闭合的整格最短路总是偶数。奇数步预算与前一个偶数等效。单行阵面服务两名用户时，三种滑动层在零步就已达到 40.96。全部九种情形都在一份行程以内达到不限行程的最优值，之后曲线保持不变。见[分段与相位恢复](two_directions.py)。

## 相位量化和用户方位偏差会影响什么

[字长比较](precision.csv)检验两套不同的保证。第一套把每个原始相位按固定规则映射到等间隔相位，保持原来的停点，并重新计算每名用户的 SNR 下界。第二套允许所有单元在给定角度内**任意**偏移，连最不利组合都必须保住优势。两套都继续与连续相位静止上界比较。

一份行程内保持联合设计的停点不变，给两层相位同时量化。[直接复评结果](precision.csv)如下。各列仍按原来的严格判据计数。

| 指令 | 图 9 | 图 10 | 图 11 |
|---|---:|---:|---:|
| 连续相位 | 582 | 41 | 45 |
| 2 位 | 91 | 1 | 20 |
| 3 位 | 451 | 6 | 41 |
| 4 位 | 541 | 20 | 45 |

以 144 单元、8 人、12 步为例，联合指令 `B1` 不量化时，每个阵元允许独立发生至多 0.012731115 弧度的相位误差，仍保证严格超过所有连续相位静止方阵。8 位就近舍入满足这个充分条件。直接复评本次 4 位方案，得到的 SNR 下界为 29.281076130641，低于 29.454884339006。这一比较还无法判断它能否超过真正的静止最优值。

`word_b` 是采用 $b$ 位相位后有严格优势的条目数。`retained_b` 只数其中原连续指令已经有严格优势的条目。`uniform_b` 是允许每个单元独立偏移至 $\pi/2^b$ 弧度后，仍由解析不等式保证优势的条目数。`sufficient_bits_all` 给出这一行全部已证优势都能保住的一个充分字长。这里没有做额外量化搜索，也没有引入相位漂移、互耦和损耗的实测分布。

再固定极角和硬件相位，允许每名用户的方位各自偏移。每个保证同时考虑了移动端可能损失和静止端重新优化后可能增加的最坏情况。[精度表](precision.csv)末三列分别采用 $0.01^\circ$、$0.1^\circ$、$1^\circ$ 的方位误差半径。以 $0.1^\circ$ 为例，一份行程下联合设计在图 9、10、11 中分别有 528、12、35 项仍保证严格胜出。详见[推导 G11](DERIVATION.zh.md)。

## 数据入口

| 文件 | 内容 |
|---|---|
| [stationary.csv](stationary.csv) | `weighted_lo/hi` 是给定权重的谱值区间。`static_lo/hi` 分别是静止可行下界与全局上界。`sdp_lo/hi` 针对去掉秩一约束的松弛。 |
| [free.csv](free.csv)、[locked.csv](locked.csv)、[joint.csv](joint.csv) | 实际停点、步数、路线得分区间、同一相位下所有路线的上界、静止区间、严格分离余量、相位和方位安全半径、有限字下界。 |
| [same-first.csv](same-first.csv)、[comparison.csv](comparison.csv) | 另按图 10 相同第一层比较，后表汇总两种对照和其余两幅图。 |
| [summary.csv](summary.csv)、[precision.csv](precision.csv) | 按图号和方法计数，余量和有限字结果另列。 |
| [first-gain.csv](first-gain.csv)、[travel-counts.csv](travel-counts.csv) | 主图和五套相位达到严格分离的最少步数，$-1$ 表示不能达到。 |
| [two-directions.csv](two-directions.csv)、[two-travel.csv](two-travel.csv) | 九种有效方向数不超过二的阵面，全局最优值与逐步行程。 |

`stops` 是按用户顺序排列的停点编号，从 0 开始。每个编号是**可行位移矩形**中的行优先位置。出发和返回的左上角 0 隐含在序列外。`safe_nrad` 与 `azimuth_nrad` 分别是相位误差和用户方位误差的充分安全半径，以 $10^{-9}$ 弧度为单位向下取整。两者不能同时用满。空单元表示该保证不适用。`margin_floor` 和 `route_lo` 都已向下取整，`best_route_hi` 和 `static_hi` 向上取整。负余量不能解释为已经证明的损失。

## Replay

Run these commands from this directory with standard CPython 3.12. No numerical wheel, compiler, network connection or previous graphics are required. Keep the relative paths to the other studies. This study uses the shared [integer arithmetic](../../../../coop/spherical/pool/finish/global/interval/dyadic.py) and its own [physical geometry and prices](static_bound.py).

~~~sh
python -B test_certificates.py
python -B prove.py --pilot
python -B prove.py
~~~

The first command checks thirteen small examples. The second covers eleven distinct mobile geometries. A scalar MATLAB phase in one record is a flat pair. The tests cover that representation and the pilot checks the actual record. The third regenerates all certificates, checks the supplied numeric controls against the main and travel tables and compares the outputs byte for byte. To create a separate set of certificates without opening **any** CSV or SVG, choose a new output directory.

~~~sh
python -B prove.py --independent --write clean-evidence
python -B two_directions.py --write clean-two
~~~

The first command uses the [phase and route records](../../cases/), [joint commands](../states/), [15 replacements](../expanded.json), [stationary phases](../first.json), the three extra 12 by 12 sets of phases in [fixed state files](../../../independent/states/), and [positive prices](../../../diagonal-prices.json). These are verification inputs. To design new controls, start from [the underlying search](../README.md) and the [main communication solver](../../../regenerate/README.md). The second command is a stand-alone global optimization over nine geometries. It uses no state records or prices.

## English

The stationary upper bound controls every unit-modulus vector on the specified stationary array. Figure 10 gives that array the **combined** cell count. Figures 9 and 11 keep the first layer. Every certified gain is witnessed by one ordered, feasible schedule sharing its phases across users. A weaker command is below a feasible stationary design even after all its schedules are considered. A different command can still improve.

An additional table holds Figure 10 against its first layer alone. The stationary semidefinite relaxation is enclosed separately. Its feasible correlation matrices need not be physical phase designs.

The verifier decodes decimal inputs exactly, maps rounded complex commands onto a rational unit circle and evaluates Schur complements with outward rounding. With one trip, joint design proves 582/591 gains in Figure 9, 41/72 in Figure 10 against the equal-total square, and 45/48 in Figure 11. The three budget levels allow one, two or four corner-to-corner round trips. Travel counts are grid steps with no time or energy model. For all 4,977 main route checks, the retained schedules are within $3\times10^{-12}$ in linear SNR of the best schedules for their own commands.

For the nine cases with at most two distinct steering rows the translation graph reduces the joint problem to finitely many exact branch choices. Reconstructing the phases gives matching feasible and upper values at every budget. Those global conclusions do not extend to arbitrary numbers of directions.
