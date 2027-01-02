# 在规定的路程内给两层一起调相

[严格比较 4,977 条路线](interval/README.md) · [公式和推导 F1–F6](METHOD.zh.md) · [逐项记录](points.csv) · [局部检查](checks.csv) · [步数表](distances.csv) · [上一版固定相位](../README.md) · [English and commands](#replay)

图 9–11 的主计算沿用原文的自由位移。工程上若滑动层出发后需要按方位依次接入用户再返回起点，给原相位找一条近路，和知道路程限制后再设计相位，是两个不同问题。这里对前者保留[最优调度](../route.py)，对后者加入两层相位更新。**同一轮中，所有用户共用同一对相位。** 这项扩展没有给每个用户单独调相，也不修改原文的运动假设。

## 同样的单元总数，给一份行程

![图 10 的行程扩展，三档总数和三档人数分列比较](visit-10.svg)

一份指从左上角走到对角再返回的距离，每上下左右移动一格计一步。两层的行列尺寸决定具体步数。图中每组三个点从左到右依次表示原相位一份、联合设计一份、联合设计四份。横轴依图下的实际阵面尺寸排列，灰线只连接同一配置。纵轴按同单元总数静止方阵的 SNR 上界归一化。深色虚线为该上界，棕色虚线为静止数值解，二者之间还有未决空间。

| 图 10 对照，72 项 | 超过静止解 | 超过静止上界 | 低于只用第一层 |
|---|---:|---:|---:|
| 主图自由位移 | 59 | 50 | 0 |
| 固定相位，一份 | 16 | 5 | 45 |
| 联合设计，一份 | 54 | 41 | 0 |
| 固定相位，两份 | 49 | 38 | 3 |
| 联合设计，两份 | 58 | 50 | 0 |
| 固定相位，四份 | 59 | 50 | 0 |
| 联合设计，四份 | 60 | 51 | 0 |

一个有代表性的变化发生在 8 人、第一层 $8\times12$、第二层 $6\times8$。总共 144 个单元，静止方阵是 $12\times12$。原相位不限行程时最弱 SNR 为 28.75826，压到 12 步时只剩 11.36974。重新设计相位后，用 12 步可达 **31.47842**，超过静止上界 29.45489。这套相位在不限行程时同样可用。有限次搜索能找到更好的指令，不能说明减少自由度会提高全局最优值。

所有数值均为线性 SNR。计数用 $10^{-6}$ 的绝对容差。上界来自[对静止孔径的半正定松弛](../../certify_static.py)与既有谱界的较小值。[九行汇总](summary.csv)保留三幅图、三档预算。图 10 有 12 项即使按四份联合设计也没有超过静止数值解，另有 9 项虽然超过数值解，还没有超过上界。

## 同一第一层，滑动层的形状与用户数

![图 9 的行程扩展。各格为一份行程的联合解与静止上界之比](visit-09.svg)

图 9 固定第一层的尺寸和人数，画出第二层的所有可动矩形。行列数从 1 开始，右上角空格表示两层完全一样大，没有位移自由度。一份行程内，固定相位有 138/591 项超过同一第一层的静止上界，联合设计有 582/591 项。色阶从不超过上界开始，随后以比值 1.15、1.35、1.60、2 为区间上端，最后为大于 2。这里增加了硬件，不能与图 10 混用。

![图 11 的行程扩展，分别保留两种第一层及三种第二层](visit-11.svg)

图 11 中用户数改变时会重新生成等间隔方位集合。人数增加后的用户集合一般没有包含前一组，因而不要求曲线单调。48 个设置中，一份行程内的联合设计有 45 个超过同一第一层的静止上界。其余三项的第一层为 $1\times64$、用户数为 2，两端方向对该排阵的响应相同，静止解已经达到相干幅度界。

## 完整行程曲线

![按最少所需步数累加达标的图表项](distance.svg)

把原主图相位、第二层透明时的静止相位和三档联合相位放在一起。出发前任选一对，途中不更换。对每一对相位，按实际电磁场与整数步数生成全部性能变化点，再对五条阶梯逐点取最高。用另一种最短路递推逆查每次变化的准确位置。详见[实现](all_lengths.py)与[原始阶梯](lengths/)。

- 三图共有 711 个可移动图表项、705 套不同几何。六套重复几何在图 9 和 11 各保留一次。下文的占比是对图表项的计数，不能用来推断随机到达的概率。
- 若要求达到主图无限行程 SNR 的 95%，294 个图表项能以更短的路程达标。最短路程相对于一份行程的中位数由 1.667 降到 1.500。一份行程能达标的由 110 项增至 302 项。
- 五套指令的最佳无限行程 SNR 在 89 个图表项上高于主图。改用这个更高的分母，一份行程能达到 95% 的有 298 项，两份有 664 项，四份有全部 711 项。
- 四份足以取到整套候选中的最佳值，只有一个例外。图 9 的 $10\times10$ 加 $1\times2$、32 人，四份即 136 步，最弱 SNR 为 13.547407，完整的 13.547620 需要 156 步。阶梯对这五套相位精确，不排除其他连续相位还能改善。

## 联合优化与复核

1. 对每一档行程生成 67 或 70 个候选，包括静止、原自由位移的相位、前一档可行指令、沿几何路线拟合的互补二次相位、相干对齐和独立随机初值。以真实最弱功率筛选，最多取四个进一步平滑优化。之后在硬最小值上做停点重排、切向修正与必要的二阶更新。找不到改善时保留原可行解。
2. 三档共计 2,115 套设计。首次有 2,100 套同时通过定路线残差、固定相位最优调度和小邻域检验。余下 15 套中，14 套的共同权重界还不够紧，另有一套定路线残差未通过。保存[初次输出](states/)、[分组处理](projection.json)和[完整补充](expanded.json)，后两版分别通过 2,114 和 2,115 套。复核使 4 套的实际值提高。最后一套只需细分路线就能验证。
3. [Python 独立复算](review_more.py)与 [MATLAB 复算](check_visits.m)用完整阵面重建功率、角梯度与往返长度。最终 2,103 套沿用普通检查，3 套由相干幅度界保证，9 套共验算 30 个投影组。[MATLAB 记录](native-expanded.json)的分组界最大差低于 $6.0\times10^{-15}$，SNR 最大差低于 $7.2\times10^{-14}$。
4. 定路线价格加权梯度范数不超过 $10^{-5}$，加权松弛不超过 $10^{-6}$。固定相位时对照最佳路线的差不超过 $10^{-8}$。两层相位合计欧氏半径 $10^{-4}$ rad 内，允许改选停点时的改善界不超过 $10^{-6}$。这些阈值均作用于 $K|F|^2/M^2$。价格证据是双精度的局部数值检验，不能推出全局最优。移动模型没有加入真实速度、时延、机械间隙或能耗。

## Replay

All surface phases are common to an entire round trip. The movable layer starts at the upper left, visits the users in increasing azimuth order and returns home. One unit of budget permits travel to the opposite corner and back. This extra constraint is a design experiment. The [main communication results](../../LINKS.md) still use unrestricted displacement.

Use the [repository environment](../../../../RUN.md). Run from this directory, with one thread per numerical library for comparisons to the archived search. For instance, set `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1` and `MKL_NUM_THREADS=1` before starting Python. The following commands check inputs, scheduling on small exhaustive examples, analytic derivatives, final controls, all attainable thresholds in the five-pattern library, and the chart files.

~~~sh
python -B source.py
python -B schedule.py
python -B visit_model.py
python -B visit_products.py --full
python -B visit_charts.py
python -B all_lengths.py 8x12-6x8-8 12
~~~

The last command returns an actual schedule. The label `B1`, `B2` or `B4` identifies the command trained at one, two or four round trips. `main` denotes the primary free-motion command and `static` uses a transparent slider. Each zero-based stop is a row-major index on the grid of **offsets**, not the index of an array element. Start and return at zero are implicit.

To solve from the upstream commands instead of reading saved joint states, choose unused directories. Use `--start 0 --stop 15` on the first command for a short trial. Consecutive multiples of 15 can be run separately in the same new directory. After all 47 blocks, use `python -B rebuild_visits.py fresh --assemble` for the two additional tests. A run with no range does both stages itself.

~~~sh
python -B rebuild_visits.py fresh
python -B visit_products.py --folder fresh --output products
python -B visit_charts.py --tables products --output plots
~~~

For a full rebuild from the physical channel settings, run the [main communication search](../../regenerate/README.md) and [fixed-phase route calculation](../README.md) first. The joint solver begins with those controls and does not read old illustrations or their coordinates. The optional `--check` on the joint solver requires byte identity in the reference environment. Output directories are append-safe at block level, and individual files are never overwritten. Different numerical libraries can change the selected active route at near ties. A change in a check count calls for re-evaluation before comparisons are reused.

In MATLAB, from this directory:

~~~matlab
before = check_visits();
projection = check_visits([], 'projection.json');
final = check_visits([], 'expanded.json');
fresh = check_visits(fullfile('fresh','states'),fullfile('fresh','expanded.json'));
~~~

The native check requires the 47 numbered files. Its fixed counts and patch logic are specific to the published active sets. For new geometries or different search exits, reassess those checks. The last line requires a full fresh solve.

| Files | Interpretation |
|---|---|
| [points.csv](points.csv) | One entry per plotted setting. `locked` keeps the free-motion phases, `before` uses the initial joint search, `joint` includes the later route checks, `unlocked` releases travel for one command. `original_free` and `free_pool` remain separate. |
| [summary.csv](summary.csv) | Counts by figure and distance. In `reaches_95_percent` and `reaches_100_percent` only that budget's joint command is tested against `free_pool`. |
| [checks.csv](checks.csv) | One record per distinct geometry and budget. `screened` counts candidate evaluations including repeated starts. Only `score` converts the normalized objective back to linear SNR. |
| [distances.csv](distances.csv) | Minimal lengths using the main command alone or the complete five-command menu. A value of −1 means the threshold is unreachable. Column `at_1` can exceed `joint_1` if a different command does better on the same length budget. |
| [lengths/](lengths/) | Every change in the main and best-of-five staircases, in linear SNR. Each menu entry stores its first step count, the command and the SNR. Tiny steps may reflect rounding. |
| [states/](states/) and [expanded.json](expanded.json) | Two sets of real phase angles, optimal stop assignments at those phases to tolerance, weights, gradient tests and local bounds. Keep the 15 supplements keyed by geometry and budget. |
