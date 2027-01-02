# 多星协作图 4、5 的相位精修对照

[图 4 数据](figure-04.csv) · [图 5 数据](figure-05.csv) · [推导与停止条件](../polish/README.md) · [逐条可行解](../polish/records/) · [English](#english)

两张图都固定同一档位的信道、传播约定和功率限制。横轴是受保护站允许的平均干扰与噪声之比。三颗卫星每颗平均功率上限 50 W，六名用户各有 25 个可控相位，末段采用球面传播相位和 10 dB 莱斯因子。指标为六人最小 SINR 的线性值。这里的“原解”取自[校正几何后的主实验](../propagation/curves.csv)，追加搜索单列展示。

## 图 4，低轨链路莱斯因子 20 dB

![图 4 的两种匹配策略在 0.05 和 0.08 的排序发生变化。精修后从 0.05 开始，MR-S 在各采样档略高。](figure-04.svg)

A 图画的是 MR-S 减去 MR-TTS 的差，便于分辨 B 图中几乎相叠的曲线。精修前，差值在 0.05 至 0.06、0.07 至 0.08 和 0.08 至 0.09 三段各变号一次。精修后只在 0.04 至 0.05 之间变号。阴影标出同一限额下前后次序改变的两档。连线用于辨认趋势，不能据此给出两个采样点之间的精确交点。

| 限额 | MR-S 原解 → 精修 | MR-TTS 原解 → 精修 | 两者差值变化 |
|---|---|---|---|
| 0.05 | 4.77057 → 4.97162 | 4.77442 → 4.96957 | −0.003855 → +0.002054 |
| 0.08 | 6.87588 → 7.33516 | 6.89219 → 7.30147 | −0.016309 → +0.033688 |

MR-S 沿均值信道发射，MR-TTS 随瞬时信道匹配。两者的可用信息和波束限制均有差异。按十二档的相对变化取中位数，分别提高 5.425% 和 5.261%。这组确定性扫描不能推出两种策略在别的场景下有固定的先后顺序。

## 图 5，低轨链路莱斯因子 0 dB

![图 5 中，MR-TTS 的最弱用户 SINR 始终高于 MR-S 和 AP。沿用图 4 的两档阴影便于配对阅读。](figure-05.svg)

相同两档阴影下的差值都保持为负。MR-TTS 在三种方法中一直领先，MR-S 与 MR-TTS 的中位涨幅为 0.0270% 与 0.0477%。两页纵轴量程不同，C 图中 AP 独立定标，应按刻度比较。

## 哪些改进需要换起点

B 图空心圈为原解，实心点为扩展搜索的最佳可行解。C 图在各自原解上计算百分比，柱高表示全部候选起点中选优，蓝线表示只精修本档原解。若沿用更紧限额下的相位在本档重解功率后胜出，就另加这个起点。两种 MR 还允许从本档原 AP 相位启动，三种方法的搜索成本不同。

AP 是自适应预编码。24 项中仅以下三项总增益超过 $10^{-6}$，三者最佳路径都从 0.03 这一档保留下来的相位启动。图中右侧末列是最终值减去沿用该相位、按本档重解功率时的值。

| 图号和限额 | 本档原解 | 沿用相位重分功率 | 再精修 |
|---|---:|---:|---:|
| 4，0.04 | 4.5472824 | 4.5937112 | 4.5937137 |
| 5，0.04 | 2.1622699 | 2.1704451 | 2.1704785 |
| 5，0.05 | 2.4772671 | 2.4851621 | 2.4852836 |

所有图均使用[统一预算下的原始选优结果](../polish/results.csv)，包括回溯耗尽的可行点。图 4 有 24/36 项过角度门槛，图 5 为 36/36。另做的 AP 逐块牛顿检查和 MR 等分备选不替换曲线。搜索只给出可实现的方案和固定相位下的功率界，不能保证相位与发射参数联合全局最优。

## 重画和核查

在本目录运行，Python 3.12 标准库即可。输出目录应为新路径。

```sh
python -B check.py
python -B draw.py --out new-figures
python -B check.py --folder new-figures
```

[绘图程序](draw.py)只读 `../polish/results.csv`。独立[核查程序](check.py)从主实验和相邻档的逐用户表、精修路径的完整端点重新计算画图用值。它读取 SVG 中印出的轴刻度，反推每条折线、点和柱的坐标，同时核对图例、差值、排序和中位数。负对照只修改内存中的副本，分别错移折点、调换颜色、改变柱高、改写中位数和表格差值。详见[检查记录](audit.json)。

## English

The [Figure 4](figure-04.svg) and [Figure 5](figure-05.svg) supplements compare the original spherical-link solutions with additional phase search at the same budgets. Panel A shows the signed difference MR-S minus MR-TTS. The order at 0.05 and 0.08 reverses in Figure 4. Only one sign change between sampled limits remains, between 0.04 and 0.05. No continuous crossing location was solved. In Figure 5 the instantaneous matched policy leads at every limit.

Panel B shows realized minimum SINR in linear units. Panel C compares additional search at the original start with the larger pool of eligible starts. Both gains use the same original denominator within each case. Adaptive precoding gains above 0.000001 all involved a phase retained from the 0.03 limit. The last AP column isolates the additional gain after reoptimizing transmission for that retained phase.

The charts include all feasible winners, including the twelve that exhausted backtracking in Figure 4. Separate Newton diagnostics do not replace those results. Use the commands above to verify the images against their underlying six-user states or rebuild both pairs of files.
