# 匹配波束的全相位与全功率上界

[360 次精修与接续](continuation/README.md) · [96 组配对](refined.csv) · [120 项补充求解](signs.csv) · [全域价格推导](DERIVATION.zh.md) · [符号起点与收紧推导](REFINED.zh.md) · [复算](#从源码复算) · [English](#english)

**在逐单元距离模型内，以六人最低 SINR 为目标，96 组 MR-TTS 架构比较全部能分出高低。** 三星胜 60 组，单星胜 36 组。每组中，胜者有可行的功率和相位指令。败者即使重新选择全部连续反射角和非负匹配流功率，其数值上界仍低于胜者的可行值。这里给出的是双精度核验的优化界，未采用区间算术。

![三个卫星与单个卫星的最低 SINR 比值和全域区间](architecture-bounds.svg)

四个分面使用不同线性纵轴。点与线表示保留已有设计和新增候选后的可行比值，竖线给出双方各自取最优后的比值区间。这里的区间衡量尚未排除的优化余量，没有抽样置信度含义。

| 单星纬度与阵列 | 低轨因子 0 dB | 低轨因子 20 dB |
| --- | --- | --- |
| 1.25°，$6\times8$ | 三星胜 | 三星胜 |
| 1.25°，$4\times12$ | 三星胜 | 三星胜 |
| 2.5°，$6\times8$ | 单星胜 | 单星胜 |
| 2.5°，$4\times12$ | 单星胜 | 三星胜 |

每格包含全部 12 档保护门限。最接近打平的三星胜例为 M035 / S051，比值下界仍高于 1.1028。最接近打平的单星胜例为 M035 / S050，比值上界小于 0.9688。同一三星控制可与四个单星设计分别比较。96 组不代表 96 份独立随机样本。改变单星纬度也改变传播条件，胜负不能仅归因于卫星数量。

### 两档容易混淆的比值

沿用图 11 的配置，低轨因子 20 dB，单星纬度 1.25°、阵列 $6\times8$。以三星最优最低 SINR 除以单星最优最低 SINR。下表最后一列将区间向外显示到四位小数。每个比值均在线性域计算。

| 保护门限与配对 | 仅新增起点 | 等候选预算合并 | 双方最优比值区间 |
| --- | ---: | ---: | ---: |
| 0.11，M045 / S088 | 19.58944 | 19.66357 | [19.6166, 19.8992] |
| 0.12，M046 / S092 | 19.65717 | 19.68274 | [19.6343, 19.9978] |

M045 / S088 在[最初三个起点](../../matched/finish/comparisons.csv)下的比值约 39.53。扩充搜索后，单星解显著改善。新增的模型内全域界排除了 39.53 作为这对设计的最优值之比。M046 / S092 的当前可行比值略高，两个最优比值区间仍然重叠，无法认定哪一档的最优倍数更大。任取一对较弱的局部解所得比值也可能落在双方最优比值区间之外。

## 新起点改变了哪些结果

![两种单星阵列的 24 项共同预算对照和最低 SINR 增幅](sign-gains.svg)

单星的 96 项里，21 项相对[原等候选预算解](../../matched/finish/README.md)提高超过 0.001%，实际范围约 0.44%–12.58%，其中 20 项超过 1%，全部出现在上图的 0 dB、2.5° 分组。三星对应的 24 个独立设置也按相同的新增规则重算。仅采用新起点，三星有些解会下降，最大下降约 0.95%，没有超过 0.001% 的提高。旧解一律保留备选。新增搜索属于本复现实验。新旧局部解之间的差异不能作为作者原程序有误的证据。

**最大改进来自 S007。** 单星 $4\times12$ 阵列、保护门限 0.02。最低 SINR 从 2.71045 升至 3.05149，总频谱效率从 11.34958 升到 12.11072 bit/s/Hz。只把第 3 人的反射指令换到新值并重新分配全体功率，也能达到 3.05149。第 3 人的直达和反射均值由相长变为相消。它需要更多功率，但每瓦对保护站的泄漏明显减少。其他五人的归一化干扰合计却上升。见[逐项替换对照](third.csv)和[物理解释](REFINED.zh.md)。

**这 21 项有一个共同特征。** 在全部 96 项中，第 3 人交叉项由正变负的集合恰好就是上述 21 项。固定旧共享候选解中其他五人的相位，仅替换第 3 人的相位并重定全体功率，可取得联合优化增量的 99.9764%–99.9993%。具体分母为 `third.csv` 中的 `signed - original`，分子为 `third_only - original`。21 项的第 3 条流对保护站的总干扰都下降，对其余五人的归一化干扰合计都上升，六人总频谱效率相对于等候选预算解都上升。这项事后诊断没有使用第 3 人去引导起点筛选。用户编号依赖部署，不能据此给任意场景指定固定的人选。

**原先相对间隙最大的 S011 也有改进。** 可行值从 3.62395 升至 4.07854，数值上界从 4.19396 降至 4.08511。相对间隙 $100(U/L-1)$ 从 15.73% 降到约 0.161%。收紧后 96 项单星间隙的中位数为 0.1961%，最大间隙小于 0.851%。三星 M046 扩大价格分区后，上界从 9.818814 降至 9.777966。此段上界数字均向上取末位。

## 先分清三种预算

1. [此前的共享候选](../README.md)允许三星一侧额外提供统计匹配相位指令。在这里涉及的网格上，三星两轮分别有 96、132 个候选槽，单星有 60、84 个。见[预算来源](../../matched/README.md)。
2. [此前的等候选预算](../../matched/finish/README.md)在两边各提供 60、84 个槽，经过同样的末轮角度核查。两套旧解都完整保留。
3. [新增搜索](sign_search.py)让每人选择相对于直达场的正、负方向，枚举 $2^6$ 种组合，精修前三。24 个三星和 96 个单星设置从相同数量的符号组合开始。三星功率步使用线性规划价格，单星功率步直接解两个六阶正矩阵。相同的起点数和角度步数上限不代表相同的计算时间。

[refined.csv](refined.csv) 用同一行并列以下比值，均为三星除以单星。留功率余量时统一把平方系数乘 $0.9999999$ 后重新计算。

| 字段 | 两侧各采用哪些可行解 |
| --- | --- |
| `original_nominal`、`original_reserved` | 旧的不同候选数方案，分别为留余量前后 |
| `matched_reserved` | 旧的等候选预算方案，留余量后 |
| `single_only` | 只给单星增加起点并保留其旧解。三星仍用旧等候选预算解。这一列单独展示不等预算的影响 |
| `signs_only` | 两侧都只用本次新增搜索，均从 64 个符号组合开始 |
| `matched_augmented` | 两侧都在旧等候选预算和新增搜索之间取好者 |
| `nominal_ratio` | 对每边保留所有已核查的可行值中最好者，供绘制点与连线。与上一列最大差小于 $6\times10^{-12}$ |
| `ratio_low`、`ratio_high` | 以可行下界 $L$ 和全域上界 $U$ 计算 $[L_{3}/U_{1},U_{3}/L_{1}]$ |

[配对核查](compare.py)对六列已留功率余量的可行比值分别验证。即使只扩充单星起点，96 对的胜负也与全域区间一致。按低轨因子、架构与单星部署分成 10 组，逐组检查 12 档保护门限之间的 11 处变化。在 110 处比较中，新增搜索、等候选合并、最终可行下界及收紧后的上界都没有超过 $10^{-9}$ 的回落。这是实际序列的检查。理论上最优值会随可行集扩大而不降，算法求到的局部解与数值上界本身没有这个保证。

对同一架构的各次比较保持几何与物理参数不变，新增求解阶段不读取原图或旧控制。核验时才把新结果和两个旧解库放在一起。表中每个三星控制可复用于四个单星比较，实际计算了 24 个三星设计。

补充搜索的三星和单星分别调用 6,316 和 33,080 次固定相位求值，包含初筛、目标与梯度、数值差分和最终回代。360 次精修中，100 次按预算停止，另有 2 次非成功退出。保留最好可行试探点和全部退出码。仅新增候选 S094 的梯度无穷范数略高于此前 $5\times10^{-8}$ 的参照值，约 $6.21\times10^{-8}$，可行值与原控制差异小于 $2\times10^{-12}$%。旧控制仍可用。参见[停止条件和误差](REFINED.zh.md)。

## 全部 336 项的第一层检查

这里保留收紧之前的对照，便于复核变化来自哪里。使用[逐单元距离模型](../../../README.md)，六人，非相干数据流，平均每星功率和平均保护站干扰。三星每星 $4\times4$ 阵元，单星 $6\times8$ 或 $4\times12$。这里覆盖 120 个三星设置的 MR-TTS 和 MR-S，以及 96 个单星设置的 MR-TTS。MR-TTS 为瞬时匹配，MR-S 为统计均值匹配。全网格每用户 5–45 个子面。架构配对固定 25 个子面，地面 Rician 因子 10 dB。三星每星限 50 W，单星限 150 W。12 档保护门限均按接收噪声归一化。

[初始全表](bounds.csv)基于共享候选加[已有角度精修](../states/)，30 项匹配控制有角度更新。`lower` 是留余量后的最低 SINR，`upper` 是全角度和所有非负流功率的数值上界。初始相对间隙 $100(U/L-1)$ 的中位数为 1.7254%。其中 135 项低于 1%，277 项低于 5%，318 项低于 10%。这是优化余量的上限，不等于已知的性能损失。

| 分组 | 项数 | 初始间隙中位数 | 初始最大间隙 |
| --- | ---: | ---: | ---: |
| 三星 MR-TTS | 120 | 2.1304% | 10.1802%，M066 |
| 三星 MR-S | 120 | 1.4800% | 8.7485%，M074 |
| 单星 MR-TTS | 96 | 1.1748% | 15.7287%，S011 |

[收紧前的架构区间](architectures.csv)对应上表。列 `unbranched` 给出未细分区域的价格，`leaves` 与 `lps` 给出区域数和线性规划次数。`watts`、`gt` 是可行解的每星最小功率余量和保护干扰余量。`supports` 记录球上界求值次数，`shifts` 记录对角修正给出更紧结果的方向数。

在相同三星几何、相同预算下，[规则对照](rules.csv)有 62 组能判定 MR-TTS 更优，7 组能判定 MR-S 更优，其余 51 组无法排序。`first`、`second` 和 `open` 分别表示前者胜、后者胜或区间仍重叠。M045 的 MR-S 可行下界约 9.30307，高于 MR-TTS 的可行值，却还没有越过 MR-TTS 的上界 9.33838，不能只按已求曲线的先后判定两种规则的全局优劣。

这些数学放松针对指定匹配规则内的最低 SINR。不能据此判断 AP 任意发射波束、和速率最优性或任意部署位置的优劣。功率与相位均按给定的统计信道模型选择，未加入阵列校准、遮挡或峰值功率约束。

## 从源码复算

按[运行环境](../../../README.md#run)使用 NumPy 和 SciPy。在本目录运行。前两条为快速核验，分别检查 5 项原始价格和 7 项新增搜索。第 3、4 条逐个核对两张 SVG 的点、折线、区间端点和柱高。第 5 条从三份补充 CSV 检查 96 对排序、相邻门限与第 3 人替换效应。

```sh
python -B verify_bound.py
python -B verify_refined.py
python -B chart.py
python -B gain_figure.py
python -B compare.py
```

核对全部 336 项原始价格、120 项新增控制、97 项补充上界和六张 CSV。第一条不调用功率求解器，第二条还要做固定相位复评和仅换第 3 人后的重定功率。

```sh
python -B verify_bound.py --all
python -B verify_refined.py --all
```

从公开配置重新求解时使用尚不存在的输出目录。[price_search.py](price_search.py)只求第一层上界，[refine.py](refine.py)独立求两边的符号起点、单星倒数增益上界和三星 M046 细分上界。这两个求解入口均不需要旧控制或结果文件。核验命令从旧解库取相应可行控制作对照。

```sh
python -B price_search.py --out fresh
python -B refine.py --out fresh-extra
python -B verify_bound.py --records fresh --all --out fresh-tables
python -B verify_refined.py --records fresh-extra --baseline fresh-tables --all --out fresh-extra-tables
python -B chart.py --tables fresh-extra-tables --out new-architecture.svg
python -B gain_figure.py --tables fresh-extra-tables --out new-gains.svg
python -B compare.py --tables fresh-extra-tables
```

两个核验命令的 `--out` 均写入新目录。`--baseline fresh-tables` 从本轮第一层表格读取可行值、上界和配对信息，省略时默认使用本目录的 [bounds.csv](bounds.csv) 和 [architectures.csv](architectures.csv)。作图时 `--tables` 指向本轮补充表，省略时默认读取本目录的公开表。以上七条命令不会改写原记录。

两种求解都支持半开区间 `--start a --stop b`。第一层按三星 M000–M119 的 MR-TTS、MR-S 交替编号 0–239，再按单星 S000–S095 编号 240–335。补充求解按 M035–M046、M055–M066、S000–S095 的顺序编号 0–119。以十项独立求价和两项核验为例。

```sh
python -B price_search.py --start 90 --stop 100 --out demo
python -B verify_bound.py --records demo --only 90 91
```

MATLAB R2022b 仅用基础函数。在同一目录中，第一条做五项抽检，第二条和第三条分别完整核验两套价格和可行解。使用 [check_exact](../../../check_exact.m) 与 [six_links](../../../../six_links.m) 的物理几何构造，独立计算矩阵、支持值、分区价格和约束，无须 Python 生成的中间矩阵。

```matlab
check_matching
check_matching('all')
check_refined
```

### 核验范围

- [第一层价格](certificates/)覆盖 336 项，使用 143,389 次小规模线性规划，保留 27,752 个分区，48 项达到 256 个分区上限。[补充记录](refinements/)包括 120 个新可行解和 15,444 个价格分区。核验按掩码或网格整数计数检查全集覆盖，逐列重新计算价比。
- MATLAB 对第一层全部 336 项重建物理模型。逐人 SINR 的最大绝对差小于 $4.45\times10^{-10}$。额外 120 项下界与 MATLAB 的最大绝对差小于 $2.47\times10^{-10}$，总频谱效率最大差小于 $2.83\times10^{-11}$ bit/s/Hz。所有留余量后的功率和保护约束均通过。两批独立价格核验没有一项超过已乘 $1+2\times10^{-8}$ 的公开上界。
- [核验记录](evidence.json)保留实跑范围、退出统计和误差。第一层分五段从公开配置求价，另核验一次十项命令行输出。补充命令分两段执行全量求解。另用新输出路径从这两套价格与相位记录重建六份 CSV 和两幅 SVG，八份文件都与发布内容逐字节一致。不同线性规划版本可能选出不同价格、分区或等值控制。上界推导在实数模型中成立，双精度数值核验没有采用区间算术。

## English

This supplement bounds the optimal **minimum linear SINR** over continuous surface commands and nonnegative powers within each matched-beam rule. All 96 MR-TTS architecture pairs separate. Three LEOs win 60 comparisons. One LEO wins 36, including the 6 x 8 aperture at latitude 2.5° for both Rician factors. At M045 versus S088 the refined bounds on the ratio are [19.6166, 19.8992].

Adding 64 sign patterns and three phase refinements on each side improves 21 single-LEO designs materially. At S007, the improvement reaches 12.58%. In all 21 cases, replacing only user 3’s command and repricing all powers recovers more than 99.97% of the gain over the original shared search. This is a diagnostic for this geometry. The extra starts do not improve the three-LEO results materially. The union retains previous feasible solutions. All 96 single-LEO relative gaps are below 0.851% after an independent reciprocal-gain relaxation.

Run `python -B verify_bound.py --all` and `python -B verify_refined.py --all` to check the tables. Independent MATLAB checks are `check_matching('all')` and `check_refined`. To solve from the parameter grid alone, use `python -B price_search.py --out fresh` and `python -B refine.py --out fresh-extra`. These bounds are numerical, without directed rounding, and apply only to the specified matched-beam families.
