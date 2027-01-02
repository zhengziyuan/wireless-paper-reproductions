# 卫星热点图 10 · 按表 I 的 LoS 参数重新计算

[六篇论文目录](../README.md) · [逐点差值](POINTS.md) · [公式、坐标与边界](METHOD.md) · [下载并复算](RUN.md) · [English](#english)

**核心结论**　同一套功率和普通用户保护条件下，交替优化 RIS 相位和发射波束，确实能提高热点总速率。原坐标中有 14 组可行，14 组都有提升。分开波束指向的模型有 18 组可行，18 组都有提升。需要收窄两句话的适用范围。两阶段方法有时明显落后于交替优化。总速率提高也不能说明所有热点用户都受益。

[论文](https://doi.org/10.1109/TWC.2023.3309957)第 3658 页表 I 同时给了两套参数。图 10 的图注写了统计 CSI，没有逐项指定哪一套。旧程序的门限为线性 0.5，约 −3.0103 dB，地面莱斯因子为线性 100，即 20 dB。这与 LoS 两项吻合到取整精度。本次按表一精确取 **−3 dB 和 20 dB**。保留[早期 +3 dB、地面 0 dB 的计算](../replay/origins/hotspot/CASE13.md)作为高门限对照。

## 一张图看三版

![三套方案在三个星地莱斯因子下的速率](three.svg)

每列固定一个星地莱斯因子。横轴是热点用户数，纵轴是热点总速率，单位 bit/s/Hz。蓝圈为交替优化，橙色菱形为两阶段，灰色方块为无 RIS。第一行取历史计分。后两行均先求出波束，再固定方案，在同一批 1,000 次衰落上逐次计入噪声和所有干扰。

| 版本 | 保留和改变了什么 | 如何读空白 |
|---|---|---|
| [① 历史重放](legacy/README.md) · [图](archive.svg) | 25 W、旧坐标、旧增益和计分。18 项无 RIS 重新求解，33 项 RIS 从历史终值重算，50/51 落入原图读取范围。 | 五热点的 3 项交替优化缺少历史终值。另用新起点重跑，独立列出。 |
| [② 原阵列修正 B](B.svg) | 保留旧统计程序的阵元、用户和 RIS 中心坐标。按表 I 取 100 W，重新计算增益、子面和每条链路，修正波束约束和速率。 | 星地 0 dB、1–4 个热点时，即使关闭所有热点也不能同时保护其余用户。没有填零或降门限。 |
| [③ 多波束重建 A](A.svg) | 16 个波束分别指向地面 4×4 网格，相邻中心相距 50 km。普通用户位于不同中心，热点集中在原点。 | 18 组均可行。**50 km 是复现假设**，原文没有逐一提供指向坐标。 |

## 和原图差多少

星地莱斯因子 20 dB、1 个热点、15 个普通用户，即 case 13。括号内为新结果减去原图读数。所有速率均为 bit/s/Hz。

| 方法 | 论文读数 | 历史重放 | 修正 B | 分开指向 A |
|---|---:|---:|---:|---:|
| 无 RIS | 3.659 | 3.659 | 9.940 (+6.282) | 4.740 (+1.081) |
| 两阶段 | 7.546 | 7.546 | 15.378 (+7.831) | 10.566 (+3.020) |
| 交替优化 | 6.840 | 6.840 | 15.378 (+8.538) | 10.566 (+3.727) |

**为什么这里又可行了？** B 的 15 位普通用户最高可以同时达到约 1.151 dB。它低于 +3 dB，却高于 −3 dB。只满足 −3 dB 时大约需要 2.065 W。之前对 +3 dB 的不可行判定仍然有效，不能用它否定此处的 LoS 场景。

**RIS 带来了多少收益？** 看同一列的交替优化减去无 RIS。B 增加 5.437，配对标准误为 0.008。A 增加 5.826，配对标准误为 0.004。B 相对论文读数的 +8.538 同时含计分、约束、物理参数与求解方法的变化，不能都归功于优化算法。

| 与原图相比的平均绝对差 | 可比点数 | 无 RIS | 两阶段 | 交替优化 | 全部 |
|---|---:|---:|---:|---:|---:|
| 历史 | 51 | 0.001 | 0.001 | 0.019 | 0.006 |
| 修正 B | 42 | 2.747 | 5.357 | 3.858 | **3.988** |
| 分开指向 A | 54 | 1.316 | 2.227 | 1.990 | **1.844** |

在两版都可行的同一批 42 项上，A 的平均绝对差为 1.864。历史分数接近原图只说明能解释当年如何计分。A 的差距较小也不能证明它就是原图采用的几何。

[54 项逐点差值](POINTS.md) · [带相对百分比和读图精度的 CSV](comparison.csv) · [差值图](difference.svg) · [统计摘要](summary.json) · [准入上下界](limits.csv)

## 为什么补了一个两阶段改进

两阶段先兼顾有用能量与信道之间的相似程度，再分配发射功率。信道更容易区分，有时也会让有用信号变弱。B 的 14 组中只有 4 组的两阶段结果高于无 RIS。A 的 18 组都高于无 RIS，但也有明显落后于交替优化的情况。

例如 B 的 3 热点、星地 20 dB，论文两阶段读数 11.536。新无 RIS 为 10.369，两阶段降至 **4.109**，交替优化为 **15.944**。在这一组，第一阶段的目标和最终速率出现了明显偏差。

我们保留原两阶段方案，再试一次按速率调相，并分别试着把反射信号对准每位热点用户。每试一种相位都重新分配发射功率。只按计算出的统计目标选方案，之后才评测。这一改动多用了计算量，3 热点这一组回到 **15.944**。32 组中有 27 组的样本均值提高超过百万分之一，其余 5 组保留原方案。改进后与交替优化的样本均值最大差小于 0.0000001。这个接近程度与本次解集中服务一位用户有关，不能推到所有多用户问题。

![相对无 RIS 的配对收益，附加候选与交替优化几乎重合](gains.svg)

[原方法逐点均值、标准误和用户数](scores.csv) · [附加方案逐点结果](extra.csv) · [实现](extra.py) · [完整状态](extra.json)

## 所有热点用户都能受益吗

**总和最大和人人有速率是两个目标。** 在 27 个可行的多热点设置中，新版三个主方法入选的总速率方案都只给一位热点用户分配了可见速率。其余人接近零。图 10 本身支持热点总容量收益，无法据此证明同时服务每个人的收益。

因此又固定各方案的反射相位，只重算发射端，让最弱热点的统计信干噪比尽量高。全部 27 组均能同时给每个热点提供正速率。以 B 的 6 热点、星地 20 dB 为例，先按各用户分别平均，再取最小值。

| 反射相位来源 | 最弱热点平均速率 | 热点总速率 | 平均直射等效信道相似度 |
|---|---:|---:|---:|
| 无 RIS | 0.263 | 1.580 | 0.999998 |
| 两阶段 | **0.317** | **2.021** | 0.969225 |
| 交替优化 | 0.259 | 1.806 | 0.999062 |

同样是这组，两阶段相位在均衡服务时反而更好。两阶段相位让 27 组的平均信道相似度都降低，但最弱用户的样本均值只在 15 组提高。这也说明降低相关性只是实现手段。交替优化相位在 23 组提高最弱用户均值。比较次数是对这些固定设置的描述，接近的数值不代表有显著差异。

[均衡服务的 108 个结果和固定相位上界](fair.csv) · [原阵列记录](fair/B.json) · [分开指向记录](fair/A.json) · [六人间距敏感性](ring.csv) · [算法说明](METHOD.md)

## English

The [paper](https://doi.org/10.1109/TWC.2023.3309957) lists separate LoS entries in Table I. The archived statistical scripts support a −3 dB protection threshold and 20 dB terrestrial Rician factor. Figure 10 does not explicitly identify every setting. The former +3/0 dB study is retained as a separate control.

We recovered 51 historical scores, with separate new starts for the three unavailable endpoints. At 100 W, 14 of 18 archived-coordinate settings (B) and all 18 assumed separate-footprint settings (A) pass admission. Alternating optimization improves the sum rate over direct service in all 32 admitted cases. The two-stage proxy beats direct service in only 4 of 14 B settings. All selected multi-hotspot sum-rate solutions concentrate on one user. We therefore also report [fixed-phase equalization](fair.csv) and an [extra candidate search](extra.csv). These are numerical reconstructions. No old figure enters the solver.

[Run the solver](RUN.md#english) · [Raw records](results) · [Pointwise differences](comparison.csv) · [Verification](checks.json)
