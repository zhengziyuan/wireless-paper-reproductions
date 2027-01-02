# When extra transmit resources appear to hurt

[中文说明](#为什么图-11-的单星对照会变弱) · [Model and proofs D1–D8](../DERIVATION.zh.md) · [Matched search for Figures 11 and 12](matched/README.md) · [Per-design table](candidates.csv) · [All changes of order](sweeps.csv)

In Figure 11 increasing the interference allowance from 0.10 to 0.11 lowers the **computed** single-satellite minimum SINR from 0.44531 to 0.22021 in one of the original two-stage runs. Its previous command, with power allocated again at 0.11, already reaches 0.46692. The old feasible solution is still available. This drop measures a local search loss.

This directory extends the [three-start experiment](../README.md). Keep both. The modified solver draws commands from other allocations of **the same physical link**, reoptimizes power at the current point, and improves the phases against the weakest user. Every curve is computed from the resulting controls. The primary numerator and denominator in an architecture comparison must come from the same search protocol. See the [matched experiment](matched/README.md) for this control.

## Recompute

Use the [solver environment](../../../../RUN.md) and run from this directory. Choose unused directories. The first command solves the first MR refresh from geometry. The next commands also use the preserved three-start controls in [the finite-distance run](../states) and [the plane-wave long-link run](../../propagation/sphere/states). To rebuild those inputs see [the parent](../README.md) and [the propagation study](../../propagation/README.md). Neither stored plot coordinates nor published ratios are inputs.

```sh
python -B checkpoint.py fresh
python -B transfer.py joint fresh
python -B transfer.py pool fresh
python -B score.py --new fresh
python -B certificates.py --all prices-fresh
python -B certificates.py --review prices-fresh
```

The first four commands build a separate experiment. The last two rerun all prices and physical comparisons for the **archived** set of commands. Both `transfer.py` and `certificates.py --all` accept an inclusive `--first` and exclusive `--stop` over indices 0 to 215. Collect the complete preceding stage before starting the next. Separate, shorter checks of the archived run are

```sh
python -B audit.py
python -B score.py
python -B certificates.py
python -B derivatives.py
python -B matched_report.py
```

The default certificate check validates the saved [per-setting summaries](prices) against the final candidate lists. The derivative check also reruns numerical perturbations. [Independent MATLAB evaluation](../MATLAB.md) checks received powers, fourth moments, directional upper bounds and resource use at the endpoints.

## 为什么图 11 的单星对照会变弱

**复算条件。** 单星纬度 $1.25^\circ$，阵列 $6\times8$，总功率上限 150 W，单面 25 个子面，低轨和地面因子分别为 20 dB 和 10 dB。保护站接收干扰按噪声归一化。用两时间尺度匹配波束，比较六个用户中最低的 SINR，线性域。

| 保护门限 | 反射相位来源 | 在当前门限取得的最低 SINR |
|---:|---|---:|
| 0.10 | S084 两阶段 | 0.445307 |
| 0.11 | S088 两阶段 | 0.220208 |
| 0.11 | 复用 S084 两阶段指令 | 0.466919 |
| 0.11 | 复用本档 S088 的 AP 指令 | 0.469273 |
| 0.11 | 复用 S092 的 AP 指令 | 0.469275 |
| 0.11 | 从 S092 的 AP 指令再精修六次 | 0.469286 |

S092 来自门限 0.12。跨档复用时只传递反射相位，波束、功率、干扰与六个用户的 SINR 全按 0.11 重算。该方法适合离线设计一组运行点。一次首次部署若只知道所用门限，要把生成其他档初值的成本计入。表中前一档和本档的两种复用说明，收益的主体来自选择更好的起点。

### 两次筛选如何工作

1. **回到第一轮。** 原两阶段方法每轮固定发射条件求相位，再作功率刷新。第二轮的相位目标与重新分配后的最小 SINR 不必同序。用 [checkpoint.py](checkpoint.py) 独立恢复 1,008 条首轮结果，核对三个起点。336 个 MR 配置与方法组合里有 123 个的最佳首轮值超过原终点达 $10^{-7}\max(1,\text{终点值})$ 以上。[逐起点记录](refresh.csv)保留两轮。
2. **构造共同指令集。** 频率、几何、信道和阵列须一致，只允许功率上限和保护门限变化。汇集两种传播计算的三起点优胜指令以及刚恢复的首轮优胜指令。对 552 个可自行选相位的配置与方法组合，首次做 35,616 次定相位求解。AP、统计 MR 和快匹配 MR 可以互借指令，各自保留自己的发射规则。
3. **改善相位。** 固定指令时，功率可行解提供下界，资源价格提供上界。由 [D5](../DERIVATION.zh.md) 的加权微分和最近 12 对曲率信息构造 L-BFGS 方向。在单位圆上走一步，重新求发射端并检查上下界，只有最弱用户确有充分改善才接受，否则步长减半。至多 150 次更新、300 次试算。14,766 次试算中接受 12,110 次，另 2,656 次未达到充分改善。410 个局部结果超过首轮所有候选的最大上界逾 $10^{-6}$。[完整记录](refinement.csv)
4. **再做一次共同筛选。** 将每个局部结果的指令加入原组，各档各方法重新计算，共 49,260 个报价。图中 Joint 表示这套联合搜索。直接链路另算，PA 总是采用本档入选的 AP 相位。表中保留旧的程序键以追踪发射策略，图例重命名是为了和原两阶段法区分。

### 三种判断要分开

**共同指令集的最优值。** 对每条指令以 [D7](../DERIVATION.zh.md) 的半定松弛与秩一恢复理解 AP 上界，MR 使用给定方向的非负功率问题。按指令分别取可行下界和价格上界的最大值。552 组中两者的差除以 $\max(1,\text{入选值})$ 后最大为 $1.29\times10^{-8}$。它只约束这份有限指令表。

**角度是否还可改进。** 局部阶段有 507 组达到角度梯度无穷范数 $5\times10^{-8}$ 及适用的 AP 分块残差 $5\times10^{-6}$ 要求，45 组在回溯中停止。第二次筛选后只有 479 组满足两项适用要求。其他档位调出的相位即使在此处取得更高的值，也未必满足此处的驻点条件。对余下 73 项另作[本档角度与功率修正](finish/README.md)后，552 项全部达到原阈值。两套图表与控制分别保存。[导数检查](directions.json)包含 2,208 个冻结乘子时的方向检验，最大绝对差低于 $1.01\times10^{-10}$。再对 552 个联合方向重算两侧发射端，11 个发生活动集变化，最大差低于 $1.56\times10^{-7}$。有限差分无法排除未抽到的方向。

**可行性与趋势。** [逐档扫描](audit.json)比较所有物理设置相同且预算有序的组合，含跨图重复条件。最低 SINR 下降超过 $10^{-7}\max(1,\text{原值})$ 的记录由 4,592 对中的 31 对减至 4 对。只看相邻档是 624 对中的 11 对减至 3 对。余下的下降全部来自 PA。它必须换到本档 AP 相位，因此前档命令未必允许继续使用。和速率从同一设计求出，未单独对其优化。

[三颗卫星](native/multi.json)与[单颗卫星](native/single.json)合计 1,152 个 MATLAB 终态，逐用户最大绝对差低于 $4.36\times10^{-10}$。最大功率超限约 $1.14\times10^{-13}$ W，最大保护超限约 $4.18\times10^{-12}$。图表保留原值。严格余量另用 [certificates.py](certificates.py) 把各流功率乘 $1-10^{-7}$ 后独立核验，不改变原控制文件。

### 逐条重算预算余量

[检查汇总](prices/summary.json)包含独立重算的全部 49,260 条候选。只换预算时按指令逐条比较，得到 329,736 组预算对照，另有 11 次要重新搜索功率价格。每组同时检查放宽后的上界能否覆盖原来的可达值、原价格外推能否覆盖新解、外推值是否不高于简单同比缩放上界。单项计算超差至多 $3.56\times10^{-15}$。用另一套物理计分式回代，最大绝对差低于 $7.21\times10^{-12}$。

按 [D8](../DERIVATION.zh.md) 将上界与实测值之差拆成用户、资源和流方向三项，恒等式的最大绝对差低于 $7.66\times10^{-14}$，单项最小值约为 $-1.65\times10^{-13}$。这属于双精度数值复核。统一回缩后所有候选的发射功率余量大于 $9.99\times10^{-8}$ W，保护门限余量大于 $9.99\times10^{-10}$，每个用户的 SINR 相对损失最多约为千万分之一。
