# 热点图 2–10 的全预算复算

[English](#english) · [模型与参数](../METHOD.zh.md) · [主图](../../INSTANT.md) · [逐项对比](comparison.csv) · [表格差异](tables.csv) · [独立复评](summary.json)

**全部 62 个阶段通过。** 本次从模型输入生成 9 张 SVG 与 12 份 CSV。86 个非计时比较项全部一致，包含 8 张图、11 份表的 3,034 行和用于设计及准入的记录。图 3 的图与表使用本次实测时间，36 行均有计时值变化。全部求解和绘图在测试机上的执行时间合计约 49 分钟，分段排队时间另计。

**标注修订。** 本次完整复算发生在图 10 的失效频率说明修订前。[旧图与原程序](../../caption-history/README.md)保持原摘要。核验时单独检查新旧图片和源码只差这段文字，其余文件继续逐项比对。新复制的求解入口使用更新后的标注。

## 怎样从零开始

在本目录用 Python 3.12 和仓库的[数值环境](../../../../RUN.md)运行。三个目录名都应尚未使用。

```sh
python -B check.py --copy-code clean
python -B clean/origins/hotspot/replicate/run.py new experiment --mode full
python -B check.py --run experiment --save comparison
```

1. 第一条命令只复制 29 个 Python 文件和 [instant-inputs.json](../instant-inputs.json)。其中有 28 个计算或报告模块和 1 个测试文件。输入含六组布局和基础参数。无历史解、保护区间、波束、相位、图或表。
2. 第二条命令运行[原复算入口](../run.py)。求解后打开 `experiment/result/figures/` 可查看 9 幅 SVG 和 12 份 CSV。若希望分开运行各阶段，见[中断与继续](../METHOD.zh.md#逐段运行)。
3. 第三条命令先验证本次 62 个阶段、依赖和导出副本，再从样本独立计算表格数据，并从几何复评保存的波束。只有这些检查完成后才读主档。原始结果留在 `experiment`，`comparison` 只存精简证据。跨数值环境时，迭代停止、局部最优点和末位舍入都可能不同。非计时项目不一致时，程序列出发生变化的文件并返回非零状态。

日常检查可单独执行以下命令。第一条只用 Python 标准库，读取公开存档与本目录的证据，核对输入、指纹、数表和图 3 的 36 组时钟标记及极值线。第二条另需 NumPy、SciPy，从模型参数和随机种子构造信道，复评公开存档中的波束。两条都不重新优化。

```sh
python -B check.py
python -B check.py --signals
```

## 这次复算如何分段

采用 100 W、200 MHz、25 子面的物理设置。图 4、8、9 共 36 个横坐标，图 9 的每子面 28,000 阵元与图 8a 的 12 dB 点使用同一设置，计为 35 组。每组 1,000 个信道。图 10 同时列出统一门限和 +3 dB 门限。每个通过统计准入的设置用 3 种方法，各跑 50 个起点，对每个胜出设计用 1,000 个信道复评。

本次按[分段运行协议](../run_store.py)完成了同一任务。保留[先前已完成的两项](../METHOD.zh.md#已实测的范围) `instant-11` 和 `clock-6`。它们由同一份纯源码和模型输入独立运行，后者读回前者已完成的状态。两项的任务标识、版本、输入摘要和阶段依赖一致。其余 60 项由本轮明确选择后执行，包含另 34 个瞬时设置、5 组计时、统计准入、全部 19 组统计求解和最终绘图。较早的 `field-18` 属于另一份任务，已在本轮重新计算。

[阶段表](stages.csv)列出每阶段的前置项数和输出文件数。[验证器](cold_data.py)从 `run.json` 开始核对阶段归属、所有前置摘要和每个输出文件的原始字节。除源码和布局参数外，每个求解阶段只接收当前任务的清单和必要的前置文件。报告阶段恢复全部 61 个前置目录，交由原程序统一校验和汇总。不同阶段可在同一台机器的不同时段完成，不能把计时波动解释为算法改进。

## 比较口径

[文件对比](comparison.csv)保留两端的 SHA-256 摘要。JSON 按键排序、统一编码后比较，包含设计、样本和停止信息。瞬时设置只排除每个求解器的耗时 `seconds`。计时记录只排除 `total`、`phase`、`elapsed`，保留调用次序、数值误差、图 2 的轨迹和停止直方图。图 3 的时间重新实测，单独报告。其他原有图表逐字节比较。

[曲线表复核](audit_rates.py)另外从完整信道的和速率、逐用户速率和各统计起点重新计算均值、配对标准误、经验分位数、停止数和准入状态。两份新增表的对应项从公开档案独立构造。瞬时准入表汇总每组的保护检查，[统计逐用户表](statistical-users.csv)从各入选波束的热点用户样本均值展开。图 6 的低速比例则按每个信道判断。

[独立信号复评](signal_audit.py)不导入求解器。它从垂直波束轴的横向距离求天线方向图，分别计算卫星信号和入射到反射面的波束，再叠加到接收端。统计设计逐流展开期望功率。若反射面地链路均值和方差为 $b,v$，该流在子面上的入射场均值和方差为 $c,q$，则散射对期望功率的贡献是

$$
|b|^2 q+v\big(|c|^2+q\big).
$$

式子要求两跳散射独立且相位模长为 1。各子面散射独立时可相加，再加直达散射功率。直达与各子面的平均场仍先相干求和再取模平方。瞬时设计只保存每组每方法第 0、17 号样本的波束。独立信号核验覆盖这两例，其余信道有求解时的物理检查和逐信道速率对比。

## 怎样读这次的新数值

**图 8a 和图 9 共用的点。** 6 名热点用户、卫星莱斯因子 12 dB、每子面 28,000 阵元，对应 `instant-16`。检查 `experiment/result/figures/fig08.csv` 的 `panel=8a, x=12` 与 `fig09.csv` 的 `x=28000`。下表列出的均值和标准误以 bit/s/Hz 为单位，均含全部 1,000 个样本。

| 方法 | 和速率均值 | 标准误 | 达到停止判据 |
|---|---:|---:|---:|
| 两阶段 | 31.18663 | 0.04819 | 1,000 |
| 交替至多 100 轮 | 36.51874 | 0.03737 | 898 |
| 联合更新 | 36.52556 | 0.03672 | 1,000 |

这里的交替法有 102 次尚未满足停止判据。三行使用同一组信道，可据[配对差表](../../figures/instant-pairs.csv)判断差值的大小。交替法比两阶段高 5.33211，配对标准误为 0.04870。联合更新比交替法高 0.00683，小于配对标准误 0.01073。这个点不足以分辨后两种方法的优劣。用户数、信道强度或孔径改变后，底层随机数仍有复用。35,000 次信道计算不能合并成 35,000 个独立重复。

**图 10 的准入和分配。** 在 20 dB、1 名热点用户时，100 W 的保护用户共同 SINR 上界为 1.303333，低于 +3 dB 对应的 1.995262。该条件下无法同时满足保护请求。图 10 仍给出统一低门限下的实验。下表逐项对应 [统计逐用户表](statistical-users.csv) 中的 `AO` 行。门限是线性值，速率是 1,000 次信道复评的和速率均值。

| 记录 | 候选人数 | 保护门限 | 速率与实际接收者 |
|---|---:|---:|---|
| `field-12` | 1 | 0.387262 | 15.07389，热点 1 |
| `field-17` | 6 | 0.387262 | 15.69191，热点 6 |
| `field-18` | 6 | 1.995262 | 3.72797，热点 4 |

每行只列样本平均速率达到 $10^{-7}$ bit/s/Hz 的用户。后两行均只有一人过线。以和速率为目标允许其余用户接近零速率，统计保护约束也允许瞬时中断。例如 `field-18` 的交替法在最易中断的保护用户上有 505 次瞬时 SINR 低于目标。统计起点依据矩目标选择，上表采用选定设计的蒙特卡洛均值。

**图 3 的新时钟。** [新图](fig03.svg)与[计时表](timing.csv)按方法、用户数和时钟类型逐项配对。每条计时样本为一整批 1,000 个信道的调用耗时，除以样本数后表示吞吐量。两种方法在同一批次内交替先后，重测三组。计时从准入完成后开始，包含优化和返回波束时的物理检查。相位时间计入总 CPU 时间，额外的 120 轮轨迹单独生成。6 人时，两阶段与交替法的平均总 CPU 时间分别为 13.891 和 32.068 ms/信道，平均墙钟时间分别为 13.896 和 32.112 ms/信道。上下须线表示三次的极值。任务使用同一台 Windows 机器，Python 3.12.16、NumPy 2.3.5 和 SciPy 1.18.1，数值库限制为单线程。

## 核验结果与边界

- 35 组瞬时设计的 35,000 次保护准入全部通过。所需功率的可行上界最高为 99.36091 W。保存了 245,000 个和速率，含 20 轮中间点和相位归一化对照。以 100 轮为限的交替法有 6,833 次达到上限时未通过停止判据，两阶段与联合更新分别有 3 次和 64 次受阻。所有返回值均纳入统计。
- 19 组统计设计的 2,850 个起点满足各自的数值停止判据。57 套入选波束取矩目标最高者。各方法有自己的停止规则，达到判据不能证明全局最优。
- 420 个瞬时快照的逐用户速率最大误差为 $1.28\times10^{-12}$ bit/s/Hz。57 套统计设计的矩 SINR 最大误差为 $1.64\times10^{-9}$，57,000 条和速率的最大误差为 $5.06\times10^{-11}$ bit/s/Hz，逐用户中断比例完全一致。
- 54 个统计准入区间均从原始及对偶变量复评。下端的最小可行余量约 $1.92\times10^{-11}$，上端矩阵的最小特征值约 $4.59\times10^{-13}$。上述数值仅供双精度核查。波束复评中的最小保护余量约 $-1.25\times10^{-12}$，处于核验容差内。

## English

From this directory use Python 3.12 with NumPy and SciPy. The commands below export the solver with one geometry input, run the entire grid, and compare its output to the released reference. All three destination names must be unused.

```sh
python -B check.py --copy-code clean
python -B clean/origins/hotspot/replicate/run.py new experiment --mode full
python -B check.py --run experiment --save comparison
```

All 62 stages passed. The reported run used the [split protocol](../README.md#split-a-calculation). Two previously completed full stages (`instant-11` and `clock-6`) had exactly the same run manifest, source digests and prerequisite chain. The other 60 stages were executed in this round. The solver received no reference designs, tables or plots. It used 35 settings with 1,000 instantaneous draws each and 19 admitted statistical designs per method with 50 starts each. The full computation and rendering took about 49 minutes on the test host, excluding queue time.

The [comparison](comparison.csv) has 86 matching items after excluding measured durations. Eight SVGs matched byte for byte. All 3,034 rows in the 11 non-timing tables matched, including the additional per-user table reconstructed from public records. [Figure 3](fig03.svg) and [its table](fig03.csv) show new measurements from three batches per method and user count. See [paired timing](timing.csv) for both sets of means and ranges. Variations in timings are expected.

Run `python -B check.py` for the standard-library evidence check. Add `--signals` to rebuild the channels independently and replay the released beams. These checks perform no optimization. The signal check covers 420 instantaneous snapshots, 57 held statistical designs, 57,000 sample sums and 54 admission brackets. The complete run includes early stops and unsuccessful stops. The 100-cycle alternating method exhausted its budget on 6,833 instantaneous samples. A sum-rate objective can leave individual hotspot users effectively silent, as in `field-18` where only hotspot user 4 exceeds a mean rate of $10^{-7}$ bit/s/Hz. A statistical protection target still permits outages. Results concern this channel model, draw bank and solver budget.
