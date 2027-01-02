# 图 10 的终端编号、场景与统计量

[按同一终端合并的表](receiver-map.csv) · [检查摘要](receiver-summary.json) · [程序](receiver_keys.py) · [保护概率](RELIABILITY.md) · [场景 13](CASE13.md)

## 先找到同一个人

表格中的 `receiver` 使用从 1 开始的物理编号，`user_zero` 从 0 开始。把热点数记为 $U$，受保护终端的物理编号为 1 到 $16-U$。`db`、`U`、`method` 与终端编号一起构成一次帧内比较的键。

| 原始文件 | 原字段如何读 | 这张表里用什么量 |
| --- | --- | --- |
| [frame-users.csv](frame-users.csv) | `user` 从 1 开始，取 `protected=True` | 原策略占空比和服务时实测失效频率 |
| [outage.csv](outage.csv) | `user` 从 0 开始 | 原策略的模型概率和实测频率 |
| [reliable-users.csv](reliable-users.csv) | `user` 从 0 开始 | 按个人风险重算后的占空比、模型概率与实测频率 |

用 `python -B receiver_keys.py` 核对 675 条一一对应的记录。程序还要求前两张表中同一终端的样本失效率相等。`python -B receiver_keys.py --output new` 可写到一个新目录。原始编号留在对应表中。

**布局、波束记录和时隙编号不同。** 布局 1–18 先依次取 0、10、20 dB，再依次取 1–6 名热点。布局 13 是 20 dB、一个热点。公共门限的场景是 `field-12`，通用参数的 +3 dB 分时服务使用 `slot` 组下的 29、30 两份记录。六热点、20 dB 的通用参数的 +3 dB 设置能同时准入，沿用 `field` 组的第 18 号记录。因而只筛选 `case=13` 会得到另一组数据。

以布局 13 的交替法为例，1,000 个信道中的样本最大值与模型最大值由两位用户给出。

| 物理终端 | 原程序零基编号 | 样本失效次数 | 模型概率 |
| ---: | ---: | ---: | ---: |
| 7 | 6 | 469 | 43.55935% |
| 10 | 9 | 461 | 45.14593% |

从全体用户各取一个最大值再相减，不能当成单个用户的预测误差。在上述同一个布局上，按公共门限计算的功率比速率、平均瞬时对数以及通用参数的 +3 dB 分时吞吐也分别对应不同的定义。

## 可靠性判据的数值余量

[网络比较](network.csv)中的新运行要求是低于 10%。程序以 9.99% 为数值求根目标，求根残差可以取正或负。按该表保留的 11 位有效数字统计，54 个逐人重设计场景里有 51 项的最大个人风险略高于 9.99%，最高为 0.099900001849。54 个整帧重设计场景中有 36 项的并集和界略高于该目标，最高为 0.099900012256。两个最大值都低于验收上限。[保留更多小数并用两种算法复核](risk-target/README.md)时，部分接近等号的余差会改变符号。按已知信道分布讨论的失效概率、整帧并集和界和有限样本中的失效频率不能互相代替。

## 旧统计试验的一项额外差异

[旧增益表](scenes.json)中的三热点和六热点实验把第一个热点都放在 $(8000,10,-5)$ m。按照原表，前者索引为 14、增益为 7.06212610，后者索引为 11、增益为 3.28534519。位置本身无法解释该差异。25 W 历史对照照录参数，100 W 主计算按馈源至各终端的距离、离轴角和电压响应重建增益。[脚本核对](HISTORY.md)也说明旧随机电压与解析功率增益的区别。

## English

Use `receiver` for one-based physical labels. The join checks all 675 protected receivers in the +3 dB frame experiments. The maximum observed fraction and maximum modeled probability in layout 13 occur at different receivers. A model probability below 10% is the design criterion. A value of 9.99% is the finite-precision root target. This is a fixed-geometry, within-frame experiment. It provides no estimate of annual availability.
