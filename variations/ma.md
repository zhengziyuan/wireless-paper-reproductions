# 改变发射功率后，上一档的天线位置还值得保留吗？

**Abstract.** This example independently trains MRT and ZF arrays at several transmit powers. For each tested total transmit power and user layout, it compares all trained positions using the corresponding statistical objective. Only then are instantaneous beams and paired sample rates evaluated. Retention guarantees a nondecreasing slow score for a fixed candidate pool relative to its diagonal entry. The realized rate may decrease.

[程序](ma.py) · [双时间尺度图 5](../replay/origins/ma/plots/power.svg) · [原单点算例](../replay/solve_one.py) · [统计目标与功率规则](../replay/origins/ma/MATH.md)

## 运行与控制变量

在仓库根目录执行，使用新输出目录。

```sh
python -B variations/run.py ma --values 9 22 30 --output new-ma
```

允许在 **9 至 33 dBm** 内选择 1–5 个不同的总发射功率。$x$ dBm 对应 $P_x=10^{(x-30)/10}$ W，30 dBm 为 1 W。22 dBm 位于图 5 的 21 与 24 dBm 之间，需要重新求解。只有一个功率时，可用本档与保留结果一致性检查流程。

环境与 [`solve_one.position`](../replay/solve_one.py) 相同。采用 [公开输入](../replay/origins/ma/inputs/) 中编号 0 和 1 的两个用户布局，各含五名用户、十次独立散射模型下的快衰落抽样。六根天线在 $[-3,3]\times[-2,2]$ 内移动，坐标以波长为单位，间距至少为 0.5。波长为 5 cm，线性莱斯因子 $\kappa=100$。保持 [折叠方向](../replay/origins/ma/channels.py) $(Y/r,|Z|/r)$、噪声归一化增益 $b_i$ 与散射行序不变。不同功率、候选和两种波束共用这些输入。

## 先选位置，再计分

每档分别运行[逐天线更新](../replay/origins/ma/archive.py)。从间距 2 的双排阵列出发，将末个子问题下模型值的相邻轮相对增量首次低于 $5\times10^{-5}$ 的位置作为初值。与 30 dBm 参考一致，程序至少执行 600 轮，仍保留各布局的首停位置，上限为 10,000 轮。常规坐标步无法通过局部子问题检查时才使用[边界候选复核](../replay/origins/ma/coordinate_exact.py)。

接着从本档首停位置、间距 2 和 0.5 的两套格点出发做[联合精修](../replay/origins/ma/accelerate.py)。每个起点的 SLSQP 上限为 320 次，保留原可行起点与非降的可行返回值。未过一阶检查的可行结果仍保留并标明。训练阶段不从其他功率借用初值。

固定波束类型。令 $T_{yg}$ 为功率 $y$ 和布局 $g$ 单独训练得到的阵列，$J_x$ 为在待评价的发射功率档 $x$ 代入 $P_x b_i$ 后的统计目标。由于只改总功率，几何可行域对各档相同。对每个布局分别计算

$$
C_{gxy}=J_x(T_{yg}),\qquad y^*_{gx}\in\arg\max_y C_{gxy}.
$$

完全相等时先取本档，再取最小来源功率。保留整套阵列，用户间不拆分位置。MRT 与 ZF 分别筛选，互不交换。主表的两列都是慢时标目标，单位按 bit/s/Hz 表示。

$$
\mathrm{direct}_x=\tfrac12\sum_{g=0}^1 C_{gxx},\qquad
\mathrm{best}_x=\tfrac12\sum_{g=0}^1 C_{gx y^*_{gx}}\ge \mathrm{direct}_x .
$$

不等式只利用候选中含本档这一事实。其他档提供额外设计预算，交换后不再精修。MRT 使用矩近似，ZF 使用空间独立散射、等功率条件下的[期望速率下界](../replay/origins/ma/theory/README.md)。两种慢目标数值不能替代波束间的实际速率比较。

所有档位的来源选定后，才逐时隙按对应的总发射功率重建[瞬时波束](../replay/strict/validation/two-timescale-ma-20261229/physics.py)。MRT 整体归一化，用户功率按列范数平方分配。ZF 每流 $P_x/5$。先对每布局十次对数速率取均值，再跨布局平均。`best_fast` 可能小于 `direct_fast`，且保留位置在待评价的发射功率档未必满足一阶条件。这里用两组布局诊断算法行为，不能把配对的二十个时隙当成二十组独立布局来推断总体收益。

## 怎样复核一行

- `origins` 按布局 0、1 排列。`details.cases[g].slow_by_origin` 按输入功率升序列出同一方法、同一布局在待评价的发射功率档的全部慢分数。查对应来源行的 `cases[g].t` 即得保留位置，`coordinate.t` 为该行本档首停位置。`mean_slow_gain` 是本档联合精修相对首停的平均增量。
- `initial_fast`、`direct_fast`、`best_fast` 分别给出首停、本档精修和跨档保留后的平均和速率。对应 `*_draws` 均为两行十列。30 dBm 的 `initial_fast` 与 `direct_fast` 对应[原单点记录](../replay/example-results.json)中的 `initial_fast` 和 `refined` 下的 `mean_fast`。图 5 主表使用 50 组布局并另有停止复核，不能直接拿这个双布局算例替代。
- `coordinate.monitor` 依次为最大支撑误差比、最大可行误差比、最小下模型余量、后备求解次数、坐标步数和整轮最小增量。最小值含零基准。`runs` 保留三次联合求解的状态码、迭代次数、是否触顶及采用标志。`stopped` 统计两组中本档入选起点未触顶且一阶与互补残差均不超过 $10^{-4}$ 的组数，与求解器状态码分开。
- `direct_test`、`best_test` 在待评价的发射功率档重查实际间距、边界余量和残差。`faces` 按从零计的索引，先列 15 个按字典序排列的阵元对，再列展平坐标的 12 个上界和 12 个下界。阵元对余量用距离平方减 $0.25$，边界用坐标差。余量不超过 $10^{-7}$ 的约束参与非负乘子 `prices` 拟合。`power_error` 是本档最大发射功率误差，单位 W。`leakage` 仅对 ZF 表示最大非目标流接收幅度，MRT 的零为占位。
- `evidence` 保存共同方向、增益和按布局、时隙、天线、用户顺序展开的散射实部与虚部。两者都已含 $\sqrt{b_i}$，重算时无需再乘一次。`validate` 仅用标准库，独立重算统计分数、几何可行性和逐时隙速率。ZF 用正交补投影复核，统计问题将视距列按 $\sqrt{\kappa/[N(1+\kappa)]}$ 缩放，再在下方增广 $I/\sqrt{1+\kappa}$。投影能量等于相应逆 Gram 对角元的倒数。检查还用步长 $10^{-6}$ 的中心差分与保存的乘子核对一阶残差，容差 $2\times10^{-5}$。这项数值核对不提供全局最优证明。
