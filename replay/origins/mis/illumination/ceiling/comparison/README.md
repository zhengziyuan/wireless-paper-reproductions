# 两类硬件的最弱目标比较 · Figures 15 and 16

[全部 144 行](winners.csv) · [按图号查看](hardware.svg) · [六目标差额](guarantee.svg) · [重建脚本](joint_evidence.py)

以每个目标各自时隙的 SINR 为准，比较所有目标中最低的值。滑动阵面（MIS）能为每个目标选择 9 个偏移之一，两层连续相位在整个循环内共用。电子反射面（RIS）只能选择一比特或二比特相位，但允许每个目标重新写入全部 100 个单元。功率、几何、增益和传播模型在每个比较内部保持一致。

![每格给出可证明的优胜设备和百分比下限](hardware.svg)

## 如何合并正反两种界

令 $V_A^\star$ 和 $V_B^\star$ 为两种设备各自能达到的最优最弱线性 SINR。用一条可复核指令给出 $L_A$，并对另一类设备的整个允许集合计算上界 $U_B$。当 $L_A>U_B>0$ 时，

$$
\frac{V_A^\star-V_B^\star}{V_B^\star}
=\frac{V_A^\star}{V_B^\star}-1
\geq \frac{L_A}{U_B}-1>0.
$$

`winners.csv` 记录 `feasible_lower`、`other_upper` 和线性差 `margin`。百分数先用整数交叉相乘，向下截到千分之一个百分点，图上再按量级向下截取。M 表示滑动胜，E 表示电子胜。差额是下限，颜色不表示最优值之差的大小。

1. [电子板的全域上界](../opposite.csv)和滑动板的可行控制比较。对每种传播模型，24 份一比特比较和 4 份二比特比较严格有利于滑动。
2. [平面基本界](../ceilings.csv)和[两个 10 米版本](../nearby.csv)反过来用电子板的实算成绩去超过滑动板的全域上界。每种模型又分开 19 份二比特比较。
3. 每种模型都余下图 16 存档系数的六目标档。保留[原可行字与干扰定价上界](../priced/limits.csv)，再用[正式提交的指令](../priced/attained.csv)给出下图所用的更强下界。每种模型二比特比较最终为电子 20 胜、滑动 4 胜。

图 15 是四目标、六档功率，图 16 是 30 dBm、六种目标数。每幅图各用两套增益。24 个设置被同样的三种传播解释和两种硬件位数重复评价。汇总中没有把这 144 行当成独立随机样本来推断胜率。

## 约 2.70 dB 的差距能保证多少

![给定指令的实际成绩与全域证明的差额](guarantee.svg)

上图第一段用各自优化得到的可行指令，说明这两次实现的性能差。第二段换了横轴刻度，并把左端点换成所有滑动指令的上界，说明哪一部分差额有证明。平面模型里电子下界为 20.726027177 dB，滑动可行值约 18.024656626 dB，滑动上界为 20.642407877 dB。因而保证领先至少 0.083619300 dB。另一种更好的滑动优化仍有机会缩小当前的可行解差距。

[干扰定价与相位区间的推导](../priced/DERIVATION.zh.md)利用了每个停点同时有其他目标回波的条件。停点时间、马达功耗、电子重写时间、互耦与制造误差均未纳入这项比较。增加这些约束会改变可行集。

## 检验与导出

在当前目录运行 `python -B joint_evidence.py`，从五张界表核对 144 项并重建两幅图。加 `--out 新目录` 可写出副本。前序程序和完整计算见[滑动板几何界](../README.md)和[六目标完整核验](../priced/README.md)。

## English

M denotes a sliding surface with two fixed phase maps. E denotes an electronic surface that can change all cells in every target slot. Each entry reports a lower bound on the winner's percentage advantage over the other device, using a feasible linear SINR and a global upper bound. For each of the three propagation models, M wins all 24 one-bit comparisons. E wins 20 of the 24 two-bit comparisons. M wins the remaining four. The last six-target comparison uses a tighter interference-aware upper bound. The difference between two computed controls is distinct from the guaranteed difference. Run `python -B joint_evidence.py` to regenerate the figures and table from five bound tables.
