# Visibility regions and nearly active mechanical limits

[中文推导 E1–E3](DERIVATION.zh.md) · [63 inputs](models.csv) · [First pass](cases.csv) · [14 rechecks](resolved.csv) · [Combined selection](../final/README.md)

These experiments retain the original communication and sensing objective and target grid. They address the 63 locally attempted cases still flagged in the [receiving experiment](../README.md). They do not operate on the other 593 incoming or supplemental designs, handled in [separate rounds](../rounds/README.md).

## 为什么有些状态改不动

1. 转轴附近可能有路径刚好从正面切到背面。先按固定可见侧计算转角、相位和波束的残差，再从两种有限步长检查实际收益。对 42 个设置中的 63 个状态另算局部线性上界。它只约束半径 $10^{-4}$ 内的线性模型。
2. [定位相邻根](escape.py)后检验根左右的可行状态。即使跨侧当下有损失，也允许从该点联合重算。最多四轮，测试 4,895 个邻域点，405 个被可行性条件拦截，145 次联合求解。49 个通过，13 个相对起点的效用增加超过 $10^{-7}$，最大增量为 0.185516。余下 14 个仍列在[首轮结果](review.json)。
3. 转角位于机械限位内侧、相距仅数个浮点间隔时，实数的一阶允许方向仍包括向外，但该方向可实际移动的距离已接近舍入量。可以把真实限位另作初值。[精确限位试验](active_box.py)把距离不超过 $10^{-12}$ 弧度的坐标尝试放到真实上下限，同时试用另一转轴补偿临界路径。新方案与原状态竞争，不改变残差阈值。角度、信道、效用、接触方向与试探收益全部重算。
4. 14 个样本均通过。可见侧残差最大 $1.014\times10^{-6}$，两项规定试探均未取得正收益。4 个增量超过 $10^{-7}$，最大为 0.000677。高精度与双精度对效用增量的最大差为 $3.04\times10^{-13}$ 以内。[机械限位表](resolved.csv)同时保留了普通残差。设置 2 的第 59 个样本距离限位仅 $4.44\times10^{-15}$ 弧度。将控制落在限位后，可见侧残差从 0.9124 降至 $3.08\times10^{-8}$，普通残差仍为 0.8697。

The two numerical tests require a side-specific residual at most $10^{-5}$ and neither finite perturbation to increase the utility by more than $10^{-6}$. They cannot exclude an improvement along an untested direction or across several visibility switches. The tiny positive overlap threshold only protects a normalized computation. A service requirement must be enforced [explicitly](../../service/README.md).

## Reproduce

In this folder, using the [repository environment](../../../../RUN.md), use a fresh directory for all outputs. The distributed receiving records under `../exchange/` and `../results/` supply the initial conditions. This is a separate branch from the eight exchange rounds. A new run of those rounds does not change the starting states here. No earlier plot is read.

```sh
python -B inspect_angles.py
python -B escape.py trial/states.json
python -B recheck.py --new trial
python -B active_box.py --new trial
python -B box_report.py --new trial
```

Without `--new` the last three commands compare against the distributed states and records. In particular, `active_box.py` checks exact equality of the stored trajectory. Near a limit, a round-off difference can change that test. Inspect the physical margins and near-tie decisions on a different numerical stack. Run `check_angles('trial',false)` and `check_angles('trial',true)` in MATLAB for the 63 and 14 states separately. The independent checks include 31 and 3 visibility contacts respectively. The [first check](native.json) and [second check](dual.json) re-evaluate physical controls. They do not independently search over poses.
