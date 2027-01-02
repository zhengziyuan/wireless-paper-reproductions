# 多星多 RIS 图 4 · 换一个保护站干扰门限

**Abstract.** Each limit gets a fresh three-start AP-AO solve. For every other source limit we keep its entire six-panel command, then compare the scaled source beams with a new beam and power solution at the receiving limit. We select by the worst of all six linear SINRs. A fixed-phase price bound helps distinguish a possible phase benefit from an incomplete transmit optimization.

```sh
python -B variations/run.py coop --values 0.01 0.015 0.02 --output new-coop
```

在仓库根目录运行。可选 1–5 个不同的 $x\in[0.01,0.12]$，示例中的 0.015 位于[图 4 原网格](../replay/origins/coop/updated/clean_model.py#L41-L43)两档之间。[本模块](coop.py)只改 `Setup.limit`。$x$ 表示保护站可接受的**总干扰与噪声功率之比**。0.01 表示噪声的 1%，不是 0.01 W。令 $P_N=k_B\cdot235.3\,\mathrm K\cdot100\,\mathrm{MHz}$，所有发射流共享的干扰预算为 $xP_N$。

## 每档先独立求解

采用[六用户示例](../replay/solve_one.py#L50-L58)中 `AP-AO` 的[球面末段版本](../replay/origins/coop/propagation/wave_solve.py#L51-L70)。三星各有 $4\times4$ 根天线，每星平均发射功率上限 50 W，不能借用邻星预算。LEO 链路和 RIS 到用户的莱斯因子分别为 20 和 10 dB。六位用户各有一块 $5\times5$ 面板。长链按带符号方向余弦作一阶展开，末段逐子面取球面相位，功率增益仍按 $0.02^2\times10$ 校准。[名义几何](../replay/origins/coop/propagation/propagate.py#L35-L87)没有加入安装净空约束。保护站与第三位用户同址，独立散射，只计 LEO 直达干扰。

1. 各档重新生成信道并求无 RIS 的发射设计 `details.no_ris`。它为本档 AP-AO 提供初始波束，单列保留，不参加有面板的选优。
2. [三个相位起点](../replay/origins/coop/experiment.py#L33-L57)依次为对齐最强直达星、用 `[3460068, 1]` 和 `[3460068, 2]` 生成的均匀随机相位。都补偿末段路径差，各档使用相同规则。SINR 用统计矩计算，这三个起点没有产生三份独立信道样本。
3. [交替优化](../replay/origins/coop/angles.py#L92-L125)每轮先按当前波束更新六块相位，再解发射子问题。每块最多 3,000 步，梯度二范数阈值 $10^{-6}$。外层至多 100 轮，最弱 SINR 变化量除以前值与 $10^{-8}$ 的较大者，小于 $10^{-5}$ 时停止。`trials` 记录各起点停止与失败次数。`end_angle_grad` 是最后一次发射更新后、可选价格修正前的最大分块梯度，可能重新高于相位子问题阈值。
4. 先选 `ok` 通过的起点，同类再取最弱 SINR 最大者。若均未通过，仍记录其中分数最高的可行终点及未通过原因。[价格修正](../replay/origins/coop/propagation/wave_prices.py#L10-L79)在选定相位后进行，保留修正前的分数和价差。`direct` 是这次独立求解的最终最小值，`details.per_user` 保留其六人 SINR。所有档位完成这一步后才互相借用控制。

## 固定相位后有两种跨档试验

记来源为 $y$，接收门限为 $x$。`details.phase_rad` 按[用户次序](../replay/origins/coop/geometry.py#L8-L11)保存六组弧度，$e^{i\theta}$ 为物理反射系数的共轭。只有干扰预算变动，物理信道和相位可行域不变。每次使用同一来源的全部 150 个相位。记来源设计的各星功率为 $P_j$，总干扰比为 $G$，第 $i$ 人有用功率、SINR 分母及其中噪声加 GEO 干扰分别为 $S_i,D_i,n_i$。后面三项以噪声为单位，见[逐流计算](../replay/origins/coop/moments.py#L82-L100)。不同卫星发独立数据流，单星内的直达与反射场相干相加。

**`held` 保留波束方向。** 对所有发射向量乘 $\sqrt{s}$，功率和总干扰同乘 $s$。只在需要时回缩，不扩大原功率。令

$$
s_0=\min\left(1,\frac{x}{G},\frac{50}{\max_j P_j}\right),
\qquad
\gamma_i(s)=\frac{sS_i}{n_i+s(D_i-n_i)} .
$$

分母为零的预算比项直接略过。若 $s_0<1$，取 $s=(1-10^{-12})s_0$ 留舍入余量，否则 $s=1$。程序在接收档用实际波束重算，随后用上式核对。固定相位时外部噪声和 GEO 干扰不随 LEO 功率回缩。

**`retuned` 重定方向和功率。** 对同一组相位，把 $x$ 送进[发射问题](../replay/origins/coop/power.py#L36-L68)，重新定价、求波束和分配 18 条流的功率，不再优化相位。`coeff` 是三行六列的瓦数。设 $h_{ji},Q_{ji}$ 为均值信道与二阶矩，$\Psi_j$ 为保护站二阶矩。卫星编号从 1 起，资源价格的第 0 项对应保护站。由保存的用户价格 `t` 和资源价格 `rho` 可恢复每条流的单位方向，即对 $R_j^{-1}h_{ji}$ 归一化，其中

$$
R_j=\sum_i\frac{t_i}{n_i}Q_{ji}
+\frac{\rho_0}{x}\Psi_j+\frac{\rho_j}{50}\mathbf I .
$$

## 如何读结果

- `details.choices` 首项为 `fresh`，再按来源逐档列出 `held` 和 `retuned`。`best` 按每套完整候选的六人最小线性 SINR 取最大，精确平局取先列者。`origins[0]` 指向相位来源，`details.selected` 说明发射处理，`details.best_per_user` 给出最终六人。若只给一档，只有本档独立解。
- `upper` 是[固定相位发射问题](../replay/origins/coop/theory/README.md)的浮点价格上界 $U$。令 $v$ 为测得的最弱 SINR，`gap` 为 $(U-v)/\max(1,U)$，`certified` 表示落在 $[-10^{-9},2\times10^{-7}]$。`ok` 还要求相位子问题全部通过、外层停止且历次最大发射价差不超过 $2\times10^{-7}$。`status` 和 `lp` 分别记录发射求解状态码及分配线性规划步数。非零状态与未达阈值的结果保留供检查。
- `margin_over_fresh_upper` 用 `best` 减去本档独立解的固定相位上界。只有差值明显大于数值误差时，才有证据说明改善超过了在原相位下单独优化发射的空间。候选集包含原解且增加了搜索预算，获益不能直接归因于物理门限变化，也不能证明相位全局最优或对新信道的泛化。
- 求解时对新发射设计做[稠密矩阵回代](../replay/origins/coop/replay.py#L34-L86)，最大绝对偏差 `dense_error` 须小于 $10^{-6}$。逐星及总干扰的绝对容差分别为 $10^{-8}$ W 和 $10^{-10}$ 倍噪声。`validate` 只按记录复核价格不等式、功率、缩放、停止与选优，不重新生成信道。NumPy 的除零、无效运算与溢出按异常处理，参见[零边际的数值背景](../replay/origins/coop/guarded/README.md)。跨档发射重解若报数值异常，记录 `error` 和 `evidence.failed_retunings`，不计该项分数，独立实测的 `held` 仍可用。独立求解抛出异常、资源或回代检查失败会中止本次运行。
