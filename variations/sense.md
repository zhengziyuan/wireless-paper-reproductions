# 滑动阵面感知 · 从离散功率到连续区间

九个目标、两套噪声解释，发射功率任取 15 至 35 dBm。只在三个功率点独立做优化，就能知道这些指令在其他任意功率下哪一个更好。支撑这个结论的是回波和干扰的幂次关系。它只比较已有指令，不能保证在新功率点重新设计不会得到更优解。

~~~sh
python -B variations/run.py sense --values 25 27.5 30 --output new-sense
~~~

## 独立求解和交叉比较

[原单点](../replay/solve_one.py)设置为 30 dBm。固定层为 $20\times20$，滑动层为 $16\times16$，每轴 5 个位置。极角 $30^\circ,50^\circ,70^\circ$ 与方位角 $0^\circ,45^\circ,90^\circ$ 两两组合。改变功率时几何、相位控制结构和求解预算都不变。

每档都按[同一算法](../replay/origins/mis/sense_grid.py)生成 6,000 组候选相位。两种噪声解释共用这些候选，各自打分并选出前三组，再各加同一组解析起点继续优化。增广拉格朗日法的外内层分别限 20 和 100 步，最后的最弱目标改进限 600 步。迭代退出和乘子残差分别保存。

- `single_PRI` 暂按单个脉冲重复间隔解释，30 dBm 时的比例为 $10^{-73.88/10}$。
- `archive` 按原程序的系数还原，30 dBm 时的比例为 $(0.04\cdot 0.0016)^2/0.001$。

这些取值代表[两种归一化解释](../replay/origins/mis/ECHO_MODEL.md)，不能单凭哪条曲线高就选哪一种。两套设计都用相同的实物控制量，两种假设下均可重新评分。`direct` 只报告按当前解释和功率独立得到的解。`details.within_law` 允许从同一解释的其他功率借用指令。`best` 允许从两套解释的全部训练结果中选取。三者始终用当前解释和功率重新计算。

## 为什么中间档可以不插值

编号 $c$ 指一整套 656 个相位。发射功率为 $p$ dBm，令 $\eta=\eta_{30}10^{(p-30)/10}$，$z=1/\eta$。给定相位与停点 $j$，在方向 $k$ 逐单元求复场 $F_{ckj}$，往返功率 $S_{ckj}=|F_{ckj}|^4$。若时隙要观测第 $k$ 个目标，其他目标的同停点回波构成干扰 $I_{ckj}=\sum_{\ell\ne k} S_{c\ell j}$。于是

$$
\frac{1}{\mathrm{SINR}_{ckj}(z)}=\frac{z+I_{ckj}}{S_{ckj}}.
$$

对 $z$ 这是仿射函数。各目标分时观测，停点可单独选择。相位由所有时隙共用。令 $y_c$ 表示一套相位的最弱 SINR 的倒数，$y_\star$ 表示有限候选中的最佳值，

$$
y_c(z)=\max_k\min_j\frac{z+I_{ckj}}{S_{ckj}},\qquad
y_\star(z)=\min_c y_c(z).
$$

两个仿射片段在重叠区间内至多有一个严格交点，恒等时只留一支。依次合并，每次取较小或较大的一段，就能得到完整的分段仿射函数。[程序](sense.py)对已保存的双精度场功率用有理数求交点与比较大小。复场本身仍有浮点误差。输出的 dBm 分界点转回双精度，间隔很窄的交点读到小数点后三位时可能重合。

固定指令下，每个回波的 SINR 用 dB 表示时，对 dBm 功率的斜率为 $1/(1+\eta I)$，介于 0 和 1 之间。对于同一组候选，逐层取大或取小仍保持单调与斜率上界。因此已优化的候选全部纳入后，功率增大 1 dB，最优最弱回波最多提高 1 dB。单独优化不同功率时没有共享候选，不能直接套用这个结论。

## 只保存一套相位的代价

两种噪声解释分别计算。候选 $c$ 在功率 $p$ 的损失为 $10\log_{10}(y_c/y_\star)$。在两条曲线的每一段共同区间内，正仿射函数之比单调或恒定，故最坏损失可由所有分界点精确确定。再对两种解释取最坏情形，选该损失最小的一套相位。

`evidence.band.laws` 保存每段的相位、最弱目标、停点、直线系数和各候选最坏损失。`fixed_word` 给出选中相位在 `evidence.pool` 的下标，从 0 开始。这个比较可以随功率重选停点。`validate` 另用标准库逐单元回代 25 个位置、9 个方向的复场，再复核全部区间和用户选择。额外的行程成本、量化控制与实物测量不在本例中。

**English.** Each power uses a new optimization under both candidate noise conventions. Inverse SINR at a given stop is affine in inverse power. The code constructs the full minimax envelope for the resulting finite command set, then checks worst-case losses between sampled powers as well as at the samples. A single retained command can still change its target-specific positions.
