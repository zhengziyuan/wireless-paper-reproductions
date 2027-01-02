# 滑动感知 · 功率和噪声解释变化时，能否只保留一条控制指令

[功率试验](sense.md)让接收端挑选最适合当前条件的两层相位和停点。下面的扩展刻意限制控制器。发射时不能根据功率和噪声解释更换相位，九个目标的停点也需事先排好。允许每个目标有自己的停点，每个时隙考察在同一位置出现的全部回波。

## 怎样定义“最坏”

令 $z=1/\eta$，其中 $\eta$ 随发射功率和噪声解释变化。取 $p\in[15,35]$ dBm，覆盖单 PRI 假设和历史程序归一化两个范围。先分别完成各档独立求解，再将这些相位组成固定参照集。记 $y_\star(z)$ 为它们任意切换、各用户可重新选停点时，最低 SINR 的最优倒数。参照集在后续求解中保持不变。

对一套待考察的相位 $x$ 与九个停点 $s$，目标 $k$ 所见的期望回波为 $S_k=|F_{kk}|^4$，干扰为 $I_k=\sum_{\ell\ne k}|F_{k\ell}|^4$。两个下标分别表示时隙与目标。定义最坏相对损失

$$
L(x,s)=10\log_{10}\left[\max_{z,k}
\frac{z+I_k(x,s_k)}{S_k(x,s_k)y_\star(z)}\right].
$$

损失越小越好。不同的噪声解释只在各自的归一化下同参考值比较。这里不需要猜两种解释各自的概率。参照值来自有限套指令，允许新解超过参照值。它与任意相位所能达到的全局最优值之间仍有未知差距。

## 从连续区间缩到有限条件

参照包络的每一段都能写成 $y_\star(z)=az+b>0$。给定相位和停点后，分子是仿射函数。因此比值的导数符号在每段内部不变，只需比较分界点。对既定的 $x$，不同目标的停点可分开选择，

$$
\min_s\max_{k,z} \frac{z+I_{k,s_k}}{S_{k,s_k}y_\star(z)}
=\max_k\min_j\max_{z\in\mathcal B}
  \frac{z+I_{kj}}{S_{kj}y_\star(z)}.
$$

$\mathcal B$ 包含两种解释的所有分界点及区间端点。每个目标只需遍历 25 个停点。选定之后不能随 $z$ 再换。

**还能不能只算两端？** 取全部分界点中最小的 $z_a$ 和最大的 $z_b$。用参照函数在这两点的值连线。若每个分界点都满足

$$
y_\star(\lambda z_a+(1-\lambda)z_b)
\ \ge\ \lambda y_\star(z_a)+(1-\lambda)y_\star(z_b),
$$

则对任意非负干扰量 $I$，都有

$$
\frac{z+I}{y_\star(z)}
\le
\frac{\lambda(z_a+I)+(1-\lambda)(z_b+I)}
     {\lambda y_\star(z_a)+(1-\lambda)y_\star(z_b)}
\le\max_{q\in\{a,b\}}\frac{z_q+I}{y_\star(z_q)} .
$$

第一步利用分段仿射性，第二步是两个端点比值的加权平均。因此这个结论对新相位也成立。即使两段功率范围不相连，只需在实际区间内使用结论。`echo_step.endpoints` 对已保存的场功率作有理数检验。若改参数后弦线条件不成立，就保留对所有分界点的优化，跳过只用两端的校正。

## 先找方向，再检查原目标

从每档、每套归一化得到的相位分别开始。取自然对数后的损失项

$$
f_{kq}=\log(z_q+I_k)-2\log P_{kk}-\log y_\star(z_q),\qquad
P_{k\ell}=|F_{k\ell}|^2.
$$

[第一步](robust_echo.py)用 $\tau\log\sum_{kq}\exp(f_{kq}/\tau)$ 产生搜索方向。从 $\tau=0.05$ 开始，每次除以 4，共六档。各档调用 L-BFGS-B，最多 160 次迭代。每次返回后重新选择一次固定停点，以原始最大值决定是否保留。代码保存每个试探点是否被采用、平滑目标梯度、求解状态及迭代数。平滑目标的梯度不能直接代替最大值目标的最优性条件。

### 复场导数

某时隙内每个阵元对同一目标的贡献组成向量 $v$，$F=\sum_n v_n$。先按阵元有效相位求导，再映回两层相位。对 $P=|F|^2$ 有

$$
\nabla P=-2\operatorname{Im}(\overline F v),\qquad
\nabla^2 P=2\operatorname{Re}(vv^H)-2\operatorname{diag}(\operatorname{Re}(\overline F v)).
$$

重叠位置的有效相位为两层相位之和。若雅可比为 $B$，则梯度为 $B^\top\nabla P$，Hessian 为 $B^\top\nabla^2P B$。两层的交叉项不能省掉。干扰项中 $\nabla^2(P^2)=2\nabla P\nabla P^\top+2P\nabla^2P$。再用

$$
\nabla^2\log u=\frac{\nabla^2u}{u}-\frac{\nabla u\nabla u^\top}{u^2}
$$

就可独立构造对数损失的二阶项。程序用三条方向的中心差分同时查一阶和二阶导数。差分方向由固定随机源产生，不用于选解。

## 两端条件下怎样做精修

[校正步骤](echo_step.py)保持每个目标的位置不变。先试图让 9 个目标在 2 个端点的共 18 个约束都取等号。令 $f$ 为这 18 项，$J$ 为其雅可比，$t$ 是最大损失的自然对数值，$\mu$ 为乘子。移去第一层的公共相位自由度后，要求

$$
J^\top\mu=0,\quad \mathbf1^\top\mu=1,\quad
f=t\mathbf1,\quad\mu\ge0.
$$

先用最多 16 次阻尼牛顿更新求前三个等式，同时保留候选的原始物理得分。等式过关后另查乘子符号、17 条差分约束的秩及加权 Hessian 在切空间内的最小特征值。若出现负曲率，牛顿方程的小残差仍不足以说明达到了局部最小值。

若数值条件不足，则从平滑步骤保留的相位重新开始。把 17 个损失差恢复至零，在这些等式的切空间上做信赖域搜索。令 $Q$ 为切空间的标准正交基，

$$
g=Q^\top J^\top\mu,\qquad
H=Q^\top\left(\sum_{kq}\mu_{kq}\nabla^2 f_{kq}\right)Q.
$$

每轮求解 $\min_{\|d\|\le\Delta}g^\top d+\tfrac12 d^\top H d$。程序在特征坐标中查找非负移位，遇到负曲率也允许走向信赖域边界。移动后先恢复差分等式，实际减少量超过预测减少量的 5% 才接收。最多作 48 次试探，达到步长或舍入极限时保留对应原因。若等式恢复失败，或出现秩亏，记录该状态并保留早先的可行解。

所有输出仍须对原有**全部分界点**打分。选择解时比较真实损失。`first_order` 要求方程残差小于 $10^{-8}$、所有乘子大于 $10^{-8}$ 且差分雅可比最小奇异值大于 $10^{-8}$。`positive_tangent` 还要求约化 Hessian 最小特征值大于 $10^{-9}$。这里报告的是固定停点、给定参照模型下的数值诊断。不能由此推断任意相位与所有组合停点下的全局最优性。

## 查阅记录

运行 `python -B variations/run.py sense --output new-sense`，然后打开 `new-sense/sense.json`。`payload.evidence.robust` 中的 `fixed_reference` 是各输入指令先选好停点后不再更换时的结果。`trials` 依次保留平滑、端点校正和有需要时的信赖域搜索。`final` 只指向一个实际候选。`by_law` 给出两种解释的最坏功率和目标。下标从 0 开始。几乎并列的目标可能因浮点误差互换编号。

**English.** A single pair of phase vectors and nine fixed stops must work over a continuum of powers under two alternative noise conventions. The comparison set is fixed before the robust optimization. A chord check can reduce the continuum to two endpoints for every control. The refinement tests the active equations and constrained curvature, with a trust-region fallback. All candidates are scored again on the entire piecewise reference.
