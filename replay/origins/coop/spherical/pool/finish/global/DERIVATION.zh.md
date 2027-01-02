# AP 的联合上界能否判断单星与三星的强弱

[计算方法和数值结果](README.md) · [216 个设置](bounds.csv) · [96 对比较](pairs.csv) · [逐单元矩与定相位证明](../../../DERIVATION.zh.md)

## D9　从定相位到任意相位

[固定相位重算发射端](../../README.md)和[固定发射端重算相位](../README.md)可以帮助诊断一个局部解。本节将两者同时放开。目标是在给定的传播与统计信道假设下，给**所有相位指令及所有确定性波束**的最弱用户 SINR 一个共同上界。仍是各星独立编码、非相干功率相加。快时标匹配方向使用瞬时信道，超出这个方案类。

有限功率与保护站约束给出闭且有界的波束集合，且零波束可行。单位模相位集合紧致。由于每个分母都有正噪声下界，六个 SINR 的最小值连续，在可行集上取得最大值。

沿用 D1–D4。将直达项并入首个坐标 $x_i=[1,z_i^\mathsf T]^\mathsf T$，$|z_{im}|=1$。发射星 $j$ 至用户 $i$ 的均值为 $h_{ji}=L_{ji}x_i$，其中 $L_{ji}=[d_{ji},J_{ji}]$。记 $H_{ji}=h_{ji}h_{ji}^H$，$V_{ji}$ 为 D2 与相位无关的散射协方差。外部干扰加噪声为 $\eta_i=n_i+|g_i x_i|^2$，行向量 $g_i$ 已含高轨入射和反射路径，$n_i>0$ 包含噪声及高轨散射。可取

$$
\ell_i=n_i+\left(|g_{i0}|-\sum_{m>0}|g_{im}|\right)_+^2
\le\eta_i\le n_i+\|g_i\|_1^2=u_i .
$$

对用户 $k$ 的第 $j$ 条数据流用发射波束 $w_{jk}$。有用功率 $S_i$ 与分母 $D_i$ 分别为

$$
\begin{aligned}
 S_i&=\sum_j w_{ji}^H H_{ji} w_{ji},\\
 D_i&=\eta_i+\sum_{j,k} w_{jk}^H V_{ji}w_{jk}
       +\sum_{j,k\ne i}w_{jk}^H H_{ji}w_{jk}.
\end{aligned}
$$

选择非负、和为一的资源价格 $\rho$。令 $R_j=\rho_0\Psi_j/I_0+\rho_j I/P_j$，其中 $\Psi_j$ 是保护站的接收矩阵。每个可行解都满足 $\sum_{jk} w_{jk}^H R_j w_{jk}\le1$。

**允许用户价格随相位变化。** 对任意给定的相位组，选择正价格 $\lambda_i$，定义

$$
 B_{jk}=\sum_i\lambda_i(V_{ji}+\eta_i R_j)+\sum_{i\ne k}\lambda_i H_{ji}.
$$

若对每个 $j,k$ 都有 $\lambda_k H_{jk}\preceq U B_{jk}$，将相应二次型相加，得到

$$
 \sum_i\lambda_i S_i
 \le U\sum_{jk} w_{jk}^H B_{jk}w_{jk}
 \le U\sum_i\lambda_i D_i.
$$

第二步用了资源限制。以 $\lambda_iD_i$ 为权重的平均值不小于最小比值，故 $\min_i S_i/D_i\le U$。这里要求 $U$ 对所有相位通用。各个价格可以依相位而定，但在同一次求和里，每位用户必须始终使用同一个价格。

只要构造一个正定下界 $B_{jk}\succeq D^0_{jk}\succ0$，便可用白化后的 Cauchy–Schwarz 不等式验证逐流条件

$$
  \lambda_k h_{jk}^H (D^0_{jk})^{-1}h_{jk}\le U.
$$

下文给出三种构造。原始信道中的信号功率不再放在自己的干扰项中，因此这里直接给出 SINR 上界，不必再做 D5 的占比变换。

## D10　直接项和随外部干扰变化的价格

**保留不能消去的干扰。** 对一条链路写 $L=[d,J]$，$h=d+Jz$。任取正数 $\mu_m$。由 $d=h-\sum_m J_m z_m$，加权 Cauchy–Schwarz 不等式给出

$$
 H\succeq
 \frac{d d^H}{1+\sum_m \mu_m}-\sum_m \frac{J_m J_m^H}{\mu_m}
 =T .
$$

证明只需将两边分别用任意波束做二次型。若 $\Delta=\|d\|-\sum_m\|J_m\|>0$，程序取 $\mu_m=\|J_m\|/\Delta$，略去零列。也可以直接取 $T=0$。前一种 $T$ 可以有负特征值。后续检验正定性针对完整定价矩阵。

**固定价格法。** 选择常数 $\lambda_i$。在 $B_{jk}$ 中用 $\ell_i$ 代替 $\eta_i$，用 $T_{ji}$ 代替 $H_{ji}$，得到 $D^0_{jk}$。令 $A=L_{jk}^H (D^0_{jk})^{-1}L_{jk}$。对任意厄米矩阵 $A$，定义

$$
 P(A)=\operatorname{tr}A+\sum_{a\ne b}|A_{ab}|.
$$

由于 $x$ 每个分量的模都是一，有 $x^H A x\le P(A)$。所以取所有 $\lambda_k P(A)$ 的最大值就是一个有效上界。表中记作 `raw`。

**外部干扰归一化。** 令 $\lambda_i=t_i/\eta_i$，$t_i>0$，$\sum_i t_i=1$。资源项恰为 $R_j$。用 $H/\eta\succeq H/u\succeq T/u$，不要求 $T$ 本身半正定。此时取

$$
 D^0_{jk}=R_j+\sum_i\frac{t_i}{u_i}V_{ji}+
                  \sum_{i\ne k}\frac{t_i}{u_i}T_{ji}.
$$

得到 $A$ 后，还需要在所有 $x$ 上界定 $x^HAx/(n+|gx|^2)$，省去用户下标。先以 $b=P(A)/\ell$ 起步。设 $Z=A-bg^Hg$，若对所有单位模坐标有 $x^H Zx\le p$，令 $e=p-bn$，则

$$
 \frac{x^HAx}{\eta}
 \le b+\frac{e}{\eta}
 \le b+\max(e/\ell,e/u).
$$

保留较小的上界。五次更新中的任意一次都可以单独使用，不依赖迭代收敛。将最好的界乘 $t_k$，最后对所有流取最大。此法记作 `paid`。

**把直接项和反射项的相干性算进去。** 对 $Z$ 可直接用 $P(Z)$。后三次还尝试把 $Z$ 分块为标量 $Z_{00}$、第零列的其余部分 $c$ 和反射块 $F$。任意实向量 $y$ 只要满足 $Y=\operatorname{diag}(y)-F\succ0$，都有

$$
 \begin{aligned}
 x^H Zx
 &= Z_{00}+\sum_m y_m+2\operatorname{Re}(z^Hc)-z^HYz\\
 &\le Z_{00}+\sum_m y_m+c^H Y^{-1}c .
 \end{aligned}
$$

第二步配平方即可。程序选 $v_a=\exp(\mathrm i\arg Z_{a0})$，用 $\operatorname{Re}(\bar v\odot Zv)$ 中与反射块对应的分量作为 $y$。只有 Cholesky 检验通过才使用这个界。此步骤只收紧分数上界，无须认定 $v$ 是最优相位。

## D11　单星的相干投影

单星时一个用户的相位只需同时考虑一颗低轨卫星和外部干扰。可以除以低轨场中的一个公共因子，避免把“有用信号最强”和“作为别人的干扰最弱”同时当作可以任意取得的状态。对一个用户省略下标。令

$$
 b=d^H L,\quad
 p_m=\frac{|b_m|}{\sum_\ell |b_\ell|},\qquad
 v_m=\exp(-\mathrm i\arg b_m).
$$

只在所有 $p_m>0$ 且 $p_0>1/2$ 时采用。令 $q_m=x_m/v_m$，$a=\sum p_m q_m$。由三角不等式，$2p_0-1\le |a|\le 1$。在以下式子中，$s$ 是相干性损失量，$y$ 为归一化偏差。

$$
 y_m=\sqrt{p_m}(q_m/a-1),\qquad
 \|y\|^2=s=|a|^{-2}-1\in[0,(2p_0-1)^{-2}-1].
$$

上式来自 $\sum p_m q_m=a$ 和 $\sum p_m |q_m|^2=1$。记 $h_0=Lv,\ g_{\mathrm{ref}}=gv$。构造列向量 $E_m$ 和标量 $f_m$ 为

$$
 E_m=\frac{v_m L_m-p_m h_0}{\sqrt{p_m}},\qquad
 f_m=\frac{v_m g_m-p_m g_{\mathrm{ref}}}{\sqrt{p_m}}.
$$

代入后交叉项消去，$h/a=h_0+Ey$，$gx/a=g_{\mathrm{ref}}+fy$。因此

$$
 \frac{\eta}{|a|^2}=n(1+s)+|g_{\mathrm{ref}}+fy|^2\ge b_0+\beta s,\qquad 0\le\beta<n,
$$

$$
 b_0=\max\left\{\ell,\ n+\frac{(n-\beta)|g_{\mathrm{ref}}|^2}{n-\beta+\|f\|^2}\right\}.
$$

第一项用了 $\eta/|a|^2\ge\ell(1+s)$ 与 $\ell\ge n$。第二项来自在全复空间最小化 $(n-\beta)\|y\|^2+|g_{\mathrm{ref}}+fy|^2$。令 $C=V+b_0 R$，$F=V+\beta R$，则

$$
 \frac{V+\eta R}{|a|^2}\succeq C+sF .
$$

**将同一系数用于干扰。** 令 $\epsilon=\|F^{-1/2} E\|_2^2$ 为最大奇异值的平方。任意波束 $w$ 满足 $|w^H E y|^2\le \epsilon s\,w^H Fw$。用 $w^Hh_0=w^H(h_0+Ey)-w^HEy$ 做一次加权 Cauchy–Schwarz 估计，得到

$$
 \frac{H+V+\eta R}{|a|^2}
 \succeq C+sF+(h_0+Ey)(h_0+Ey)^H
 \succeq C+\frac{h_0h_0^H}{1+\epsilon}.
$$

若 $\epsilon=0$，反射引起的这部分偏差严格为零，最后一个不等式仍成立。这里把每个干扰用户的余量只用了一次。

## D12　覆盖从完全对齐到最坏偏转的全部状态

仍限单星。选取正常数 $\alpha_i$，设置相位相关的价格 $\lambda_i=\alpha_i/|a_i|^2$。D11 给出 $B_k\succeq D^0_k+s_k\alpha_k F_k$，其中

$$
 D^0_k=\sum_i\alpha_i C_i+
       \sum_{i\ne k}\frac{\alpha_i}{1+\epsilon_i}\,h_{0i}h_{0i}^H.
$$

这里 $s_k\alpha_k F_k$ 属于本流。它没有在干扰下界中用掉，保留下来，恰好可以限制本流偏离相干方向后的最大收益。去掉用户下标，待控制的量为

$$
 \lambda h^H B^{-1}h
 \le\alpha(h_0+Ey)^H(D^0+s\alpha F)^{-1}(h_0+Ey).
$$

将 $r=\sqrt{s}=\|y\|$ 的整个范围切成相邻的闭区间，端点为 $r_m=\sqrt{s_{\max}}\,(m/80)^2$，$m=0,\ldots,80$。每个区间 $[r_L,r_R]$ 中，逆矩阵在左端最大。令

$$
 Z=[h_0,E]^H(D^0+r_L^2\alpha F)^{-1}[h_0,E]
  =\begin{bmatrix} z_{00}&z_{10}^H\\ z_{10}&Z_{11}\end{bmatrix}.
$$

展开二次型，线性项用 Cauchy–Schwarz，二次项用最大特征值不超过 Frobenius 范数，得到全区间上界

$$
 \alpha\left(z_{00}+2 r_R\|z_{10}\|_2+r_R^2\|Z_{11}\|_F\right).
$$

取所有区间、所有流的最大值，记作 `scaled`。减小区间宽度只影响松紧。端点之间没有漏算的相位。Python 用 $D^0$ 的 Cholesky 因子白化后再对角化 $\alpha F$，在新基底上一并求出 80 个逆矩阵的作用。MATLAB 在原坐标系直接对每个左端点解方程。

## D13　如何判断两个系统的最佳可达值谁更高

**找价格。** 对 $M$ 颗卫星的一条流，先固定资源价格，记上面去掉用户价格前因子的上界为 $A_{jk}(q)$。$q$ 是 `raw` 的 $\lambda$、`paid` 的 $t$ 或 `scaled` 的 $\alpha$，均已归一化。令 $a_k(q)=\max_{1\le j\le M} A_{jk}(q)$，则共同上界为 $\max_k q_k a_k(q)$。暂时把 $a_k$ 当作常数时，最小的最大值由所有乘积相等给出。因为若 $q_k a_k\le b$，则 $1=\sum q_k\le b\sum a_k^{-1}$。所以用

$$
 q_k^{\,\mathrm{new}}=\frac{1/a_k(q)}{\sum_i1/a_i(q)}
$$

作为下一次试探，保存有效轮次中最小的上界。前两种方法最多更新 36 次，第三种最多 24 次。每一轮重新计算全部矩阵。这里不假设实际非线性映射是压缩映射，也不需要证明迭代极限。

在前两种方法中分别用原有资源价格测试 $T=0$ 和 D10 的矩阵下界，再各加一个辅助价格。辅助问题将每颗星至每位用户的反射场投影对齐到自己的直达场，用 SLSQP 寻找让最大代理分数较小的资源和用户价格。各星的代理相位可能不一致，**只取价格，再对所有相位做 D10 检验**。辅助问题没有提供可行波束。单星另用 $\beta/n\in\{0,0.25,0.6\}$ 三种分配测试 D11–D12。故需复核 $120\times6+96\times9=1\,584$ 套价格。

**比区间。** 对每个系统，以 $L$ 表示已经达到的最低保证值，$U$ 表示最好的有效上界，$\gamma^\star$ 表示最弱用户 SINR 的最大可能值。计算时将每条数据流的功率乘 $1-10^{-7}$，重新解码并核验逐星功率和保护站干扰。取该可行值与原分数乘 $1-10^{-7}$ 两者中的较小值作为 $L$。上界 $u$ 报为 $U=u+10^{-7}\max(1,u)$。对总发射预算和天线数相同的三星与单星设计，

$$
 \frac{L_{3}}{U_{1}}
 \le\frac{\gamma^\star_{3}}{\gamma^\star_{1}}
 \le\frac{U_{3}}{L_{1}}.
$$

左端大于一即可确定三星占优，右端小于一即可确定单星占优。两个已求出解的分数之比无须等于两个最优值之比。[96 个区间](pairs.csv)都满足其中一个严格条件。这个结论针对已声明的 96 对几何和 AP 类方案。它没有给出两种纬度之间的切换点，也没有要求哪一方的非凸算法达到全局最优。上述矩阵不等式是解析结论。表内数值用双精度、冗余量和跨语言复算检查，尚未把传播参数到最终比值的全部舍入误差用区间算术包住。

