# 热点卫星图 10 · 给定功率能保护谁

[表 I 的 LoS 实验](../fig10/README.md)用 −3 dB 保护门限。这里额外测试 +1 和 +3 dB，量化门限提高后要付出的功率代价。

**同时保护 15 位用户，要把卫星功率从 100 W 提到多少才能满足 +3 dB？** 在这一版几何下，单靠提高功率做不到。把接收噪声降到零，最高的公共统计 SINR 仍只有约 1.86808 dB。若把问题改为同时达到 +1 dB，就可以求最低功率。本例把两个方向的计算都做一遍，并给出能验证的波束和矩阵不等式。

从仓库根目录运行。可在 10–500 W 内指定 1 至 5 个递增功率，默认中间档 77.5 W 可换成任意范围内的新值。

~~~sh
python -B variations/run.py hotspot --values 50 77.5 100 --output new-hotspot
~~~

## 先说清楚场景

[case 13](../replay/origins/hotspot/CASE13.md) 中有两种物理重建。这里用 B 的 200 mm 馈源间距、16 个馈源、1 个热点和 15 位受保护用户，卫星莱斯因子 20 dB，地面 0 dB。为给受保护用户最大的机会，暂时关闭热点流。保护链路没有 RIS 项。先关掉热点流，其他波束不变，干扰不会增加。如需用满功率，把所有保护波束按相同比例放大。有用功率和同频干扰同比增加，噪声保持不变，每人的信干噪比都不会降低。若此时仍无法接入，则加入热点流也无法满足同样的约束。正向通过只保证这 15 人能得到服务。

用 $C_i=\mathbb E[h_i^Hh_i]$ 表示第 $i$ 行信道的二阶矩，含非等方差的弥散分量，噪声功率归一化为 1。令 $v_j$ 为单位方向，$q_j$ 为总功率中的份额，$G_{ij}=v_j^H C_i v_j$。同一波束用于不同快衰落样本。这里比较的是平均信号功率与平均干扰加噪声之比，门限控制的是这个比值。对中断概率有要求时请看[单独的概率实验](../replay/origins/hotspot/RELIABILITY.md)。

## 固定功率，求能达到的最高门限

$$
\gamma_i(P)=
\frac{q_iG_{ii}}{P^{-1}+\sum_{j\ne i}q_jG_{ij}},\qquad
q_i\ge0,\qquad\sum_iq_i=1.
$$

各档先调用[保护用户求解器](../replay/origins/hotspot/protected_frontier.py)，从等权初值搜索对偶价格。按价格矩阵白化，再取最大特征向量决定发射方向，用正特征向量恢复功率比例。实际达到的最小值给出下界。用下节的价格不等式核对上界。把另一档的方向和份额保持不变，仅按目标总功率缩放，复算 15 人并保留整体最好的那一组。相同方向和份额下，每个人的比值随功率非减。若独立求解已经接近上限，复用其他档的波束就几乎无利可图。

## 固定门限，反求最低功率

设目标为线性值 $t$，第 $j$ 列发射波束为 $w_j$，包括功率。各人须满足

$$
\frac{w_i^H C_i w_i}{t}-\sum_{j\ne i}w_j^H C_i w_j\ge1.
$$

取一组非负价格 $p_i$，和为 1。把约束加权相加，再按发射流整理，得到

$$
1\le\sum_j w_j^H D_j w_j\le
\left(\max_j\lambda_{\max}(D_j)\right)\sum_j\|w_j\|^2,
\qquad D_j=(1+t^{-1})p_j C_j-\sum_i p_i C_i.
$$

这给出了对**所有方向**适用的必需功率下界。如果能找到 $L>0$ 使各矩阵 $I/L-D_j$ 都正定，则任何可行方案的功率都超过 $L$。若无噪声时公共 SINR 的上界也低于目标，就直接判定有限功率不可行。可行的情形再取某组实际方向，解

$$
\left[(1+t^{-1})\,\operatorname{diag}(G_{11},\ldots,G_{KK})-G\right]s=\mathbf1.
$$

如果 $s$ 全正，把它稍稍放大并逐人复核，$\sum_j s_j$ 就是功率上界。价格和试用方向来自当前档优化，两侧的证据可分别核对。保留历史中最大的下界和最小的上界，下一次在区间中点搜索。最多 24 步，只有当区间宽度不超过 $10^{-6}$ W 时才报告这个数值区间。内层若无法形成可行上界则继续增加试用功率。

[程序](hotspot.py)的 `validate` 只用标准库。它按复信道均值和逐馈源方差重算各列功率，手写复数 Cholesky 分解复查定价矩阵。`evidence.inverse` 中有门限、功率区间、价格、实用方向与迭代记录。这里是给定二阶矩的浮点数值验证。最后几位精度不代表天线的加工公差或实测精度。+1 dB 是便于反算的附加对照，+3 dB 也保留为通用参数对照。

**English.** The experiment removes the hotspot beam to test a necessary admission condition. It bounds common statistical SINR at each power and solves the inverse power question for two fixed thresholds. The dual matrices apply to all directions. The upper power witness uses explicit directions and nonnegative stream powers. Conclusions are conditional on the 200 mm geometry and the ratio-of-mean-powers criterion.
