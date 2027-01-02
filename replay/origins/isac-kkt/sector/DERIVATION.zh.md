# 从两个方向到两片角窗

[实验配置和重算入口](README.md) · [原目标与联合导数](../theory/README.md) · [英文推导](METHOD.md)

原通感实验在一张方向网格上衡量方向图。这里另问一个实际问题。若要求覆盖两个连续角窗，在保持相同机械姿态、反射相位、用户信干噪比下限与两处原网格标记方向的照射功率下限时，光靠调整发射波束能做到什么程度？

## C1　保持物理单位，再选择误差度量

用 $a,e$ 表示方位角与仰角。在一整圈方位和 $-45^\circ\le e\le 45^\circ$ 上，积分元是 $d\omega=da\,d(\sin e)$。目标指示函数 $D$ 在两个角窗内取 1，其余取 0。两个角窗的方位角和仰角分别为 $[18^\circ,36^\circ]\times[18^\circ,36^\circ]$ 与 $[126^\circ,144^\circ]\times[0^\circ,18^\circ]$。设目标面积 $A=\int D^2d\omega$，整带面积 $\Omega=\int d\omega$。输入取[首次联合选择](../coordinates.csv)的设置 42–47，未加接收档补算。两个照射约束仍用原网格上标记的 $(36^\circ,27^\circ)$ 和 $(144^\circ,9^\circ)$。两点都在相应窗口的方位上边界。

将发射阵列与反射面的相干场合成一列 $f(u)$，$u$ 为观察方向。记 $F(u)=f(u)f(u)^H$，$S=WW^H$，$\langle G,H\rangle=\operatorname{Re}\operatorname{tr}(G^HH)$。在本组 30 dBm 的实验中按瓦计量，$\operatorname{tr}S=1$。独立数据流和感知流的功率相加，得到 $P(u)=\langle F(u),S\rangle$。归一化图形误差为

$$
E(S)=\min_{\tau\ge0}\frac1A\int(\tau P-D)^2\,d\omega
=1-\frac{(\int DP\,d\omega)^2}{A\int P^2\,d\omega}.
$$

相邻采样点之间仍可能有细干涉条纹。两阵面中心相距百个波长，原来 66 个方向的误差与整片区域的加权误差可以相差很大。对同一批双旋转状态，前者平均为 0.22864，后者为 0.86784。还没换波束，评分就已经变了。

## C2　把拟合尺度吸收到三个协方差块

对任意四阶厄米矩阵，依次取实对角线和上三角实、虚部，后两组乘 $\sqrt{2}$，组成 16 维实向量。记此操作为 $\mathcal V$。它保持实 Frobenius 内积。令 $a(u)=\mathcal V(F(u))$，累计角向矩

$$
M=\int a(u)a(u)^{\mathsf T}\,d\omega,\qquad
b=\int D(u)a(u)\,d\omega,\qquad C=\int F(u)\,d\omega .
$$

用三个半正定矩阵 $X_1,X_2,X_s$ 表示已乘 $\tau$ 的两组通信协方差与感知协方差。令 $Z=X_1+X_2+X_s$，$z=\mathcal V(Z)$。当 $\tau=\operatorname{tr}Z>0$ 时，按 $S=Z/\tau$ 就能还原物理总协方差。将积分展开，目标是

$$
f(z)=1+\frac{z^{\mathsf T}Mz-2b^{\mathsf T}z}{A}.
$$

因 $M$ 是一组非负加权外积之和，二次式为凸函数。方向点数只影响首次累计角向矩的计算量。每次选候选波束无需再逐方向求和。

记 $h_i$ 为第 $i$ 个用户的信道，$H_i=h_i h_i^H$，原 SINR 为 $\gamma_i$，噪声功率为 $\sigma^2$。将有用功率和总接收功率分开，感知流也对用户造成干扰。设 $p_j$ 为原设计在第 $j$ 个标记方向上的实际功率。需要的四条不等式是

$$
\begin{aligned}
\langle H_i,X_i\rangle
&\ge \frac{\gamma_i}{1+\gamma_i}
\big(\langle H_i,Z\rangle+\sigma^2\operatorname{tr}Z\big),\\
\langle F_j,Z\rangle&\ge p_j\operatorname{tr}Z .
\end{aligned}
$$

噪声是固定的。上式出现迹，是因为把分子与分母同时乘了拟合尺度。实际验收仍用还原波束后的瓦数与信干噪比。[程序](covariance.py)把每个厄米锥转成八阶实对称锥。求解器只提供候选。

## C3　为何能还原到两条通信流

令 $s_i=h_i^HX_ih_i$。若 $s_i>0$，取 $v_i=X_ih_i/\sqrt{s_i}$，否则取零。对任意向量 $u$，半正定内积下的 Cauchy–Schwarz 不等式给出

$$
|u^HX_i h_i|^2\le (u^HX_i u)s_i .
$$

故 $v_iv_i^H\preceq X_i$，且 $|h_i^Hv_i|^2=s_i$。将半正定余量 $Z-\sum_i v_iv_i^H$ 分解为至多四个秩一项即可装入四条感知流。把这些列与两条通信列拼在一起，除以 $\sqrt{\tau}$。总协方差和每名用户的有用功率都得到保留，因而多流总干扰也得到保留。若硬件限制感知流数或各流的干扰计分方式改变，此恢复论证需要重新检查。

## C4　给有限积分问题的最小误差作下界

三个协方差向量堆成 $x$，服务不等式按行归一化后写成 $Lx\ge0$。优化变量的约束是齐次的，所以在非零最优点处，沿 $x$ 的径向导数为零。令 $t=\sqrt{z^{\mathsf T}Mz/A}$，有

$$
b^{\mathsf T}z=At^2,\qquad f_*=1-t^2.
$$

零最优点也满足这两个等式。整片角带上的 $C,M$ 由同一组正权重积分节点给出，且 $C$ 的最小特征值为正。对这些节点的功率应用 Cauchy–Schwarz，得到

$$
\lambda_{\min}(C)\operatorname{tr}Z
\le\langle C,Z\rangle\le \sqrt{\Omega A}\,t.
$$

另一方面，$At^2\le \lambda_{\max}(M)\|Z\|_F^2$，而半正定矩阵的 Frobenius 范数不超过迹。这样得到两个尺度常数

$$
F_0=\sqrt{A/\lambda_{\max}(M)},\quad B=\sqrt{\Omega A}/\lambda_{\min}(C),
\qquad F_0t\le\operatorname{tr}Z\le Bt .
$$

用任意测试向量 $v$ 和非负乘子 $y$。令 $g=2(Mv-b)/A$，$d=v^{\mathsf T}Mv/A$，并将 $g$ 减去 $L^{\mathsf T}y$ 的各对应块，按 $\mathcal V^{-1}$ 还原为三个矩阵 $Y_i$。由 $Lx\ge0$ 以及 $M$ 半正定，在最优点有

$$
\begin{aligned}
\sum_i\langle Y_i,X_i\rangle
&=2(v^{\mathsf T}Mz-b^{\mathsf T}z)/A-y^{\mathsf T}Lx\\
&\le 2t(\sqrt d-t).
\end{aligned}
$$

取 $\lambda$ 为所有 $Y_i$ 的最小特征值中的最小值，$\mu$ 为所有 $C^{-1/2}Y_i C^{-1/2}$ 的相应最小值。上式左端分别不小于 $\lambda\operatorname{tr}Z$ 和 $\mu\langle C,Z\rangle$。代入上下界时，必须根据特征值的正负选择方向。设

$$
k=\min\{\max(-\lambda B,-\lambda F_0),\ \max(0,-\mu)\sqrt{\Omega A}\}.
$$

于是 $-kt\le2t(\sqrt d-t)$。当 $t>0$ 时约去 $t$，再把零情形纳入，得到

$$
t\le\max(0,\sqrt d+k/2),\qquad
f_*\ge 1-\big[\max(0,\sqrt d+k/2)\big]^2.
$$

这样可以接收不完全满足对偶锥条件的候选，同时把负特征值造成的影响计入下界。[支撑程序](support.py)还对特征值扣除向下的浮点余量。测试向量可来自任意方向，与用于验收的实际波束无须相同。目标窗积分与全带积分分开取点，不能仅凭连续积分中的不等式就把离散下界截到零。

## C5　用实际波束给上界

任何重新验收通过的物理波束都给出可行上界。第一版容许相对服务余量低至 $-10^{-8}$，600 组里有 130 组出现微小负值。修订版以归一化后的实际余量判定，先沿功率球面的切向作调整，必要时直接修正复波束。将原设计纳入候选，逐项检查两名用户和两个标记方向。

[逐项记录](checked.csv)中有 59 个设计沿用原波束。600 组的最大上下界差为 $5.09\times10^{-7}$。这是固定离散积分、固定阵面条件下的数值检验。积分阶数的改变、机械安装重新设计、波束模型改变、目标从点到面的转换都会影响解释。上下界差也没有包括这些条件改变所造成的误差。


## C6　三条具体记录怎样读

在[区间表](certificates/bounds.csv)里按配置编号 `id` 和信道编号 `seed` 取行。`combined` 是校正后较强的误差下界，`upper` 来自物理验收通过的实际波束。两者相减就是 `strict_gap`。数值越小的误差越好。初次求解的区间宽度保存在 `prior`。

| 配置与信道 | 初次区间宽度 | 修订宽度 | 实际处理 |
| --- | --- | --- | --- |
| 42，52 | $2.98\times10^{-7}$ | $3.91\times10^{-12}$ | 保留参考波束 |
| 44，57 | $3.97\times10^{-3}$ | $2.02\times10^{-8}$ | 直接优化复波束 |
| 44，48 | $5.09\times10^{-7}$ | $5.09\times10^{-7}$ | 已满足要求 |

配置 42，信道 52 的初次余量为 $-6.08\times10^{-9}$。双旋转的原波束在两个窗口内投送的功率很弱，拟合误差约为 1。换回参考波束后，最小余量为零，重新校正对偶下界后，上下界非常接近。这只能说明在给定姿态和门限下，重做波束也很难改善区域覆盖。

配置 44 为基站可转、没有反射面的对照。信道 57 的旧区间最宽。改用直接复波束搜索后，发射矩阵使误差从 0.999580000 降至 0.999578189，相对原误差的变化很小。新的下界为 0.999578168。区间缩短了近二十万倍，实际服务并没有同比提升。信道 48 的波束已通过检查，仍保留本批最大剩余间隙。

打开 [MATLAB 独立计算](check_interval.m)，用 `check_interval(250,260,true)` 可以重新积分配置 44 的第 51 至 60 条信道。位置下标从零开始，信道编号从一开始，右端不含。将输出与[独立检查记录](support-native)中的同一行比较。所有归一化服务余量的最小值在这次修订的 Python 和 MATLAB 全样本复核中均为零。

