# 有限孔径的联合上界和低成本阵形构造

## C1　为什么还要一个上界

A7–A10 可以给定阵形算出遍历和速率。B6–B7 能回答另一件事，即同一组用户和运动范围内，换一个阵形最多还能改善多少。B7 的几何信息按方向对分别使用。若射线很近，几对方向可能要求天线分别挤在不同角点。此时逐对的最有利几何难以同时实现。

下面把这种冲突写进一个共同的位置函数。先建立每个用户消去干扰后的信道增益上界，再在取空间最大值之前把多个用户加起来。它也给出一个廉价的布阵准则。推导和算法属于复现时增加的分析。只讨论给定慢时标几何、完美瞬时信道信息、每流等功率的列归一迫零（ZF）。快时标预编码随信道变，位置和比较用的系数在本次散射实现之前固定。这里不限制均值矩阵的秩。

## C2　用其他用户的均值预测目标列

令 $N\ge M\ge1$，$d=N-M+1$，$X=\mu+Z$，$\mu=\sqrt\kappa A$，$|A_{nj}|=1$。$Z$ 各元素为独立同分布圆对称标准复高斯，每个实、虚部方差均为 $1/2$。用户 $i$ 的列记 $X_i$，删除该列的矩阵记 $X_-$，均值同理。$P$ 为 $X_-$ 列空间正交补的投影。给定阵形，$X$ 几乎必然满列秩，由 Schur 补得

$$
W_i=\frac{1}{[(X^H X)^{-1}]_{ii}}=\|PX_i\|^2,\qquad
W_i\mid X_- \sim \Gamma_{\mathbb C}(d,L),\qquad L=\|P\mu_i\|^2.
$$

这里 $U\le_{\rm st}V$ 指每个阈值上 $U$ 的右尾概率都不超过 $V$ 的右尾概率。约定 $\Gamma_{\mathbb C}(k,b)$ 为单位方差、均值向量模平方为 $b$ 的 $k$ 维复高斯的模平方，等价于 $J\sim{\rm Pois}(b)$ 后抽 $\Gamma(k+J,1)$，后者第二参数为尺度。非中心性增大可用泊松增量及独立指数增量耦合，所以条件核有随机单调性。

$a\in\mathbb C^{M-1}$ 对本次所有散射固定，$\tau=\|a\|^2$。先设 $\tau>0$，选 $[Q,a/\sqrt\tau]$ 酉，$T$ 为 $X_-Q$ 列空间正交补投影。$Z_-Q$ 与 $Z_-a$ 独立，故 $T$ 秩 $d+1$ 且独立于 $X_-a$。在 $T$ 的像空间取正交标架，$h=TX_-a$ 在该空间条件协方差为 $\tau I$，几乎必然非零，并且

$$
P=T-\frac{hh^H}{h^Hh},\qquad
L=\|P(\mu_i-X_-a)\|^2\le\|T(\mu_i-X_-a)\|^2.
$$

定义 $\delta^2\ge\|\mu_i-\mu_-a\|^2$。给定 $T$，右端是 $\tau\Gamma_{\mathbb C}(d+1,\|T(\mu_i-\mu_-a)\|^2/\tau)$，故 $L\le_{\rm st}\tau\Gamma_{\mathbb C}(d+1,\delta^2/\tau)$。先用上段的单调核替换 $L$ 得到 $W_i\le_{\rm st}V$，再算出 $V$ 的分布。令 $v=1+\tau$，$D=1+vs$，$s\ge0$，则

$$
\begin{aligned}
{\mathbb E} e^{-sV}
&=(1+s)^{-d}
  \left(1+\frac{\tau s}{1+s}\right)^{-d-1}
  e^{-s\delta^2/D}\\
&=(1+s)D^{-d-1}e^{-s\delta^2/D}\\
&=\left(\frac{1}{v}D^{-d}+\frac{\tau}{v}D^{-d-1}\right)e^{-s\delta^2/D}.
\end{aligned}
$$

所以以概率 $1/v,\tau/v$ 分别取 $k=d,d+1$，再抽 $v\Gamma_{\mathbb C}(k,\delta^2/v)$。这里是分布的混合。拉普拉斯变换用于鉴别分布，单独比较两个变换不足以证明一阶随机序。

$a=0$ 时直接用 $L\le\|\mu_i\|^2=N\kappa$，可取 $v=1,\delta^2=N\kappa$。$M=1$ 只有这个选择且取等，$M=2$ 的 $Q$ 为空，$T=I$。$d=1$ 的速率和能量论证仍然成立，逆能量均值可能发散。若在瞬时散射上找阵形、系数或功率，应重新证明所需独立性。不同用户可各取一套系数做边际期望上界，不能据此拼接出独立的联合随机向量。相关、非圆、异方差或带误差的信道估计需另立模型。

## C3　投影到随机直线外的尾概率

主试验采用以下更紧且计算更简单的结果

$$
\boxed{\quad
L\le_{\rm st}\tau\Gamma_{\mathbb C}(d,\delta^2/\tau),\qquad
W_i\le_{\rm st}v\Gamma_{\mathbb C}(d,\delta^2/v).
\quad}
$$

第一式只写 $\tau>0$，第二式在 $\tau=0$ 也成立。第一式须用一阶随机支配证明，不能在逐样本投影不等式中直接将 $d+1$ 改为 $d$。第二式由第一式及同一单调核推出。取两个独立 $d$ 维标准复高斯 $Z_1,Z_2$ 和模平方为 $\delta^2$ 的常向量 $e$，以加强后的随机上界代入条件核，所得变量恰可写为 $\|Z_1+\sqrt\tau Z_2+e\|^2$。与上一节的 $V$ 相比，删掉了概率 $\tau/v$ 的额外尺度为 $v$ 的指数增量，平均能量上界降低 $\tau$。

### 投影降维引理

给定 $T$，在其 $d+1$ 维像空间中令 $m=T\mu_i/\sqrt\tau$，$u=T\mu_-a/\sqrt\tau$。$h/\sqrt\tau=u+Z_0$，$Z_0$ 为标准复高斯。只需证明任意固定 $m,u$ 满足

$$
\big\|\Pi_{(u+Z_0)^\perp}m\big\|^2
\le_{\rm st}\Gamma_{\mathbb C}(d,\|m-u\|^2).
$$

若 $m=0$ 直接成立。否则酉旋转至 $m=r e_1$，$r=\|m\|>0$。记 $b=|u_1|$，$\alpha=\sum_{j=2}^{d+1}|u_j|^2$。左端等分布于

$$
r^2\frac{Y}{Y+Z'},\qquad
Y\sim\Gamma_{\mathbb C}(d,\alpha),\quad Z'\sim\Gamma_{\mathbb C}(1,b^2),
$$

其中 $Y,Z'$ 独立。用独立 $J\sim{\rm Pois}(\alpha)$ 和 $K\sim{\rm Pois}(b^2)$ 表示两项非中心性。给定 $J,K$，比值服从 $\mathrm{Beta}(n,K+1)$，$n=d+J$。下节证明对每个固定整数 $n\ge1$，混合掉 $K$ 后有

$$
r^2{\rm Beta}(n,K+1)\le_{\rm st}\Gamma_{\mathbb C}(n,(r-b)^2).
$$

再混合掉 $J$，两次泊松相加，右侧变为 $\Gamma_{\mathbb C}(d,\alpha+(r-b)^2)$。因 $\alpha+(r-b)^2\le\|m-u\|^2$，引理即得。最后乘回 $\tau$，再用 $\tau\|m-u\|^2\le\delta^2$，解除 $T$ 的条件。

## C4　标量尾概率比较的正交展开证明

只需检查 $0<y<r^2$，其余阈值显然。令 $\rho=\sqrt y/r$，$B=1-\rho^2$，$\varepsilon=r-b$，注意 $\varepsilon$ 可负。给定 $K$，左侧超过 $y$ 的概率为

$$
B^{K+1}\sum_{\ell=0}^{n-1}\binom{K+\ell}{\ell}\rho^{2\ell}.
$$

这是整数形状 Beta 的尾和，直接对 $\rho^2$ 求导可验。用 $B^K$ 加权泊松分布后，其参数变为 $Bb^2$，同时出现因子 $e^{-\rho^2 b^2}$。设 $K'\sim{\rm Pois}(Bb^2)$，则 $(K'+\ell)!/K'!$ 是 $\Gamma(1+K',1)$ 的 $\ell$ 阶矩。令 $G\sim\mathcal{CN}(0,1)$，得左侧变量混合掉 $K$ 后的生存函数

$$
S_L=B e^{-\rho^2 b^2}
\sum_{\ell=0}^{n-1}\frac{\rho^{2\ell}}{\ell!}
{\mathbb E}|\sqrt B b+G|^{2\ell}.
$$

右侧用泊松混合与整数形状 Gamma 的生存函数，

$$
S_R=e^{-y-\varepsilon^2}
\sum_{\substack{p,q\ge0\\p-q\le n-1}}
\frac{y^p\varepsilon^{2q}}{p!\,q!}.
$$

下面给出 $S_L\le S_R$ 的直接正交展开证明。令 $z,w$ 为两个独立标准复高斯，取解析函数范数 $\|f\|^2=\mathbb E|f(z,w)|^2$。单项式 $z^p w^q/\sqrt{p!q!}$ 两两正交且单位范数。整函数的范数平方等于此基底的展开系数模平方之和，可先固定半径做角度积分，再对非负项积分。取复参数 $s,t$ 并定义

$$
F_{s,t}(z,w)=\sqrt B\exp\{\rho zw+\sqrt B(sz+tw)-\rho st\}
=\sum_{\ell,k\ge0}\frac{s^\ell t^k}{\sqrt{\ell!k!}}f_{\ell k}(z,w).
$$

由于 $\rho<1$，参数在任意紧集上，积分后仍可逐项求导。使用 $\mathbb E e^{az+b'\bar z}=e^{ab'}$，先积 $z$ 再积 $w$，得到

$$
\begin{aligned}
\mathbb E F_{s,t}\overline{F_{S,T}}
&=\exp\{-\rho st-\rho\bar S\bar T+B s\bar S
       +(\rho\bar S+t)(\rho s+\bar T)\}\\
&=\exp\{s\bar S+t\bar T\}.
\end{aligned}
$$

此处大写 $S,T$ 仅是另一对积分参数。比较系数知 $f_{\ell k}$ 正交归一。展开生成函数时，每一项的 $z,w$ 指数差恒等于 $s,t$ 的指数差，即 $p-q=\ell-k$。因此所有 $\ell<n$ 的 $f_{\ell k}$ 均落在 $p-q\le n-1$ 的单项式闭包内。令 $z_0=\sqrt y$，$w_0=\varepsilon$。对该子空间的点值泛函运用 Bessel 不等式，得

$$
\sum_{\ell<n,\ k\ge0}|f_{\ell k}(z_0,w_0)|^2
\le \sum_{p-q\le n-1}\frac{|z_0|^{2p}|w_0|^{2q}}{p!\,q!}
=e^{y+\varepsilon^2}S_R.
$$

具体可把左边看作归一化单项式系数空间中，平方可和的点值向量在一组正交单位向量上的投影长度平方和。无需证明这组向量完备。

另一方面，提取 $s^\ell$ 的系数，

$$
\sum_{k\ge0}\frac{t^k}{\sqrt{k!}} f_{\ell k}(z_0,w_0)
=\frac{\sqrt B}{\sqrt{\ell!}}\exp\{\rho z_0w_0+\sqrt B t w_0\}
(\sqrt B z_0-\rho t)^\ell.
$$

令参数 $t$ 按标准复高斯测度积分模平方，配方后代入 $t=G+\sqrt B w_0$，这里 $w_0$ 为实数。因而

$$
\sum_k|f_{\ell k}(z_0,w_0)|^2
=\frac{B e^{2\rho z_0w_0+B w_0^2}}{\ell!}
{\mathbb E}|\sqrt B(z_0-\rho w_0)-\rho G|^{2\ell}.
$$

对 $\ell<n$ 求和并乘 $e^{-y-\varepsilon^2}$，利用 $z_0-\rho w_0=\rho b$ 及 $G$ 与 $-G$ 同分布，正好得到 $S_L$。证毕。

两个独立自检。$n=1$ 时 $S_L=(1-y/r^2)e^{-b^2y/r^2}$，来自单项 Beta 尾概率。取 $m=u=r e_1$，令 $r\to\infty$，则 $r^2Y/(Y+|r+G|^2)$ 几乎必然趋于 $Y\sim\Gamma(d,1)$。这解释了引理在均值完全平行且强时的紧性。有限 $r$ 的投影能量有界，不能据此声称正 $\tau$ 时的全分布取等。
## C5　把分布界变成可相加的切线

令 $z=\|\mu_i-\mu_-a\|^2$，$\beta_i=P g_i/[M(1+\kappa)]$，$g_i$ 已除以噪声功率。由 C3 和非负积分交换，对 $\beta_i>0$，

$$
\begin{aligned}
R_i&=\mathbb E\log_2(1+\beta_i W_i)\le F_i(v,z),\\
F_i(v,z)&=\frac1{\ln2}\int_0^\infty
 e^{-s/\beta_i}\big[1-D^{-d}e^{-zs/D}\big]\frac{ds}{s},
 \qquad D=1+vs,\\
\partial_z F_i&=\frac1{\ln2}\int_0^\infty e^{-s/\beta_i-zs/D}D^{-d-1}\,ds>0.
\end{aligned}
$$

最后一行再对 $z$ 求导，被积函数乘上 $-s/D$，所以固定 $v$ 时 $F_i$ 严格凹。这一步允许对任意参考值 $z_i^0\ge0$ 写出整条上界切线。取 $w_i=\partial_z F_i(v_i,z_i^0)$，即有 $R_i\le F_i(v_i,z_i^0)+w_i(z_i-z_i^0)$。零功率用户可单独记为零。

代码采用 $t=\ln(1+(dv+z)s)$ 换元，$s$ 在 $48\beta_i$ 截尾。速率漏项不超过 $e^{-48}/(48\ln2)$，导数漏项不超过 $\beta_i e^{-48}/\ln2$。积分点加倍用于检查数值稳定性。求积、线性代数和极值比较使用有限精度，未做区间外舍入。这些数值检查不能证明最后一位绝对正确。

## C6　同一个位置服务多个用户

以波长为单位，$A_{nj}=\exp(2\pi\mathrm i u_j^T x_n)$。为找一组简单的比较系数，限制系数为实数。记 $l_i$ 为第 $i$ 项是 1、其余为 $-a$ 的列，$c=N\kappa$，$v_i=l_i^T l_i$。将所有方向对 $j<k$ 的空间特征写为 $\phi_{jk}(x)=\cos(2\pi(u_j-u_k)^T x)$。对向量 $t$，令 $H(t)$ 的对角为 1，上下三角对称取 $t_{jk}$。对物理阵形，

$$
t=\frac1N\sum_{n=1}^N\phi(x_n),\qquad z_i=c\,l_i^T H(t)l_i.
$$

选一组参考矩 $t_0$ 并令 $z_i^0=c\,l_i^T H(t_0)l_i$。取用户子集 $S$，在 $S$ 内使用 C5，其余用户仍用 B7 的逐用户值 $U_i$。先合并方向相同的项，再对位置取最大值，得到

$$
\begin{aligned}
q_{jk}&=2c\sum_{i\in S}w_i l_{ji}l_{ki},\qquad f(x)=q^T\phi(x),\\
\sum_i R_i&\le\sum_{i\notin S}U_i+\sum_{i\in S} F_i(v_i,z_i^0)
      -q^T t_0+\frac{1}{N}\sum_n f(x_n).
\end{aligned}
$$

这样每个位置上有符号的交叉项可以相消。枚举五个用户的 32 个子集并取最小上界。空集自动保留原来的 B7。子集只挑选证明工具，所有五个用户始终同时传输。

### 从离散网格到连续矩形

把 $6\times4$ 矩形分成 $18\times12$ 格。直径 $\sqrt2/3<1/2$，每格至多一根天线。边界点按固定规则分到一个格，求上界时每格均取闭包。每条格边再切成六段，步长 $h=1/18$。记 $m_b$ 为格 $b$ 内含边界所有细网格节点的 $f$ 最大值，按降序排列。则

$$
\frac1N\sum_n f(x_n)
 \le \frac1N\sum_{b=1}^N m_{(b)}
 +\frac{\pi^2 h^2}{2}\sum_{j<k}|q_{jk}|\,\|u_j-u_k\|^2.
$$

一维线性插值最坏误差为 $h^2\sup|f''|/8$。两轴依次插值，第一轴的插值算子是端点凸组合，故误差至多为两轴误差之和。代入余弦二阶导数得到上式。不同格的最大值可以来自同一个共享角点，仍然只会放宽。取最大六项时保留其符号。此处细网格只用来算上界，下节给出的可行阵形另行求解。


## C7　用同一个小矩阵找参考矩和可行初值

**选择比较系数。** 由 C3 取均值，再用 Jensen 不等式。在给定阵形上允许复系数，$G=dI+\kappa A^HA$，有

$$
\mathbb E W_i\le\min_{l\,:\,l_i=1}l^H G l
 =\frac1{[G^{-1}]_{ii}},\qquad
R_i\le\log_2\!\left(1+\frac{\beta_i}{[G^{-1}]_{ii}}\right).
$$

这里 $l_i$ 暂指单个向量的第 $i$ 项。令 $Q=G^{-1}$，以 $Qe_i/Q_{ii}$ 达到最小值。验证方法是减去这个解，余量的第 $i$ 项为零，二次型中的交叉项因此消失。与 A 节按平均 Gram 近似设计的 $NI+\kappa A^HA$ 相比，本式的正则项为 $dI$。比较式的方向来自 C3，两个正则项各有推导依据，不应互换来报告性能。

**选择参考矩。** 先用 $G=dI+cH(t)$ 在 $37\times25$ 个网格点的特征凸包内做一个连续设计。每个 $1/Q_{ii}$ 是一族仿射函数的最小值，故凹。再合成递增凹函数 $\log_2(1+\beta_i\,\cdot)$ 并求和，仍凹。最小化二次型的向量唯一，代入即可求导。梯度与 C6 的 $q$ 同形，把 $w_i$ 换成

$$
\frac{1}{(\ln 2)(1/\beta_i+1/Q_{ii})}.
$$

从网格点的均匀平均出发，每步选与梯度内积最大的网格点，沿连线用 12 次二分找步长，最多 48 步。所得 $t_0$ 和列向量只用于构造 C5–C6 的切线。即使迭代提前停止，网格凸包没有覆盖全部连续位置，或者离散设计无法由六个位置实现，C6 仍成立。表中的 `discrete_gap` 只衡量该辅助问题，不能当作物理天线的最优性间隙。

**选择实际位置。** 保留复相位。若已装天线对应 $Q$，增添一行响应 $r$，由秩一逆更新，

$$
Q_{\rm new}=Q-\frac{\kappa Q r^H r Q}{1+\kappa r Q r^H},\qquad
[Q_{\rm new}]_{ii}=Q_{ii}-
   \frac{\kappa |(rQ)_i|^2}{1+\kappa r Q r^H}.
$$

对所有待选位置共用一次求逆，仅需批量计算新对角元。按上方对数分数依次添加六根天线，始终排除距离小于半波长的位置。再逐根移除并选回本轮最优位置，最多六轮。前五次添加时阵形尚未装满，此时分数只是选择规则。替换时要求分数确有提升，原位置始终是允许的选择。若网格有 $J$ 个点，一轮单根选择约需 $O(M^3+JM^2)$ 运算。逐个重建逆矩阵约需 $O(JM^3)$。

最后只从这一个阵形出发，按 A10 的物理遍历速率与梯度在连续位置内优化。用另一种积分再次计分，检查区域、最小间距和一阶残差。最大化上界本身没有下界保证，故同时保留初始化、连续改进和多起点解。对同一布局可以选择其中物理速率最大的可行解作为下界。三者均与 C6 共用信道模型、噪声、功率和窗口。

