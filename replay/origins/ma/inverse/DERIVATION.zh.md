# 迫零传输的精确逆矩与遍历速率

[实验与复算](README.md) · [主文的两层上界](../theory/README.md) · [逆矩和梯度](rician.py) · [速率积分](projector.py) · [正交参照和几何上界](ORTHOGONAL.zh.md)

图 5 的位置选好以后，原统计下界和重新抽样的物理和速率之间还有明显距离。究竟是位置不够好，还是下界比较松？可以把这个问题分成三步。先精确计算逆 Gram 矩阵的期望，再只保留一次 Jensen 不等式，最后直接对每一用户的速率取期望。这三步都只使用信道的统计信息。

本节是补充分析。原图保留论文采用的选位准则。下文给出一个可独立检查的推导，不主张方法的文献首创性。关于投影形式的迫零分析，也可参阅 [Siriteanu 等对秩一视距分量的研究](https://arxiv.org/abs/1507.07056)。这里允许视距均值取不同的秩，要求标准化后的散射元素独立同分布。

## A1　模型和所求量

令基站有 $N$ 根天线，服务 $M$ 名用户。把信道写成

$$
\begin{aligned}
H &= (C+Z)D=XD,\qquad C=\sqrt{\kappa}\,A,\\
D_{ii}&=\sqrt{g_i/(1+\kappa)},\qquad
Z_{ni}\ \sim\ \mathcal{CN}(0,1).
\end{aligned}
$$

$Z$ 的所有元素相互独立。每个复变量的实部和虚部方差各为 $1/2$。$A$ 的元素由慢时标位置和已知方向决定。每用户分配 $P/M$ 功率。本章的 $g_i$ 只吸收噪声归一化，等于[主章](../theory/README.md)的 $b_i$。主章另用 $g_i=P b_i$ 表示已乘总发射功率的增益。此处 $P$ 只计入下式一次。定义

$$
a=N-M,\quad d=N-M+1,\quad
\beta_i=\frac{P g_i}{M(1+\kappa)},\quad
T_i=\frac{1}{[(X^{\mathrm H}X)^{-1}]_{ii}} .
$$

当 $N\ge M$ 时，$X$ 几乎必然满列秩。迫零方向单位化，用户速率为 $\log_2(1+\beta_i T_i)$。由分块求逆，若 $Q_i$ 投影到其余随机列张成空间的正交补，则 $T_i=x_i^{\mathrm H}Q_i x_i$，投影秩为 $d$。只要 $a>0$，逆矩存在。记

$$
B_*=\mathbb E[(X^{\mathrm H}X)^{-1}],\qquad
L_*=\sum_i\log_2(1+\beta_i/[B_*]_{ii}).
$$

因为 $u\mapsto\log_2(1+\beta_i/u)$ 在正实轴上既凸又递减，得到

$$
\mathbb E R_{\rm ZF}\ \ge\ L_*\ \ge\ L_1\ \ge\ L_0 .
$$

$L_1,L_0$ 是主文第 3 节的两个上界 $B_1,B_0$ 给出的速率下界，那里还要把用户尺度放入逆矩阵。本节直接把相同尺度放进 $\beta_i$。只凭 $B_*$ 仍不能将最左边的不等式改写成等号。最左项在 A6–A8 单独计算。

## A2　随机体积的一个恒等式

先取任意 $b\times p$ 矩阵 $Y=D_0+W$，$b\ge p$，$W$ 是独立标准复高斯。令 $e_k$ 表示全部 $k$ 阶主子式的和，$e_0=1$。则

$$
\mathbb E\det(Y^{\mathrm H}Y)=
\sum_{k=0}^p\frac{(b-k)!}{(b-p)!}\,e_k(D_0^{\mathrm H}D_0).
$$

证明可从列向量张成的平行多面体入手。Gram 行列式是外积模长的平方。依次将每一列展开为均值列加中心高斯列。两个不同列选择之间的交叉项，总有一列中心随机量只出现一次，条件期望为零。对固定均值列集合 $J$，其 $k$ 列的初始体积平方为对应 Gram 主子式。每增加一列独立标准高斯，条件期望乘上现有列空间的余维。依次乘以 $b-k,b-k-1,\ldots,b-p+1$。均值列线性相关时，初始体积为零，该项也为零。按 $J$ 求和即得结论。

## A3　把随机投影化成单纯形积分

令 $C^{\mathrm H}C=V\operatorname{diag}(\delta_1,\ldots,\delta_M)V^{\mathrm H}$。散射的双侧酉不变性允许把均值旋转到长方形对角形式。旋转后同时给一行和相应列赋相反相位，不改变均值和概率分布。逆 Gram 的非对角元会获得相位因子，故其期望为零。下面仅需求旋转后第 $i$ 个对角元。在 A6 求速率时则保留物理用户基底。

删去旋转后矩阵的第 $i$ 列。再取出其第 $i$ 行 $g^{\mathrm H}$，其余部分记作 $Y$，令 $G=Y^{\mathrm H}Y$。此时 $g$ 是独立中心高斯向量，$Y$ 的行列数为 $b=N-1$ 和 $p=M-1$，其均值的 Gram 为 $\Delta=\operatorname{diag}(\delta_j)_{j\ne i}$。由秩一逆公式，

$$
q=e_i^{\mathrm H}Q_i e_i=(1+g^{\mathrm H}G^{-1}g)^{-1}.
$$

给定其余列，目标列的投影为 $d$ 维标准散射加非中心均值，均值模平方为 $\delta_i q$。投影能量的拉普拉斯变换为 $(1+s)^{-d}\exp[-\delta_i q s/(1+s)]$。把该式在 $s\ge0$ 上积分并代换 $t=1/(1+s)$，得到条件逆矩

$$
F_d(\delta_i q)=\int_0^1 t^{a-1}\exp[-\delta_i q(1-t)]\,dt .
$$

对 $g$ 做复线性换元 $g=G^{1/2}u$。实雅可比为 $\det G$，同时 $q=(1+u^{\mathrm H}u)^{-1}$。记 $R=I+uu^{\mathrm H}$，则 $R^{-1}=I-quu^{\mathrm H}$。高斯密度中多出的因子为 $\exp(-u^{\mathrm H}Gu)$。配方后，变换矩阵 $Y R^{1/2}$ 的散射恢复为单位协方差，均值为原均值右乘 $R^{-1/2}$。密度外提的常数为

$$
\det(R)^{-b}\exp[-\operatorname{tr}\Delta(I-R^{-1})]
=q^b\exp\left(-\sum_{j\ne i}\delta_j x_j\right),
\qquad x_j=q|u_j|^2 .
$$

$\det G$ 再贡献 $q$ 和变换后的 Gram 行列式。对后者用 A2。求 $e_k$ 时可将 $R^{-1/2}\Delta R^{-1/2}$ 换成同谱的 $\Delta^{1/2}R^{-1}\Delta^{1/2}$。矩阵行列式引理给出主子式

$$
\delta_J\left(1-\sum_{j\in J}x_j\right),\qquad
\delta_J=\prod_{j\in J}\delta_j,\quad \delta_{\varnothing}=1 .
$$

对各坐标的辐角积分，$\pi^{-p}\,du$ 化为 $\prod_j d|u_j|^2$。由 $|u_j|^2=x_j/q$ 和 $q=1-\sum_{j\ne i}x_j$，逆雅可比是 $q^{-p-1}$。现有幂次合为 $q^{b-p}=q^a$。最后在 $F_d$ 中令 $x_i=q(1-t)$，此幂恰与换元后的分母抵消。


## A4　精确逆矩和实现方法

令 $\mathcal S=\{x\ge0:\sum_jx_j\le1\}$。以如下非归一化测度定义三个积分

$$
\begin{aligned}
d\nu(x)&=(1-\mathbf1^{\mathsf T}x)^{a-1}
                   \exp(-\delta^{\mathsf T}x)\,dx,\\
I&=\int_{\mathcal S}d\nu,\quad
H_j=\int_{\mathcal S}x_j\,d\nu,\quad
B_{jk}=\int_{\mathcal S}x_jx_k\,d\nu.
\end{aligned}
$$

这里 $B_{jk}$ 是积分记号，和原用户基底下的矩阵 $B_*$ 不同。由 A3 可直接读出

$$
\begin{aligned}
m_i&=\sum_{J\subseteq\{1,\ldots,M\}\setminus\{i\}}
 \frac{(N-1-|J|)!}{a!}\,\delta_J
 \left(I-\sum_{j\in J}H_j\right),\\
B_*&=V\operatorname{diag}(m_i)V^{\mathrm H}.
\end{aligned}
$$

这对任意秩的确定性均值都成立。若 $\delta=0$，只剩空集，$I=(a-1)!/(N-1)!$，得到 $m_i=1/a$。若只有一个 $\delta_i$ 非零，该方向的结果为 $(N-1)F_N(\delta_i)/a$，其余为 $1/a$，符合主文中的秩一等式。单用户直接退化为 $F_N$。

为避免在近重根处分母相减，设 $D(\lambda)$ 为上双对角矩阵，主对角为 $-\lambda_j$，上副对角为 1。其指数矩阵的右上角给出单纯形积分

$$
\mathcal I(\lambda)
=[\exp D(\lambda)]_{1r}
=\int_{\substack{z_j\ge0\\ \sum_j z_j=1}}
 e^{-\sum_j\lambda_j z_j}\,dz_1\cdots dz_{r-1}.
$$

右式使用前 $r-1$ 个坐标的普通体积。对角元对应一项指数，依次多走一列就是对时间做一次卷积，反复积分到总时间 1 得到上式。若一个节点重复 $k+1$ 次，合并这些变量会额外给出 $z^k/k!$。所以计算 $I$ 用全部 $\delta_j$ 和 $a$ 个零节点，再乘 $(a-1)!$。求 $H_j$ 或 $B_{jk}$ 时再重复对应节点。当 $j=k$ 需要再乘 2。

程序在上副对角使用 $1+\lambda_j$，结果再除以它们的乘积。加上标量平移后矩阵各项非负，缩小时间步直到矩阵行和不超过 $1/4$，用 Taylor 级数和连续平方算指数。每次平方都直接重设解析对角线。整个计算只涉及小矩阵，子集枚举的代价则随用户数指数增长。这里的适用规模是论文中的小用户组。

## A5　用于连续选位的梯度

对谱值求导有 $\partial_\ell I=-H_\ell$ 和 $\partial_\ell H_j=-B_{j\ell}$。对 $\delta_J$ 取偏导只需在 $\ell\in J$ 时删去这一因子，不必除以可能为零的 $\delta_\ell$。这样即可构造 $J_{i\ell}=\partial_\ell m_i$，包括零特征值处的解析延拓。

令 $S=C^{\mathrm H}C$。对 Hermitian 扰动 $E$ 写 $\widetilde E=V^{\mathrm H}EV$。先考虑互异特征值，微分 $S V=V\operatorname{diag}(\delta)$ 可得

$$
\begin{aligned}
[V^{\mathrm H}(dB_*)V]_{ii}&=\sum_\ell J_{i\ell}\widetilde E_{\ell\ell},\\
[V^{\mathrm H}(dB_*)V]_{ij}&=K_{ij}\widetilde E_{ij},\qquad
K_{ij}=\frac{m_i-m_j}{\delta_i-\delta_j},\quad i\ne j .
\end{aligned}
$$

这里不能简单把接近重复的两根直接相减。固定 $x_i+x_j$，沿增加 $x_i$、减少 $x_j$ 的方向对 $x_i x_j\exp(-\delta^{\mathsf T}x)$ 分部积分，两端均为零。于是

$$
H_j-H_i=(\delta_i-\delta_j)B_{ij}.
$$

在 A4 的差中消掉共同子集。对不含 $i,j$ 的每个 $J$，记 $U_J=I-\sum_{k\in J}H_k$。剩余两项的因子为 $\delta_j(U_J-H_j)-\delta_i(U_J-H_i)$。用上面的恒等式消去分母，

$$
K_{ij}=
\sum_{J\subseteq\{1,\ldots,M\}\setminus\{i,j\}}
\frac{(N-2-|J|)!}{a!}\delta_J
\left[-U_J+\frac{H_i+H_j-(\delta_i+\delta_j)B_{ij}}{2}\right].
$$

右侧在重根上连续。重根组内各指标可置换，差商极限等于 $J_{ii}-J_{ij}$。因此组内的线性算子由恒等映射与取迹映射组成，结果与特征向量基底选择无关。

为算 $dL_*$，令 $r_i=[B_*]_{ii}$，先将权重 $-\beta_i/[r_i(r_i+\beta_i)\ln2]$ 排成对角矩阵。变换至 $V$ 坐标，把对角向量左乘 $J^{\mathsf T}$，非对角元分别乘 $K_{ij}$，再变回用户基底，记结果为 $G$。此时 $dL_*=\operatorname{Re}\operatorname{tr}(G^{\mathrm H}dS)$。若天线坐标 $t$ 以波长为单位，方向矩阵为 $U$，$A_{ni}=\exp(2\pi\mathrm i\,t_n^{\mathsf T}u_i)$，则

$$
\nabla_t L_*=4\pi\kappa\,\operatorname{Im}\big[(A G)\odot\overline A\big]U.
$$

这一步允许在原来的位置区域与半波长间距约束下，沿新的下界联合更新全部天线。下界变紧本身不保证重新优化后物理速率一定提高。


## A6　直接求一个物理用户的速率

旋转用户基底后，可以从矩阵期望变换回原来的对角元。非线性函数的期望则不能按同样方法还原。以下把要考察的用户排在首位，暂时写 $X=[x,Y]$、$C=[\mu,D_0]$。令 $Q$ 投影到 $Y$ 的正交补，$T=x^{\mathrm H}Qx$。条件复高斯积分给出

$$
\begin{aligned}
\mathcal L(s)&=\mathbb E e^{-sT}
 =(1+s)^{-d} A(\tau),\qquad \tau=s/(1+s),\\
A(\tau)&=\mathbb E_Y\exp[-\tau\mu^{\mathrm H}Q\mu].
\end{aligned}
$$

先对 $\tau>0$ 求解，再取 $\tau=0$ 的连续极限。记 $r=M-1$。对复系数 $z\in\mathbb C^r$ 作最小二乘配方，积分其高斯核，得

$$
A(\tau)=\left(\frac{\tau}{\pi}\right)^r
\int_{\mathbb C^r}
 \mathbb E_Y\left[\det(Y^{\mathrm H}Y)\,
 \exp\{-\tau\|\mu-Yz\|^2\}\right]\,dz .
$$

原因是残差的最小值恰为 $\mu^{\mathrm H}Q\mu$，余下高斯积分等于 $(\pi/\tau)^r/\det(Y^{\mathrm H}Y)$。被积函数非负，故可交换积分次序。

令 $w=\sqrt\tau z$，$R=I+ww^{\mathrm H}$，$p=1/(1+\|w\|^2)$，构造

$$
L=[\sqrt\tau\mu,D_0],\qquad
U_0=\begin{bmatrix}w^{\mathrm H}\\I_r\end{bmatrix}R^{-1/2},
\qquad q=\sqrt p\begin{bmatrix}1\\-w\end{bmatrix}.
$$

$[U_0,q]$ 是酉矩阵。右乘这个矩阵并比较 Frobenius 范数可得

$$
\|Y-D_0\|_F^2+\|\sqrt\tau\mu-Yw\|^2
=\|YR^{1/2}-LU_0\|_F^2+\|Lq\|^2 .
$$

积分变量从 $Y$ 换成 $Y R^{1/2}$ 时，高斯体积给出 $p^N$，Gram 行列式再给出 $p$。改用 $v=\sqrt p\,w$ 后，$p=1-\|v\|^2$，实雅可比为 $p^{-M}$。相乘得到 $p^{N-M+1}=p^d$。此时 $q$ 的首分量固定为非负实数，其他分量在复单位球内。余下被积式对 $q$ 的共同相位不变，且只用到其补空间的谱。补上均匀共同相位后可将 $q$ 看作均匀复单位向量，保留体积常数 $1/r!$。等价地，对平方模分量采用普通单纯形体积，辐角取独立均匀平均。

## A7　相位平均与有限和

令 $L^{\mathrm H}L=U\operatorname{diag}(\lambda)U^{\mathrm H}$，$y=U^{\mathrm H}q$，$x_j=|y_j|^2$，$\omega_j=|U_{1j}|^2$。此处 $\sum_j x_j=1$。以 A2 展开随机体积，均值 Gram 是 $U_0^{\mathrm H}L^{\mathrm H}LU_0$。把这个矩阵的非零谱写成 $\operatorname{diag}(\sqrt\lambda)(I-yy^{\mathrm H})\operatorname{diag}(\sqrt\lambda)$ 的非零谱。每个主子式都有因子 $1-\sum_{j\in J}x_j=\sum_{j\notin J}x_j$。故体积的期望是 $\sum_j c_j x_j$，其中

$$
c_j=\sum_{J\subseteq\{1,\ldots,M\}\setminus\{j\}}
 \frac{(N-|J|)!}{d!}\prod_{k\in J}\lambda_k .
$$

还要对 $p^d=|q_1|^{2d}$ 做相位平均。按多重指标 $\ell=(\ell_1,\ldots,\ell_M)$ 展开，只有两侧指数逐项相同的项不为零，于是

$$
\mathbb E_{\rm phase}p^d
 =\sum_{|\ell|=d}
 \frac{(d!)^2}{\prod_k(\ell_k!)^2}
 \prod_k(\omega_k x_k)^{\ell_k}.
$$

最后乘上 $e^{-\lambda^{\mathsf T}x}\sum_j c_jx_j$，对单纯形积分。记 $\lambda[\ell+e_j]$ 表示每个 $\lambda_k$ 各出现 $1+\ell_k+\mathbf1_{j=k}$ 次的节点列，长度恰为 $N+2$。用 A4 的重复节点公式可得

$$
A(\tau)=\sum_{|\ell|=d}
\frac{(d!)^2\prod_k\omega_k^{\ell_k}}{\prod_k\ell_k!}
\sum_j c_j(1+\ell_j)\,
\mathcal I\big(\lambda[\ell+e_j]\big).
$$

程序直接在原用户顺序中缩放第 $i$ 行和列，取 $U$ 的第 $i$ 行计算 $\omega$。无需重排输入。不同用户的均值可以不正交，$L$ 也不要求满列秩。该式的代价取决于用户数和 $d$，不能将小规模的速度外推到任意阵列。

## A8　从拉普拉斯变换到和速率

对 $\ln(1+\beta T)$ 关于 $\beta$ 微分或使用指数积分恒等式，得到

$$
\mathbb E\log_2(1+\beta T)=
 \frac{1}{\ln 2}\int_0^\infty
 e^{-s/\beta}\,\frac{1-\mathcal L(s)}s\,ds.
$$

[求积程序](projector.py)对每个用户设 $k=N+\|\mu\|^2$，以 $u=\ln(1+ks)$ 为变量做 Gauss–Legendre 积分。截断在 $s=40\beta$ 后，尾积分小于 $e^{-40}/(40\ln2)$。截断误差、求积误差与浮点误差是不同的问题。两种阶数结果接近只代表数值稳定性的一个检查。若用户信噪比非常低，接近 1 的拉普拉斯变换还会引入相消。

还有一个不依赖速率的交叉检查。$N>M$ 时，积分 $\mathcal L(s)$ 后再令 $\tau=s/(1+s)$ 可得

$$
[B_*]_{ii}=\int_0^1(1-\tau)^{d-2} A(\tau)\,d\tau .
$$

左边只用 A4 的谱公式，右边对 A7 的物理用户公式积分。两条路线可以在复数非对角均值 Gram 上逐用户互查。$N=M$ 时该积分在上端发散，速率积分仍有限。由 $\mu=0$ 可立即得到 $A\equiv1$，即便其他列的均值不为零也成立。单用户时 $A(\tau)=e^{-\tau\|\mu\|^2}$。

若有两名用户且均值互相正交，令 $h=\tau\|\mu\|^2$，$b=\|D_0\|^2$。干扰列在 $\mu$ 方向上的能量为单位指数分布。正交补能量在给定 $J\sim{\rm Poisson}(b)$ 后为形状 $N-1+J$、尺度 1 的 Gamma 变量。两者独立，后者占总能量的比例服从 $\operatorname{Beta}(N-1+J,1)$。对 $J$ 求平均得到

$$
A(\tau)=e^{-b}\int_0^1 t^{N-2}(N-1+bt)e^{-(h-b)t}\,dt .
$$

在 $h=b$ 这个非零重根处，结果恰为 $e^{-b}(1+b/N)$。这是同时检验角向平均、体积系数和重根处理的简单例子。


## A9　直接优化遍历速率

可以把 A7 的积分拿来求位置梯度。沿每个位置坐标分别差分会重复积分，还要处理相邻特征值。这里在固定的单位球面测度上先微分，随后再把积分变到特征向量坐标。所有方向上的被积式都是指数函数与多项式的乘积，在任何有界的参数邻域内都有一致可积的导数。

令 $G=L^{\mathrm H}L$，定义矩阵函数 $F(G)=U\operatorname{diag}(c_j)U^{\mathrm H}$，系数沿用 A7。记球面测度为 $d\sigma$，取总质量 $1/(M-1)!$。设 $e$ 指向待考察的物理用户，$p=|e^{\mathrm H}q|^2$。则

$$
\begin{aligned}
A&=\int p^d e^{-q^{\mathrm H}Gq}\,q^{\mathrm H}F(G)q\,d\sigma,\\
M_0&=\int p^d e^{-q^{\mathrm H}Gq}qq^{\mathrm H}\,d\sigma,\\
M_1&=\int p^d e^{-q^{\mathrm H}Gq}(q^{\mathrm H}F(G)q)qq^{\mathrm H}\,d\sigma,\\
\nabla_G A&=DF(G)^*[M_0]-M_1 .
\end{aligned}
$$

星号表示实 Frobenius 内积下的伴随。$M_0$ 也给出另一种求值方式 $A=\operatorname{tr}(F M_0)$，可与 A7 的标量和互相检验。这里 $\partial c_i/\partial\lambda_i=0$。若 $i\ne j$，则

$$
J_{ij}=\frac{\partial c_i}{\partial\lambda_j}
 =\sum_{S\subseteq\{1,\ldots,M\}\setminus\{i,j\}}
 \frac{(N-1-|S|)!}{d!}\prod_{k\in S}\lambda_k,
\qquad c_i-c_j=-(\lambda_i-\lambda_j)J_{ij}.
$$

于是 $DF(G)^*$ 的对角块按 $J^{\mathsf T}$ 作用，非对角逐元乘 $-J_{ij}$。无需给近重根指定人为阈值。

剩下的是含 $yy^{\mathrm H}$ 的角向矩。令 $b=U^{\mathrm H}e$，把 $b$ 和共轭变量暂时视为独立。在变换后的基底下，

$$
 |b^{\mathrm H}y|^{2d}y_i\bar y_j
 =\frac{1}{(d+1)^2}
 \frac{\partial^2 |b^{\mathrm H}y|^{2(d+1)}}
 {\partial\bar b_i\,\partial b_j}.
$$

因此可把 A7 的相位展开升一阶，再对每个单项式微分。对角元把 $\omega_i^{\ell_i}$ 替换成 $\ell_i^2\omega_i^{\ell_i-1}$。非对角元则降低两个不同坐标的指数，并乘上 $\ell_i\ell_j b_i\bar b_j$。某个要降低的指数为零时跳过该项。这样即使某个 $\omega_i=0$ 也不用做除法。$M_1$ 还要为 $c_k x_k$ 多重复一个节点。

令 $P_i$ 为第 $i$ 个对角元取 $\sqrt\tau$、其他元取 1 的对角阵。把用户顺序还原后，$G=P_i S P_i$。每个求积点把 $P_i(\nabla_G A)P_i$ 乘以负的积分权重及 $(1+s)^{-d}$，对全部用户和节点求和，再用 A5 的位置链式法则。[实现](rate_gradient.py)利用本实验中 $S_{ii}=N\kappa$ 与位置无关，固定求积节点。外层仍受天线间距和移动区域约束，局部求解不带全局最优性保证。


## A10　一次计算全部角向矩

A7 的各项非负，易于核对。直接按多重指标枚举时，A9 的最高阶还要列举 $\binom{N+2}{M-1}$ 组节点。改变积分的次序可以加速求解。[第二种实现](contour.py)保留全部角向矩，只对一个复变量求积。下面推导这条计算路线。

先只看固定的那一个物理用户。在 $G$ 的特征坐标中写 $b=U^{\mathrm H}e$，沿用 $p=|b^{\mathrm H}y|^2$，并记 $\Lambda=\operatorname{diag}(\lambda)$、$F=\operatorname{diag}(c)$。设 $R=\|y\|^2$。对复向量的普通 Lebesgue 测度作极坐标变换，

$$
\frac{dy}{\pi^M}=R^{M-1}dR\,d\sigma,\qquad
\int d\sigma=\frac{1}{(M-1)!}.
$$

将 A9 的球面积分乘上径向因子，先在所有半径上做拉普拉斯变换。逆变换取 $R=1$，便恢复所需的球面矩。变换后只剩下复高斯积分。对 $\operatorname{Re}z>0$ 定义

$$
\begin{aligned}
D&=(zI+\Lambda)^{-1},\qquad L=\det D,\qquad h=b^{\mathrm H}D b,\\
v&=D b,\quad w=b^{\mathrm H}D,\quad
T=\operatorname{tr}(F D),\quad K=DFD,\quad r=b^{\mathrm H}Kb .
\end{aligned}
$$

这里 $w$ 与 $v^{\mathrm H}$ 在非实节点上有区别。对实数 $z>0$，配方后 $b^{\mathrm H}y$ 是方差为 $h$ 的圆对称复高斯变量。$p$ 的 $d$ 次矩为 $d!\,h^d$。乘回体积因子 $L$ 给出变换后的量 $Z=d!\,Lh^d$，其有理表达式延拓到复数域。先把 $\Lambda$ 当成完整的 Hermitian 变量，在任意 Hermitian 方向上取负导数，得到插入 $yy^{\mathrm H}$ 的矩阵。最后代回对角谱矩阵。若只改变对角元，无法得到非对角项。于是

$$
\widehat M_0=d!\,L\big(h^dD+d h^{d-1}vw\big).
$$

再沿固定矩阵 $F$ 做一次负方向导数。令
$s=h^dT+d h^{d-1}r$，
$l=d h^{d-1}T+d(d-1)h^{d-2}r$。
当 $d=1$ 时，$l$ 中第二项直接取零。由 $D'=-K$、$L'=-LT$、$h'=-r$ 有

$$
\begin{aligned}
\widehat A&=d!\,Ls,\\
\widehat M_1&=d!\,L\left[
sD+h^d K+l\,vw
+d h^{d-1}\big(Kb\,w+v b^{\mathrm H}K\big)\right].
\end{aligned}
$$

这一次把 $F$ 固定是因为只需要插入 $y^{\mathrm H}Fy$。$F$ 对 $G$ 的依赖已由 A9 的 $DF(G)^*[M_0]$ 计入。系数也可避免指数规模的子集枚举。利用阶乘积分逐项展开得

$$
c_i=\frac{1}{d!}\int_0^\infty e^{-t}t^d\prod_{k\ne i}(t+\lambda_k)\,dt .
$$

删掉另一个因子就是 $J_{ij}$ 的被积函数。用权 $e^{-t}t^d$ 的广义 Gauss–Laguerre 公式，$\lceil M/2\rceil$ 个节点足以精确积分余下的多项式。该精确性针对精确算术。

最后对每个变换后的标量 $f$ 计算

$$
\frac{1}{2\pi\mathrm i}\int_{-\infty}^{+\infty}
e^{z(x)}f(z(x))z'(x)\,dx,\qquad
z(x)=3(1+\mathrm i x)^2-\min_j\lambda_j .
$$

极点都在实轴的 $-\lambda_j$。抛物线在所有极点右侧穿过实轴，向左闭合可得逆变换。具体地，可在 $x=\pm R_0$ 处以竖线闭合，左侧竖线贡献随 $R_0$ 增大按高斯速度衰减。合并共轭节点时，先对 $vw$ 等项提出复因子 $b_i\bar b_j$，仅对余下的实系数有理函数做共轭配对。直接把复矩阵逐元取实部会丢失梯度。

初测用 $0.10$ 步长时，高重数极点附近的矩阵梯度最大偏差约 $2.11\times10^{-8}$，超过本组测试的 $5\times10^{-9}$ 门限。保留此项检查。快速求解改用步长 $0.068$ 的梯形公式，取到 $|x|\ge4.4$ 的第一对端点。重算时再用 $0.051$，同时提高速率外层求积阶数。每个最终设计还用 A7 的非负有限和单独计算速率。三种结果的差值和各自的导数检查分开记录。这些数值检验不能替代误差界，也不能把受间距约束的非凸选位变成全局求解。


## A11　散射为主时，什么样的位置先有优势

固定用户的大尺度增益，令 $G=A^{\mathrm H}A$，所以 $G_{ii}=N$。记 $p=M-1$，$D_i=\sum_{j\ne i}|G_{ij}|^2$。本节考察 $\kappa\downarrow0$。所有信道都除过 $\sqrt{1+\kappa}$，这个归一化决定了下面一阶效应的消失。

**投影分布的一阶变化。** 记其他 $p$ 列对应的正交补投影为 $Q$，$Y_i=A_i^H Q A_i$。以下协方差里的 $Y_j=A_j^H Q A_j$ 与 $Y_i$ 共用删去用户 $i$ 后得到的同一个投影。若换成删去用户 $j$ 的投影，推导将不再成立。在 $\kappa=0$ 处，$Q$ 在秩 $d=N-p$ 的复正交投影上均匀分布。固定其对角方向的平方比例服从 $\operatorname{Beta}(d,p)$，可将独立复高斯坐标的能量和分成两组后取比得到。$p=0$ 时取退化值 1。因此

$$
\mathbb E_0 Y_i=d,\qquad
\mathbb E_0 Y_i^2=\frac{N d(d+1)}{N+1},\qquad
\operatorname{Cov}_0(Y_i,Y_j)=
 \frac{dp}{N(N^2-1)}\big(|G_{ij}|^2-N\big).
$$

协方差的最后一个式子也可以直接验证。把 $A_i/\sqrt N$ 旋到第一坐标，把 $A_j/\sqrt N$ 放入前两个坐标张成的平面。非对角交叉项按相位对称性消失。$\operatorname{tr}Q=d$ 恒定，所以不同对角元的协方差等于单个对角元方差的 $-1/(N-1)$ 倍。用上述 Beta 方差就得到结果。这里取 $N>1$。

对其余列的中心样本 $Z_{-i}$ 乘上平移后的似然比

$$
\exp\left(2\sqrt\kappa\,\operatorname{Re}\operatorname{tr}(A_{-i}^H Z_{-i})
             -\kappa\|A_{-i}\|_F^2\right).
$$

给定 $Q$ 后，样本列空间固定而列相位仍可独立转动。各列等价。由酉不变性，奇异值分布与列空间独立，每列条件协方差为 $N(I-Q)/p$。按列相位取平均时，关于 $\sqrt\kappa$ 的奇次项消失，$\kappa$ 的系数为 $\sum_{j\ne i} [N A_j^H(I-Q)A_j/p-N]$。于是

$$
\mathbb E_\kappa Y_i=d+\kappa c_i+O(\kappa^2),\qquad
c_i=-\frac Np\sum_{j\ne i}\operatorname{Cov}_0(Y_i,Y_j)
   =\frac{d(pN-D_i)}{N^2-1}.
$$

单用户令 $c_i=0$。本节 $c_i$ 专指该一阶系数。上述展开在均值列范数固定时有一致余项，因为 $Y_i$ 有界，高斯密度乘任意固定次多项式以及范数的一次指数仍可积。

**速率的首个非恒定项。** 设 $t=s/(1+s)$。使用 A6 的投影公式对已归一化变量求变换，

$$
\begin{aligned}
\mathcal L_{\rm norm}(s)
 &=\left(1+\frac{s}{1+\kappa}\right)^{-d}
 \mathbb E_\kappa\exp\left(-\frac{s\kappa Y_i}{1+\kappa+s}\right),\\
(1+s)^d\mathcal L_{\rm norm}(s)
 &=1-\kappa^2\left(c_i t+\frac{d(d+1)}{2(N+1)}t^2\right)+O(\kappa^3t).
\end{aligned}
$$

展开第一因子的一阶项为 $dt$，第二因子的一阶项为 $-dt$。二者相消。剥掉 $(1+s)^{-d}$ 后余下的因子在 $0\le t\le1$ 上光滑，在 $t=0$ 时恒为 1，给出余项中的因子 $t$。令 $\eta_i=P g_i/M$，定义

$$
W_{i,\ell}=\frac1{\ln2}\int_0^\infty
 \frac{e^{-s/\eta_i}}{s(1+s)^d}\left(\frac{s}{1+s}\right)^\ell ds,
\qquad \ell=1,2.
$$

将上式代回速率积分，记中心信道的平均速率为 $R_i(0)$，有

$$
R_i(\kappa)=R_i(0)+
\kappa^2\left[c_i W_{i,1}+
   \frac{d(d+1)}{2(N+1)}W_{i,2}\right]+O(\kappa^3).
$$

余项在零端可积。对相同用户和总功率，只需一次计算正权重 $W_{i,1}$。弱视距下，和速率中依赖位置的首项等价于最小化

$$
\sum_{i<j}(W_{i,1}+W_{j,1})|A_i^{\mathrm H}A_j|^2 .
$$

这是带用户权重的列相关能量。用户增益相同时退化为等权。该准则没有小因子 $\kappa^2$，便于数值搜索。它只刻画弱视距的主导项，对于极接近的候选不能代替实际遍历速率的比较。对同一坐标的梯度也能按这一方式展开，原因是所有均值列对该坐标的导数有界。

**用逆矩独立复查。** 在 $d>1$ 时对变换积分，利用
$\int_0^\infty(1+s)^{-d}t\,ds=1/(ad)$ 和
$\int_0^\infty(1+s)^{-d}t^2\,ds=2/[ad(d+1)]$，得到

$$
a(1+\kappa)[B_*]_{ii}=1+\kappa^2
 \frac{D_i-pN-(N-1)}{N^2-1}+O(\kappa^3).
$$

对于 $B_0,B_1$，在同一归一化下二阶系数分别为 $D_i/N^2$ 和 $(D_i-N)/(N(N+1))$。后者与精确逆矩的系数之差为 $(pN^2-D_i)/(N(N^2-1))$，由 Cauchy–Schwarz 必非负。其余列都与该列共线时差为零。

## A12　强视距端的首阶修正

现在固定满列秩的 $A$，取 $N>M$，令 $G$ 的特征值为 $\lambda_i>0$。将 A4 中的 $x_j$ 换成 $u_j/\kappa$。记 $T=\sum_j1/\lambda_j$。主项来自 $J$ 取满除 $i$ 外所有坐标。在该项中，两个体积因子的乘积展开为

$$
1-\kappa^{-1}\left[(a-1)u_i+a\sum_{j\ne i}u_j\right]+O(\kappa^{-2}\|u\|^2).
$$

再少取一个坐标 $j\ne i$ 的项在相同主项尺度下贡献 $(a+1)/(\kappa\lambda_j)$。由于 $\min\lambda_j>0$，将各阶指数矩的积分区域延伸到整个正象限只带来指数小的误差。对每个 $u_j$ 的归一化均值为 $1/\lambda_j$，合并有

$$
\begin{aligned}
m_i&=\frac{1}{\kappa\lambda_i}
       \left[1+\frac{T-a/\lambda_i}{\kappa}+O(\kappa^{-2})\right],\\
\kappa B_*&=G^{-1}+\kappa^{-1}\big(TG^{-1}-aG^{-2}\big)+O(\kappa^{-2}).
\end{aligned}
$$

这给出主文强视距解释的下一阶。即使所有对角元都是 $N$，修正量仍依赖整个谱。若 $\lambda_{\min}$ 很小，有限的 $\kappa$ 可能还远未进入这一范围。秩亏时不得代入此式。


## A13　强视距下 Jensen 间隙有多大

接着取满列秩 $A$。令 $\epsilon=\kappa^{-1/2}$，$W=G^{-1}$，$b_i=W_{ii}$，$v_i=(W^2)_{ii}$。把信道的总归一化吸收到随机自变量

$$
D_i(\epsilon)=(1+\epsilon^2)
 \left[\big((A+\epsilon Z)^H(A+\epsilon Z)\big)^{-1}\right]_{ii},\qquad
F_i(y)=\log_2(1+\eta_i/y).
$$

这里 $D_i(\epsilon)$ 表示逆矩阵对角元，区别于 A11 的相关能量。实际速率为 $\mathbb E F_i(D_i)$，用精确均值代入的下界为 $F_i(\mathbb E D_i)$。A12 直接给出

$$
\mathbb E D_i=b_i+\epsilon^2 c'_i+O(\epsilon^4),\qquad
c'_i=(1+\operatorname{tr}W)b_i-a v_i.
$$

要比较这两个函数值，需要补上逆矩阵的一次扰动。设 $e_i$ 为第 $i$ 个坐标向量，$z_i=W e_i$。将逆矩阵在零点微分，得到

$$
D_i'(0)=-2\operatorname{Re}\big((A z_i)^H Z z_i\big),\qquad
\mathbb E [D_i'(0)]^2=2 b_i v_i.
$$

第二个式子用了 $\|A z_i\|^2=b_i$ 和 $\|z_i\|^2=v_i$。二阶项也可以直接核算。写 $C=A^HZ+Z^HA$，则二阶系数矩阵为 $W+WCWCW-WZ^HZW$。圆对称性消去不含共轭的项，$\mathbb E CWC=G\operatorname{tr}W+MI$，$\mathbb E Z^HZ=NI$，与 A12 一致。合并有

$$
\begin{aligned}
L_{*,i}
 &=F_i(b_i)-\frac{\eta_i c'_i}{\kappa\ln 2\, b_i(b_i+\eta_i)}
     +O(\kappa^{-2}),\\
R_i-L_{*,i}
 &=\frac{F_i''(b_i)b_i v_i}{\kappa}+O(\kappa^{-2})\\
 &=\frac{\eta_i(2b_i+\eta_i)v_i}
  {\kappa\ln 2\,b_i(b_i+\eta_i)^2}+O(\kappa^{-2}).
\end{aligned}
$$

**为什么可以展开。** 六天线五用户时 $d=2$，随机逆矩阵对角元的二阶矩可能发散。这里没有把它当作有限方差。把积分限制在 $\epsilon\|Z\|_F<\sigma_{\min}(A)/2$ 内。该区域内奇异值有统一正下界和有限上界，复合函数可展开到三阶，四阶余项被 $\mathrm{const}\cdot\epsilon^4(1+\|Z\|_F^4)$ 控制。区域关于 $Z$ 对称，所以奇次项积分为零。区域外的速率由 $\eta_i\|A_i+\epsilon Z_i\|^2/\ln2$ 控制，其积分按高斯尾部指数衰减。多项式项也可把积分扩到全空间。均值本身由 A12 的单纯形积分给出。这样只对光滑的局部系数取矩。

## A14　两列或更多列完全重合时

用满秩公式解释共线用户会出错。令 $r=\operatorname{rank} A<M$，$h=M-r$，$\rho_i=\|\Pi_{\ker A}e_i\|^2$。下面考虑固定的秩亏阵列，仍取独立同分布的标准圆复高斯散射。把 $Q$ 写作其他用户信道列空间的正交补投影。对于 $N\ge M$，有效功率始终可写成

$$
X_i=\frac{\|Q(\sqrt{\kappa}A_i+Z_i)\|^2}{1+\kappa},
\qquad R_i=\mathbb E\log_2(1+\eta_i X_i).
$$

**该列可以由其他列表示。** 此时 $\rho_i>0$。取最小范数解 $c=A_{-i}^{+}A_i$，则 $\rho_i=1/(1+\|c\|^2)$。理由是把 $e_i$ 投到零空间时，非零的投影方向与第 $i$ 个分量为 1、其余分量为 $-c$ 的向量平行。投影消掉确切的线性组合后得到

$$
(1+\kappa)X_i=\|Q(Z_i-Z_{-i}c)\|^2.
$$

把其他列的右奇异向量分成正奇异值方向和零方向，将前一组列除以 $\sqrt\kappa$。几乎必然，极限列空间由 $r$ 个确定方向和 $h-1$ 个独立高斯列张成。由于 $c$ 与右零空间正交，极限投影与 $Z_i-Z_{-i}c$ 独立。因而 $(1+\kappa)X_i$ 收敛到尺度为 $1/\rho_i$、形状为 $d$ 的 Gamma 随机量。其期望极限也成立，因为上式由未投影的向量范数平方控制。于是

$$
\lim_{\kappa\to\infty}\kappa R_i=\frac{d\eta_i}{\rho_i\ln2},\qquad
\lim_{\kappa\to\infty}\kappa L_{*,i}=\frac{(d-1)\eta_i}{\rho_i\ln2}.
$$

下界公式可从 A4 看出。在零特征方向上精确逆矩为 $1/(d-1)$，其余方向随 $\kappa$ 增大趋于零。后者可在对应均值列正交的基下，用下一段给出的投影极限验证。$d=1$ 时逆矩发散，约定均值下界为零。

**该列提供独立方向。** 此时 $\rho_i=0$。删去该列使秩降为 $r-1$。令 $q_i=(G^+)_{ii}$，$A_i$ 偏离其余确定列张成空间的残差平方为 $1/q_i$，由最小范数对偶向量 $A G^+ e_i$ 即可证明。投影极限除去这 $r-1$ 个确定方向，再除去余下 $n'=N-r+1=d+h$ 维空间中 $h$ 个均匀随机方向。因此

$$
X_i\ \longrightarrow\ \frac{V}{q_i},\qquad
V\sim\operatorname{Beta}(d,h),\qquad
\lim_{\kappa\to\infty} R_i=
 \frac{\int_0^1 v^{d-1}(1-v)^{h-1}\log_2(1+\eta_i v/q_i)\,dv}
      {\mathrm B(d,h)}.
$$

期望极限仍由未投影的平方范数控制。若 $d>1$，则

$$
\lim_{\kappa\to\infty}L_{*,i}
=\log_2\left(1+\frac{\eta_i(d-1)}{q_i(N-r)}\right).
$$

为验证逆矩极限，先只投影掉 $r-1$ 个强列，将得到的残差平方除以 $1+\kappa$，记为 $Y$。余下 $h$ 个零均值列独立且各向同性，所以对任意有限的 $\kappa$ 都有 $X_i\overset{\rm law}=YV$，两因子独立。$Y$ 来自满列秩的 $r$ 列子问题，其逆矩趋于 $q_i$，可直接对该子问题使用 A12。再用 $\mathbb E[V^{-1}]=(N-r)/(d-1)$ 即得上式。子问题中各列的均值范数可以不同，A12 只用到了正谱。

**物理含义。** 完全重合的一对用户会损失各自的高因子速率，其他独立用户仍可能保留正的极限速率。即使后者的视距很强，迫零仍需避开来自共线组合的随机方向，Jensen 间隙可以有正极限。`strong.py` 用有限因子积分检查这两个分支。浮点计算中的小奇异值只提示病态，不能凭它把近共线的物理用户当作完全重合。


## 数值分支的边界检查

固定矩阵的高因子极限对接近秩变化的矩阵族不一定一致。即使正奇异值远离零，也要留意某列投到零空间的分量。设 $N=4$、$M=3$，前两行为 $(1,1,1)$，后两行为 $(1,e^{\mathrm i\epsilon},-1)$，$\epsilon=10^{-6}$。秩为二，零向量可取

$$
u=\big(-(1+e^{\mathrm i\epsilon})/2,\ 1,\ (e^{\mathrm i\epsilon}-1)/2\big)^T,
\qquad \rho_3=\frac{|u_3|^2}{\|u\|^2}\simeq1.25\times10^{-13}.
$$

第三列可以由前两列表示。若误把幅度阈值 $10^{-11}$ 用于已经平方的 $\rho_3$，会将第三列判为保留正速率。修正后按 $\sqrt{\rho_i}$ 判别，并用共同的绝对奇异值阈值核对删列前后秩。落入临界带或两种判据冲突时拒绝分类。对小于机器可分辨范围的真阳性分量，仍须额外的代数结构信息。当 $\epsilon=0$ 时秩仍为二，但删去第三列后秩降为一，此列确有非零极限。

另有两处数值约定。$N=M$ 时 A11 的速率展开仍存在，逆能量均值发散，不能将无穷大乘零后报告有限的逆矩展开。`second` 的第二项在方阵时返回 `None`。当归一化功率 $\eta$ 极小时，把积分变量改成 $s=\eta x$ 并将小因子提出。对 $\ell=1,2$，使用

$$
W_\ell=\frac{\eta^\ell}{\ln 2}\int_0^\infty
  e^{-x}x^{\ell-1}(1+\eta x)^{-d-\ell}\,dx.
$$

因此 $W_\ell/\eta^\ell$ 趋于 $\Gamma(\ell)/\ln2$。直接在原区间积分，可能在第一批节点全都下溢到零。这三项处理针对新增数值程序的扩展输入。论文图 7 的六天线五用户布局不属于这些边界算例。[回归程序](check_edges.py)分别测试小正投影、精确为零、临界值、方阵和弱功率。
