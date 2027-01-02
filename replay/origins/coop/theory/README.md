# 多星多 RIS 协作下行的推导与单点重算

[图 4](../propagation/figure-04.svg) 的横轴走到 0.12 时，三颗卫星各有 50 W，六名用户共用一个受保护站的干扰预算。为什么 AP-AO 的最低 SINR 达到 13.42315，使用瞬时信道的 MR-TTS-PA 却是 9.49153？直觉上，瞬时信道多提供了信息。这里还改变了**允许使用的波束方向**。前者可主动压制干扰，后者必须沿瞬时信道发射。比较两者，需要把有效信号、自干扰、其他用户干扰和保护站约束放进同一套功率账。

本章从[原论文](https://doi.org/10.1109/JSAC.2024.3460068)第 II 至 VI 节和附录 A 的随机模型出发。文中“式”后的编号属于原论文。用同一组二阶矩和四阶矩重写各方案，既便于检验原式，也能把图上的一个点拆成可独立复核的量。

- [算例程序](example.py)从几何、预算和初相位出发，重解一个配置的八个端点。可先运行 `python -B replay/origins/coop/theory/example.py`，再看第 9 节。
- [历史系数与参数证据](../SOURCES.md)用于解释旧计算的差异。[本轮主图](../propagation/README.md#figures-and-settings)使用统一传播相位，计算入口不读取旧状态或图表纵坐标。
- 下面区分三种证据。论文给出物理问题和拟议算法，作者程序的特定分支揭示实验细节，本仓库给出一套明确且可复算的求解办法。只有保持同一物理输入和同一控制量，才能把数值变化归因于某个公式。

## 1　多星协作中的相干与非相干

令 $j$ 表示卫星，$u$ 表示接收用户，$i$ 表示数据流面向的用户。每颗低轨卫星有 $N$ 根天线，每名用户独占一块含 $M$ 个可独立调相子面的 RIS。记 $h_{ju}$ 为复合信道列，$w_{ji}$ 为发射波束，$g_u$ 为地球同步卫星 GEO 对该用户的复合干扰信道。把接收噪声功率归一为 1 后，

$$
\begin{aligned}
x_j &= \sum_i w_{ji}s_{ji},\\
y_u &= \sum_{j,i} h_{ju}^H w_{ji}s_{ji}+g_u^*s_0+n_u .
\end{aligned}
$$

这里和下文均按窄带平坦衰落写，数据符号零均值、单位功率、相互独立且与信道独立。原式 (2) 的符号省略了星下标。按第 II-B 节、式 (4) 及附录 A，同一用户在不同星上的数据流也独立。各星内部的天线相干合成，直达与面板反射的同一信号也相干叠加。**星与星之间做非相干协作。**

### 逐次干扰消除为何得到功率和

用户凭平均有效信道依次解码自己的各星数据流。令 $a_{jiu}=h_{ju}^H w_{ji}$，$s_{ju}$ 对应的可预测功率为 $d_{ju}=|\mathbb E a_{juu}|^2$。把噪声和 GEO 合在 $o_u$ 中，定义

$$
o_u=1+\mathbb E|g_u|^2,\qquad
T_u=o_u+\sum_{j,i}\mathbb E |a_{jiu}|^2.
$$

按任一顺序 $\pi$，设 $R_0=T_u$，$R_b=R_{b-1}-d_{\pi(b)u}$。先前流正确解码后，只消去其平均信道对应的部分。随机残差仍计入噪声。第 $b$ 步的有效比值是 $d_{\pi(b)u}/R_b$，于是

$$
\begin{aligned}
\sum_{b=1}^{J}\log_2\left(1+\frac{d_{\pi(b)u}}{R_b}\right)
&=\sum_{b=1}^{J}\log_2\frac{R_{b-1}}{R_b}
=\log_2(1+\gamma_u),\\
S_u&=\sum_j d_{ju},\qquad D_u=T_u-S_u,\qquad
\gamma_u=\frac{S_u}{D_u}.
\end{aligned}
$$

这给出原式 (4) 的统计速率下界所用等效 SINR。这里使用独立高斯码本、跨足够多衰落状态的长码字、正确的逐次消除和平均有效信道解码。各级的剩余项与该级符号二阶正交。由线性估计误差给条件熵作上界，得到对应的可达速率下界。仅有独立单位功率符号只能推出上述功率关系，有限星座还会限制最大速率。它既不描述单次衰落的最差瞬间，也没有扣去信道训练和反馈开销。代码直接积累 $D_u$ 中的非负项，避免从两个较大功率相减得到很小的方差。

### 如果让所有卫星同发一个符号

令 $s_{ji}=s_i$ 会把有用项改成 $|\sum_j\mathbb E a_{juu}|^2$。总接收功率的每个用户流也要改成

$$
\mathbb E\left|\sum_j a_{jiu}\right|^2
=\sum_j\mathbb E|a_{jiu}|^2+
2\operatorname{Re}\sum_{j<\ell}\mathbb E[a_{jiu}a_{\ell iu}^*].
$$

保护站也要计算相应的星间交叉项。两颗星的平均幅度若同为 1，独立流给出 2，同发并同相给出 4，同发而反相给出 0。只把分子改为相干和，会破坏分母与保护约束的一致性。主图消去这些星间交叉项靠的是数据独立性。不同星到同一用户的信道仍可通过共同的 RIS 末段相关。

## 2　从位置到同一套复相位

### 先固定信号约定

取物理场为 $e^{-\mathrm{i}kD}$，$k=2\pi/\lambda$，$\lambda=0.025$ m。接收式已经对信道列取共轭转置，故信道列带 $e^{+\mathrm{i}kD}$，保存的 $\phi_p=e^{\mathrm{i}\theta_p}$ 是物理反射系数的共轭。对卫星 $X$、面板参考点 $R$ 和用户 $U$，反射相对于直达的场在列向量中含有

$$
\exp\!\left\{\mathrm{i}k(D_{XR}+D_{RU}-D_{XU})\right\}.
$$

LEO 和 GEO 都要满足这个距离差。只改变某一路的两个距离标量的符号会改变相对相位。早先重建 `signed` 的 GEO 两个标量与公用末段约定不一致，`scalar` 只更正这一点。这是复现中的调整。历史设备究竟用了哪套坐标和相位约定，不能由该对照推断。

### 两个带符号的方向余弦

设参考射线为 $v=Y-X$，$D=\lVert v\rVert$，$\hat v=v/D$。发射和接收单元相对参考点的位移分别为 $q_X,q_Y$，置 $\Delta=q_Y-q_X$。用平方差分解距离，

$$
\begin{aligned}
t &= \hat v^\top\Delta,\\
\lVert v+\Delta\rVert-D
&=t+\frac{\lVert\Delta-t\hat v\rVert^2}
{\lVert v+\Delta\rVert+D+t}.
\end{aligned}
$$

这个形式避免对两个轨道距离直接相减。一阶项为 $-\hat v^\top q_X+\hat v^\top q_Y$。接收端看向发射端的方向为 $-\hat v$，所以在**各自指向另一端**的局部坐标里，两端的相位因子都可写成 $e^{-\mathrm{i}k q^\top\hat v_{\mathrm{look}}}$。将 $q$ 投影到阵面两轴后，两个方向余弦都保留正负号。旧初始化用反余弦恢复方位，可能把第二个投影互为相反数的两个方向合并。直接取点积也避开正视阵面时方位角未定义的问题。

主图将给定经纬度放在阵面角上的首个子面参考点，面法线指向用户。把两个轴同时反转，若固定阵面中心，只需重排单元和指令。若固定第一个角点，反转也会改变阵面中心。另算的 `center` 把给定点当作中心，便于区分这两种解释。详见[布局与增量](../propagation/propagate.py#L27-L55)及[几何对照](../propagation/MODEL.md)。

### 末段球面波什么时候可以重新校相

面板参考点与用户经度相差 $0.001^\circ$，直线距离约 111.25 至 111.32 m。面板与该射线正交，因而末段一阶相位差为零。子面 $p$ 的真实距离和对应相位指令为

$$
d_p=\sqrt{D_{RU}^2+\lVert q_p\rVert^2},
\qquad
\phi_p^{\mathrm{sph}}=\phi_p^{\mathrm{plane}}
\exp\!\left[-\mathrm{i}k(d_p-D_{RU})\right].
$$

以 $5\times5$ 阵面为例，子面间距 1 m，最远子面的 $\lVert q_p\rVert^2=32$ 平方米。[距离核对](../propagation/paths.csv#L2)给出的最大未取模相位差为 36.12 rad。因 $e^{\mathrm{i}k d_p}\phi_p^{\mathrm{sph}}=e^{\mathrm{i}kD_{RU}}\phi_p^{\mathrm{plane}}$，同一补偿同时保留所有入射卫星的镜面和，包括 GEO 干扰。独立圆对称散射的分布也在这种旋转下保持不变。由此可知，在下列条件同时满足时，两个模型的可达指标集合相同。

- 每块面板只服务一个末段，每个子面有连续独立的相位自由度。
- 改变的是末段距离相位，路径增益和统计参数不变。
- 散射分布在逐子面的相位旋转下不变。

固定旧指令时，这种等价性没有自动发生。多用户共用面板、相位量化、幅相耦合或相关散射也会改变结论。主解 `sphere` 使用[球面末段与一阶卫星链路](../propagation/propagate.py#L58-L87)。轨道长链若也逐单元取精确距离，入射矩阵一般不再是秩一。此时 [1,152 个端点的复评](../propagation/long-links.csv)中有 606 个需要超过 $10^{-7}$ 的统一功率回缩。该计数针对改变传播模型后的原设计，解释了为什么贴着预算设计时还要逐项复查。

### 归一化和参数的来源

[位置与增益](../geometry.py#L100-L150)用半径 6,378 km 的球形地球、550 km 的 LEO 和 36,000 km 的 GEO。六个用户按三个纬度和两个经度布置，用户 3 与保护站同址。每星 $4\times4$，天线间距 0.25 m。RIS 与终端之间的功率增益取 $\beta_R=0.02^2\times10=0.004$。这里 $\beta_R$ 表示功率增益，莱斯因子另记为 $K_R$。

长链基础功率增益是 $(\lambda/(4\pi D))^2$ 乘收发增益，再除以噪声功率。采用六用户程序的 $N_0=k_B(235.3)(10^8)=3.248667097\times10^{-13}$ W，约为 $-94.883$ dBm。表 I 给出 $-94$ dBm、末段 100 m 和两名用户。图 4、5 按已核定的六用户实验处理，延伸至其他图是一项重建假设。GEO 方向图沿用程序的合并倍率，不能单独解释为卫星发射瓦数。子面是等效可控单元，这里没有引入子面内部的逐元电磁响应、遮挡和安装损耗。

图 4 的保护限值按 $I/N_0$ 输入。0.12 即噪声功率的 12%，折合约 $3.90\times10^{-14}$ W。原图虽标有 W，直接将横轴数字当成绝对瓦数会改变可行域。图中的扫点用于比较算法随预算的变化，不能据此认定所有扫点满足同一个保护标准。

## 3　从复合信道到二阶矩

先固定一对 $(j,u)$，暂略下标。对任一功率增益 $\beta$ 和莱斯因子 $K$，镜面分量幅度为 $\sqrt{\beta K/(1+K)}$，散射分量的每个复元素方差为 $\beta/(1+K)$。$K$ 由 dB 值取 $10^{K_{\mathrm{dB}}/10}$ 得到。[信道构造](../moments.py#L34-L69)已将幅度并入均值。

记 $d\in\mathbb C^N$ 为直达均值，$a b^\top\in\mathbb C^{N\times M}$ 为卫星到面板的均值，$|b_p|=1$。两端方向的符号已写进 $a,b$，此处用普通转置。令 $r$ 是随机的面板到用户信道，$\Phi=\operatorname{diag}(\phi)$。原式 (1) 在本章的约定下为

$$
\begin{aligned}
r &= \bar r+\xi,\qquad \mathbb E|r_p|^2=\beta_R,\\
h &= d+\delta+(a b^\top+E)\Phi r,\\
A &= a b^\top\Phi,\qquad c=A\bar r,\qquad m=d+c .
\end{aligned}
$$

$\delta,\xi,E$ 各元素为独立零均值圆对称复高斯变量，每个复元素方差依次为 $v_d,v_R,v_a$。不同用户的散射相互独立。同一用户的 $r$ 在各卫星和 GEO 路径中共用。

**先固定末段 $r$。** 矩阵 $E$ 的每一行与 $\Phi r$ 相乘，方差恰为 $v_a\lVert r\rVert^2$。各行独立，再加上直达散射得到

$$
h\mid r\sim\mathcal{CN}(z,f I_N),\qquad
z=d+Ar,\qquad f=v_d+v_a\lVert r\rVert^2 .
$$

对 $r$ 再平均。令 $B$ 为 $z$ 的协方差，$\bar f$ 为 $f$ 的均值。由 $|\phi_p|=1$ 得

$$
\begin{aligned}
B&=v_R A A^H=M v_R aa^H, \qquad
\bar f=v_d+M v_a\beta_R,\\
C&=\operatorname{Cov}(h)=B+\bar f I_N,\\
Q&=\mathbb E[hh^H]=mm^H+C .
\end{aligned}
$$

$C$ 在当前假设下不随相位变化。$mm^H$ 中的 $dc^H+cd^H$ 是直达与反射必须保留的交叉项。对不同星 $j\ne\ell$，$\operatorname{Cov}(h_{ju},h_{\ell u})=v_R A_{ju}A_{\ell u}^H$，通常不为零。这也说明为什么第 1 节要从**符号**独立性推导星间功率相加。

### 两个方向的系统间干扰

**GEO 干扰用户。** 记 GEO 直达、入射的均值为 $g_d,g_R$，对应元素方差为 $v_{gd},v_{gR}$。将上式的输出维数换成 1，得到

$$
\begin{aligned}
\bar g&=g_d+g_R^\top\Phi\bar r,\\
o_u&=1+|\bar g|^2+
v_{gd}+M v_{gR}\beta_R+v_R\lVert g_R\rVert^2 .
\end{aligned}
$$

若直达均值为 1，反射均值分别为 $+1$ 和 $-1$，则无散射时的干扰功率依次为 4 和 0。只保留反射模平方的相位依赖，就无法区分这两种情况。原式 (11c) 的印刷表达需要补足相位敏感的交叉项。[实现](../moments.py#L82-L89)直接取复数和的模平方。

**LEO 干扰保护站。** 记星 $j$ 到保护站的直达信道为 $\ell_j$，均值为 $t_j$，元素方差为 $v_{tj}$，则

$$
\Psi_j=\mathbb E[\ell_j\ell_j^H]=t_jt_j^H+v_{tj}I_N.
$$

若用原式 (12) 前给出的幅度系数写，镜面和散射系数都要平方。用一个天线检查，均值为 2、散射标准差为 3 时，二阶矩是 $4+9=13$。对与 $\ell_j$ 独立的波束，泄漏为 $\operatorname{tr}(\Psi_j\mathbb E[w_{ji}w_{ji}^H])$。按原式 (3)、(7)，保护站只计 LEO 直达泄漏。即使它和用户 3 同址，也假设散射独立并忽略 RIS 对保护站的反射。若实测存在共享散射或反射泄漏，便需要联合矩或新的保护信道，不能直接沿用这一迹公式。

## 4　快匹配为什么需要精确四阶矩

使用瞬时匹配 $w=\sqrt p\,h$ 时，有效幅度为 $\sqrt p\,h^Hh$。其波动功率为 $p\operatorname{Var}(\lVert h\rVert^2)$。若直接把复合信道看成具有相同均值和协方差的高斯向量，就遗漏了随机末段造成的条件方差起伏。

置 $L=\lVert h\rVert^2$，$Z=\lVert z\rVert^2$。给定 $r$ 时，每个元素的平方模是常数、线性高斯项与平方项之和。线性项与中心化平方项的协方差为零，方差分别为 $2f|z_n|^2$ 和 $f^2$。对独立元素求和，

$$
\begin{aligned}
\mathbb E[L\mid r]&=Z+Nf,\\
\operatorname{Var}(L\mid r)&=2fZ+Nf^2,\\
\mathbb E[L^2\mid r]&=Z^2+2(N+1)fZ+N(N+1)f^2 .
\end{aligned}
$$

下一步需要 $Z,f$ 的联合矩。对 $\xi\sim\mathcal{CN}(0,v_R I)$，将 $Z$ 写成

$$
Z=\lVert m\rVert^2+2\operatorname{Re}(m^HA\xi)+\xi^HA^HA\xi .
$$

$f$ 的随机部分同样由 $2v_a\operatorname{Re}(\bar r^H\xi)$ 与 $v_a\xi^H\xi$ 组成。两线性实部项的协方差由 $\mathbb E[\xi\xi^H]=v_R I$ 和 $\mathbb E[\xi\xi^\top]=0$ 给出。对 Hermitian 矩阵 $F,H$，中心化二次项的协方差为 $v_R^2\operatorname{tr}(FH)$。展开元素时，四个因子的两种复高斯配对中，乘积均值恰好抵消一种。奇数阶的混合项为零。因此

$$
\begin{aligned}
\mathbb E Z&=\lVert m\rVert^2+\operatorname{tr}B,\\
\operatorname{Var}(Z)&=2m^HBm+\operatorname{tr}(B^2),\\
V_f=\operatorname{Var}(f)&=M v_a^2 v_R(2\beta_R-v_R),\\
H_{Zf}=\operatorname{Cov}(Z,f)
&=v_a v_R\left[\operatorname{tr}B+2\operatorname{Re}(m^Hc)\right].
\end{aligned}
$$

将它们代入全方差公式，先保留条件方差再计入条件均值的波动，

$$
\begin{aligned}
V=\operatorname{Var}(L)
&=2\mathbb E[fZ]+N\mathbb E[f^2]+\operatorname{Var}(Z+Nf)\\
&=2m^HCm+\operatorname{tr}(C^2)\\
&\quad+2(N+1)H_{Zf}+N(N+1)V_f,\\
q=\mathbb E L&=\operatorname{tr}Q,\qquad
\mathbb E L^2=q^2+V .
\end{aligned}
$$

[主求解器](../moments.py#L120-L132)用 $V$ 直接计算自干扰。[稠密回放](../replay.py#L45-L60)先组装原始四阶矩。[本章算例](example.py#L17-L38)再把随机末段改写为实高斯二次型，独立检查上面的合并结果。

**纯级联的极限检验。** 只看一根天线、一个子面，关掉直达，令两段都是独立单位方差的零均值复高斯信道。此时 $h=E\phi r$，故 $\mathbb E|h|^2=1$，$\mathbb E|h|^4=\mathbb E|E|^4\mathbb E|r|^4=4$。若把它换成相同二阶矩的单个复高斯变量，四阶矩只剩 2。代入上面的公式，$C=1$、$H_{Zf}=0$、$V_f=1$，得 $V=3$、$q^2+V=4$。这个例子中差异全部来自条件方差本身的波动。

**关掉 RIS 的极限检验。** 此时 $c=B=0$，$f=v_d$ 为常数，故

$$
\mathbb E L^2=\lVert d\rVert^4+2(N+1)v_d\lVert d\rVert^2+N(N+1)v_d^2 .
$$

令 $N=1$、$d=1$、$v_d=2$，三项给出 $1+8+8=17$。按原式 (45c) 印刷形式直接退化，中间项的系数为 $N+1$，得到 13。所核对的旧 TTS 程序又是另一种展开，直接路径的自干扰少了 $v_d\lVert d\rVert^2$，同例还原为四阶矩会得到 15。这一区别能防止把论文排式和旧程序实现的数值影响混在一起。另见[用有理数检验四条公式的标量极限](../../../strict/validation/cooperative-figures-20261229/identities.py#L29-L59)，其中四阶矩示例取单位方差。

## 5　三类波束怎样占用同一组预算

先写联合设计问题

$$
\begin{aligned}
&\max_{\{w_{ji}\},\{\phi_u\}}\ \min_u\gamma_u\\
&P_j=\sum_i\mathbb E\lVert w_{ji}\rVert^2\le P_j^{\max},\quad \forall j,\\
&G=\sum_{j,i}\mathbb E|\ell_j^H w_{ji}|^2\le\zeta,\\
&|\phi_{up}|=1,\quad\forall u,p.
\end{aligned}
$$

固定相位以后，内层只改变波束或功率。$G$ 是所有星、所有用户在同一保护站的总泄漏，不能给每颗星各用一次 $\zeta$。$P_j$ 逐星限制，不能把三颗星的 150 W 随意互借。

### AP　任意统计波束

AP 在当前统计状态下选取确定性向量。将 $Q_{ju}=m_{ju}m_{ju}^H+C_{ju}$ 代入第 1 节，

$$
\begin{aligned}
S_u&=\sum_j |m_{ju}^Hw_{ju}|^2,\\
D_u&=o_u+\sum_j w_{ju}^HC_{ju}w_{ju}
+\sum_{j,i\ne u}w_{ji}^HQ_{ju}w_{ji},\\
P_j&=\sum_i\lVert w_{ji}\rVert^2,\qquad
G=\sum_{j,i}w_{ji}^H\Psi_j w_{ji}.
\end{aligned}
$$

这就是[式 (10) 的正项计算](../moments.py#L91-L100)。AP 能自由选向，不观测每次快衰落再调波束。

### MR　按统计均值或瞬时信道匹配

写 $w_{ji}=\sqrt{p_{ji}}b_{ji}^{\mathrm{MR}}$。用 $q_{ji}=\mathbb E\lVert b_{ji}^{\mathrm{MR}}\rVert^2$ 表示功率换算系数，$\ell_{ji}^{\mathrm{cost}}$ 为单位 $p_{ji}$ 引起的保护站泄漏。下表省略星下标，$F_{ui}$ 表示流 $i$ 对用户 $u$ 分母的贡献系数。

| 每个系数的含义 | MR-S | MR-TTS |
|---|---|---|
| 匹配向量 $b_i^{\mathrm{MR}}$ | $m_i$ | $h_i$ |
| 功率换算 $q_i$ | $m_i^Hm_i$ | $\operatorname{tr}Q_i$ |
| 单位 $p_i$ 的可预测功率 | $q_i^2$ | $q_i^2$ |
| 自干扰 $F_{uu}$ | $m_u^HC_um_u$ | 第 4 节的 $V_u$ |
| 其他用户 $F_{ui}$，$i\ne u$ | $m_i^HQ_um_i$ | $\operatorname{tr}(Q_uQ_i)$ |
| 泄漏 $\ell_i^{\mathrm{cost}}$ | $m_i^H\Psi m_i$ | $\operatorname{tr}(\Psi Q_i)$ |

例如快匹配不同用户的项，先对用户 $u$ 条件平均得 $h_i^H Q_u h_i$，再对用户 $i$ 取期望得 $\operatorname{tr}(Q_uQ_i)$。这个步骤依赖不同用户散射独立。$i=u$ 时不能把同一个随机向量当两份独立样本，必须使用四阶矩。

还原下标后，两种匹配共享[同一个评价入口](../moments.py#L106-L137)，

$$
\begin{aligned}
S_u&=\sum_j p_{ju}q_{ju}^2,\qquad
D_u=o_u+\sum_{j,i}p_{ji}F_{jui},\\
P_j&=\sum_i p_{ji}q_{ji},\qquad
G=\sum_{j,i}p_{ji}\ell_{ji}^{\mathrm{cost}}.
\end{aligned}
$$

因此 $p_{ji}$ 是慢时标系数，$p_{ji}q_{ji}$ 才是平均瓦数。原式 (27c) 与 (43c) 分别取有效信号系数的平方根，对应 $q_i$。若照式 (30d) 的下标改取统计匹配的总自接收功率系数，会得到 $q_i^2+m_i^HC_i m_i$，与发射端所需的 $q_i$ 不同。快匹配若改用 $\sqrt{\mathbb E L^2}$，它等于 $\sqrt{q^2+V}\ge q$，会额外收紧发射预算。

快匹配使用瞬时信道和慢功率系数，发射功率与保护站干扰都在**平均意义**下受限。一次信道实现完全可能超出这两个平均限值。若硬件有峰值上限，需要加入逐时隙归一化或限幅，并重新计算有效信道矩。

### 一条应当成立的方案排序

固定同一组相位和预算，把 MR-S 的任一组匹配波束原封不动交给 AP，发射功率、保护站泄漏和各用户 SINR 完全相同。因此固定相位的 AP 最优值至少等于该相位的 MR-S 最优值。这给出了图中 AP-AO 与 MR-S-PA 的一致性检验，因为后者恰好沿用前者的相位。该论证无法直接比较 AP-AO 和自行搜索另一组相位的 MR-S-TS。它也无法覆盖瞬时匹配，后者的波束随随机信道变动，超出了确定性 AP 波束集合。反过来，快匹配的方向又不能像 AP 那样任意选择。因而没有一条仅凭“知道瞬时信道”就能断言 MR-TTS 必胜的排序定理。

## 6　固定相位后，怎样同时给出可行值和上界

### 原文的二次变换

为了看出式 (13) 至 (15)、(30) 至 (32) 的共同思路，设 $\alpha_u$ 的第 $j$ 个分量为 $\mathbb E a_{juu}$，则 $S_u=\lVert \alpha_u\rVert^2$。因为 $D_u>0$，配方得到

$$
\begin{aligned}
2\operatorname{Re}(\nu_u^H\alpha_u)-D_u\lVert \nu_u\rVert^2
&=\frac{S_u}{D_u}
-D_u\left\lVert \nu_u-\frac{\alpha_u}{D_u}\right\rVert^2 .
\end{aligned}
$$

左边是 SINR 的下界，取 $\nu_u=\alpha_u/D_u$ 恰好贴住当前值。对 AP，固定相位和辅助向量 $\nu_u$ 后，$\alpha_u$ 关于波束线性，$D_u$ 为凸二次型加常数，左边关于波束为凹函数。对 MR，可把 $\alpha_u$ 的元素写成 $\sqrt{p_{ju}}q_{ju}$，从而取非负实辅助变量。固定辅助变量时，左边是根号函数的非负加权和减去仿射项。每轮在每名用户的这个凹下界上最大化公共门限，就得到文中发射端迭代的原理。AP 分子为秩一时，直接用标量有效幅度即可，免去对奇异秩一矩阵做正定分解。

本轮改用显式可行值与上界夹住同一个固定相位问题。给定相位，把每个星和用户组成一条流 $l=(j,i)$，用真实平均瓦数 $x_l$ 作变量。AP 写为 $w_{ji}=\sqrt{x_l}v_l$，$\lVert v_l\rVert=1$。MR 取 $x_l=p_{ji}q_{ji}$，要求 $q_{ji}>0$。若统计均值完全消失，应先移除无法发送的统计匹配流。

### 固定方向的线性可行性问题

令 $A_{lu}$ 为流 $l$ 每瓦对用户 $u$ 的有效信号贡献除以 $o_u$，仅 $u=i$ 非零。令 $B_{lu}$ 为每瓦的**总接收功率**贡献除以 $o_u$，包含有效信号。令 $H_{lr}$ 是每瓦占用第 $r$ 个预算的比例，第 0 列为泄漏除以 $\zeta$，第 $j$ 列对属于星 $j$ 的流为 $1/P_j^{\max}$，否则为零。下文 $A,B$ 专指流量系数表。

例如 MR 的两项系数为

$$
A_{lu}=\frac{\mathbf 1_{\{u=i\}}q_{ji}}{o_u},\qquad
B_{lu}=\frac{F_{jui}}{q_{ji}o_u}+A_{lu}.
$$

令 $\xi_u=\gamma_u/(1+\gamma_u)$。从第 1 节的 $S_u/T_u$ 直接得到

$$
\xi_u=\frac{(A^\top x)_u}{1+(B^\top x)_u},\qquad
x\ge0,\quad H^\top x\le\mathbf 1 .
$$

目标 $\min_u\xi_u\ge\xi$ 当且仅当 $(A-\xi B)^\top x\ge\xi\mathbf 1$。固定方向时这全是线性约束。实现中的[功率分配](../power.py#L149-L178)最大化能同时放在右端的 $\eta$，以 $\eta\ge\xi$ 判断可行性，用线性规划的对偶量更新 $\xi$。最后把非负功率按最大预算占用率统一缩放到边界，再按原始物理式计算六个 $\gamma_u$。这样得到可实发的下界。

### 对所有允许方向都有效的上界

取两组非负权重 $t,\rho$，分别满足 $\sum_u t_u=1$ 和 $\sum_r\rho_r=1$。对每条流和允许方向定义

$$
z=\sup_{l,v_l}\frac{A_l t}{B_l t+H_l\rho}.
$$

这些权重分别衡量用户和资源的边际代价，代码称它们为价格。对任何可行发射方案，把每条流的不等式乘 $x_l$ 再求和，

$$
\begin{aligned}
\left(\min_u\xi_u\right)(1+x^\top Bt)
&\le x^\top At\\
&\le z(x^\top Bt+x^\top H\rho)\\
&\le z(1+x^\top Bt).
\end{aligned}
$$

因此 $0\le z<1$ 时，$\min_u\gamma_u\le z/(1-z)$。这个证明对任意合法价格都成立。找到好价格能缩小间隙，证明本身不依赖外部求解器是否宣告最优。

MR 的比值用第 5 节的系数直接取最大。对 AP，定义

$$
R_j=\sum_u\frac{t_u Q_{ju}}{o_u}
+\frac{\rho_0\Psi_j}{\zeta}+\frac{\rho_j I_N}{P_j^{\max}} .
$$

对流 $(j,i)$ 的比值为

$$
\frac{t_i}{o_i}\frac{|m_{ji}^H v|^2}{v^H R_jv}
\ \le\ \frac{t_i}{o_i}m_{ji}^H R_j^{-1}m_{ji}.
$$

由于当前模型有正的白散射方差，$R_j$ 正定。用 $R_j^{1/2}v$ 与 $R_j^{-1/2}m_{ji}$ 的柯西不等式即可得到上式。取 $v$ 沿 $R_j^{-1}m_{ji}$ 可取等号，故[方向求解](../power.py#L54-L68)检查了所有 AP 方向，而非仅对一组候选向量估计上界。程序用线性方程求方向，无需显式求逆。

[价格与功率主循环](../power.py#L181-L221)先尝试均衡每用户的最高比值。未闭合时，MR 转线性规划，AP 用带约束的价格优化和功率分配。仍有明显间隙时，[价格修正](../propagation/wave_prices.py#L10-L79)至多做 32 轮，把已发现的方向加入价格约束，再对全部方向求最大比值。以可行最低 SINR 为 $L_b$、上界为 $U_b$，程序要求

$$
-10^{-9}\ \le\
\frac{U_b-L_b}{\max(1,U_b)}
\ \le\ 2\times10^{-7}.
$$

负侧微小宽限用于浮点舍入。瓦数和归一化泄漏的绝对检查宽限分别为 $10^{-7}$ W 和 $10^{-8}$。这些是**给定最终相位**和相应波束类别的数值检验。它们不限制其他相位能达到的最大值。

## 7　相位梯度和外层停止

### 从复幅度回到实角度

定义 $L_{jup}=a_{ju} b_{ju,p}\bar r_{u,p}$，$k_{up}=g_{R,u,p}\bar r_{u,p}$。于是

$$
\frac{\partial m_{ju}}{\partial\theta_{up}}=\mathrm{i}\phi_{up}L_{jup},
\qquad
\frac{\partial\bar g_u}{\partial\theta_{up}}=\mathrm{i}\phi_{up}k_{up}.
$$

对任意实目标 $F$，若复微分写成

$$
\mathrm dF=2\operatorname{Re}\!\left[
\sum_{j,u} a_{ju}^{\prime H}\mathrm dm_{ju}
+\sum_u b_u^{\prime *}\mathrm d\bar g_u\right],
$$

则[统一的角度反传](../moments.py#L76-L79)是

$$
\frac{\partial F}{\partial\theta_{up}}=
-2\operatorname{Im}\!\left[
\phi_{up}\left(\sum_j a_{ju}^{\prime H}L_{jup}
+b_u^{\prime *}k_{up}\right)\right].
$$

单位圆上第 $p$ 个分量的切向量为 $\mathrm{i}\phi_p\,\mathrm d\theta_p$。实角度导数等于复梯度在这个单位切向量上的实内积，所以和原文在单位模流形上的一阶方向一致，步长选择和更新轨迹可以不同。这个负号来自 $\operatorname{Re}(\mathrm{i}z)=-\operatorname{Im}(z)$。每次在实角度上更新，再映射回单位圆，因而无需对幅度加罚。

### AP-AO 的分块更新

固定波束时，用户 $u$ 的面板只影响自身接收式。保护站模型没有 RIS 反射项，预算也与该相位无关，因此可分别提高每名用户的 SINR。置 $z_{ji}=w_{ji}^H m_{ju}$，微分为

$$
\begin{aligned}
\mathrm dS_u&=2\operatorname{Re}\sum_j z_{ju}^*w_{ju}^H\mathrm dm_{ju},\\
\mathrm dD_u&=2\operatorname{Re}\!\left[
\bar g_u^*\mathrm d\bar g_u+
\sum_{j,i\ne u} z_{ji}^*w_{ji}^H\mathrm dm_{ju}\right],\\
\mathrm d\gamma_u&=\frac{\mathrm dS_u-\gamma_u\,\mathrm dD_u}{D_u}.
\end{aligned}
$$

[单用户相位目标](../angles.py#L42-L61)使用上述商法则。[交替循环](../angles.py#L92-L125)从无面板的 AP 波束出发，每轮更新六块面板，再重解第 6 节的发射端问题。相位更新不降且发射端精确求优时，上轮波束仍可行，故每轮最低 SINR 不降。实际实现检查数值容差，外层至多 100 轮，当相邻最低 SINR 之差的绝对值除以 $\max(10^{-8},\gamma_{\mathrm{prev}})$ 小于 $10^{-5}$ 时停止。

### MR-TS 的耦合目标

匹配波束随各自面板变化。改变一块 RIS 后，其他用户受到的干扰以及保护站泄漏都可能变化。固定 $p$，沿用原式 (33)、(47) 的平滑最小值和双侧平方罚项，

$$
F_\mu=-\mu\log\sum_u e^{-\gamma_u/\mu}-(G-\zeta)^2,
\qquad \mu>0.
$$

设 $a=\min_u\gamma_u$。从 $1\le\sum_u e^{(a-\gamma_u)/\mu}\le U$ 得到**未加罚项**的平滑值落在 $[a-\mu\log U,a]$。对数为自然对数，计算时先减去最小值以免指数下溢。定义

$$
\begin{aligned}
\omega_u&=\frac{e^{(a-\gamma_u)/\mu}}{\sum_i e^{(a-\gamma_i)/\mu}},\\
\mathrm dF_\mu
&=\sum_u\frac{\omega_u}{D_u}(\mathrm dS_u-\gamma_u\,\mathrm dD_u)
-2(G-\zeta)\mathrm dG .
\end{aligned}
$$

[目标与权重](../angles.py#L64-L77)传给[矩的导数](../moments.py#L139-L157)。为避免长式中交叉项漏算，按第 5 节表格逐行微分即可。以下省略星下标。

$$
\begin{aligned}
\mathrm dQ_i &= (\mathrm dm_i)m_i^H+m_i(\mathrm dm_i)^H,\qquad
\mathrm dq_i=2\operatorname{Re}(m_i^H\mathrm dm_i),\\
\mathrm d(q_i^2)&=2q_i\,\mathrm dq_i,\qquad
\mathrm d\ell_i^{\mathrm{cost}}=2\operatorname{Re}(m_i^H\Psi\,\mathrm dm_i),\\
\mathrm dF_{ui}^{\mathrm{S}}
&=m_i^H(\mathrm dQ_u)m_i+
2\operatorname{Re}(m_i^HQ_u\,\mathrm dm_i),\quad i\ne u,\\
\mathrm dF_{ui}^{\mathrm{TTS}}
&=\operatorname{tr}\!\left[(\mathrm dQ_u)Q_i+Q_u(\mathrm dQ_i)\right],\quad i\ne u.
\end{aligned}
$$

自干扰单独处理。由于 $\mathrm dc=\mathrm dm$ 而 $C$ 不变，统计匹配与瞬时匹配分别给出

$$
\begin{aligned}
\mathrm dF_{uu}^{\mathrm{S}}&=2\operatorname{Re}(m^HC\,\mathrm dm),\\
\mathrm dV&=4\operatorname{Re}(m^HC\,\mathrm dm)\\
&\quad+4(N+1)v_a v_R
\operatorname{Re}\left[(m+c)^H\mathrm dm\right].
\end{aligned}
$$

第二行末项来自 $H_{Zf}$。只微分等协方差高斯近似会漏掉它。罚函数在 $G<\zeta$ 时同样施加代价。固定系数调整相位还会改变 $q_i$，因此中间试探点不保证功率和泄漏同时可行。**最终必须在新相位上重分配功率**，再用原始指标判定。

### 从论文流程到这次可复算的搜索

- **PA** 使用 AP-AO 已选出的相位，再为 MR-S 或 MR-TTS 单独重分配功率。**TS** 从各自无 RIS 的系数出发独立找相位，不复用 AP-AO 的结果。
- [两阶段程序](../angles.py#L128-L146)先在 $\mu=1$ 下做一次相位优化，刷新功率，然后固定该系数，按 $\mu=1,1/2,\ldots,1/512$ 做十次相位优化，最后再解功率。论文算法 3 依据改善情况决定是否减半。这里用预定序列以固定搜索流程。
- [角度优化](../angles.py#L16-L39)用实角参数的 L-BFGS-B。每次相位子问题最多调用四次优化器，迭代数合计至多 3,000，显式检查梯度二范数不超过 $10^{-6}$。这是对原文流形搜索的替代实现。
- [起点与筛选](../experiment.py#L33-L57)包括最强直达链路对齐和两组连续均匀相位，后两组采用 `default_rng([3460068, seed])`，`seed` 为 1、2。三者都先按第 2 节补偿末段曲率。筛选优先考虑通过局部停止和功率检查的起点，再比较最低 SINR。所有起点的目标和停止诊断均记录。若全部未通过，仍会保留其中目标较高者，不能据此宣称局部收敛。
- 最后一轮发射端更新可能改变相位梯度。AP 另记更新后各用户梯度范数的最大值。TS 的平滑目标在不同 $\mu$ 下也不是同一函数。这些有限步搜索和三起点结果不构成联合问题的全局最优证明，起点差异也不代表信道抽样方差。

## 8　先在旧状态上隔离差异

[归因代码](../historical_terms.py#L7-L30)仅用于复核历史分支，不进入主求解。旧驱动对每个干扰限值安排两轮试验，部分存档形状却与该版本不符。初始化和 AP 外层分别固定 25 和 20 步，部分 PA 功率分配固定 10 步。这些记录不能用来推断每点实际收敛，也不能据此估计多次独立重复的置信区间。以下检查来自六用户的专项扫点程序。它和早期双星、双用户版本的数组形状及链路增益并不相同。

| 核查点 | 可能影响 | 本轮处理 |
|---|---|---|
| TTS 保护站散射交叉项固定取最后一个用户的直达列 | 反射存在时错误估计 $2v_t\operatorname{Re}(d^Hc)$，误差可正可负 | 逐流用 $\operatorname{tr}(\Psi Q_i)$ |
| TTS-PA 把自接收四阶矩开方作为功率系数 | 比物理平均功率更大，可能人为收紧星上预算 | 用 $\operatorname{tr}Q_i$，与式 (43c) 一致 |
| TTS-PA 在用户间项中把 $\bar f_u\lVert c_i\rVert^2$ 计入两次 | 高估该项干扰，其他分支未必相同 | 直接算 $\operatorname{tr}(Q_uQ_i)$ |
| 旧 TTS 自干扰的手工展开 | 无 RIS 时漏计 $v_d\lVert d\rVert^2$，有 RIS 时还需考虑末段联合矩 | 第 4 节的条件化计算 |
| AP 记录含有更新前的目标，也有按用户保留前后较大值的操作 | 固定同一套波束时，各用户可独立选私有相位。跨不同波束或预算拼接则未必可实现 | 每次用一整组相位和波束复评，无法据此断言原图使用过混合值 |

### 同一个 0.12 保护预算，三种不同的问题

[历史数值记录](../archive.json)中的 `tts_attribution` 保留了旧快匹配系数、修正式和可行恢复的对照。保护限值由同时期保存的 AP 直达状态推定。下面的最低 SINR 全是线性值。

| 操作 | 直达 MR-TTS | 有 RIS 的 MR-TTS-PA | 后者的归一化泄漏 |
|---|---:|---:|---:|
| 用历史系数复算旧状态 | 4.841974 | 7.919422 | 0.120000000 |
| 固定旧相位和系数，换成物理公式 | 4.827652 | 7.900039 | 0.120141809 |
| 只做可行回缩 | 4.827652 | 7.894116 | 0.120000000 |
| 仍固定相位，重新分配功率 | 4.827907 | 7.902758 | 受 0.12 约束 |

第一问是**原状态可行吗**。修正式将第三颗卫星的记账功率从 49.99999986 W 改为 49.85647926 W，星上预算反而有余量。保护站却轻微超限，由直达列索引造成。第二问是**最少改动如何恢复可行**。将所有系数乘

$$
\alpha=\frac{1}{\max\{1,\ \max_j(P_j/P_j^{\max}),\ G/\zeta\}}
=0.9988196551.
$$

信号和 LEO 干扰同比例变化，$o_u$ 保持不变，因此不能直接把 SINR 也乘 $\alpha$。第三问是**能否更好地使用这组相位**。重新分配功率比统一退让多保留了一部分收益。这些数字同时涉及多个系数的更改，只有泄漏偏差能单独指向上述索引项。

有 RIS 的旧存档按地面莱斯因子 0 dB 和原几何复评。下一节使用图 4 正文的 10 dB 和新几何，从头搜索相位。不能把 7.902758 到新结果之间的全部差值都解释为算法改进。直达分支没有面板，这里重新分配得到的 4.827907 可作为跨两组计算的核对点。

## 9　从空目录里的求解源码到图 4 的一个点

从仓库根目录执行以下命令。需要 Python、NumPy 和 SciPy。第一条输出本章摘要，第二条输出同一配置的完整控制变量。两者各自从参数出发，单独运行任一条即可。

```bash
python -B replay/origins/coop/theory/example.py
python -B replay/origins/coop/propagation/wave_solve.py --case 46 --profile sphere
```

[网格定义](../updated/clean_model.py#L35-L68)将图 4 阈值 0.12 对应到 `M046`。每星 50 W，卫星莱斯因子 20 dB，面板末段 10 dB，GEO 30 dB，每面 25 个子面。换为线性因子分别是 100、10、1,000。[求解入口](../propagation/wave_solve.py#L51-L83)按无面板、AP、匹配的顺序构造八种方案。[数表第 370 至 377 行](../propagation/curves.csv#L370-L377)可用于运行后的对照。

| 方法 | 最低 SINR | 最大单星平均功率，W | 保护站泄漏 |
|---|---:|---:|---:|
| AP-NoRIS | 6.116783 | 44.712284 | 0.120000 |
| MR-S-NoRIS | 4.840634 | 50.000000 | 0.120000 |
| MR-TTS-NoRIS | 4.827907 | 50.000000 | 0.120000 |
| AP-AO | 13.423150 | 50.000000 | 0.120000 |
| MR-S-PA | 9.591491 | 50.000000 | 0.120000 |
| MR-TTS-PA | 9.491528 | 50.000000 | 0.120000 |
| MR-S-TS | 9.102149 | 49.960007 | 0.120000 |
| MR-TTS-TS | 9.065962 | 50.000000 | 0.120000 |

### 用另一种计算路线核验四阶矩

[算例中的二次型](example.py#L17-L38)把 $r$ 写成 $R y$。令 $X$ 含有 $2M$ 个独立标准实正态变量，$y=(X^\top,1)^\top$，取

$$
R=\left[\sqrt{v_R/2}\,I_M,\ \mathrm{i}\sqrt{v_R/2}\,I_M,\ \bar r\right].
$$

于是条件均值 $z$ 也可写成 $Z_0y$，其中 $Z_0=AR$ 的最后一列再加上 $d$，这里的 $A$ 回到第 3 节的入射矩阵。$\lVert z\rVert^2$ 和 $f$ 分别为两个实对称二次型 $y^\top F y$、$y^\top H y$。对任一这样的矩阵 $F$，记左上 $2M$ 阶块为 $F_0$，末列去掉末元素为 $f_0$。利用实高斯四次乘积的三种配对，得

$$
\begin{aligned}
\mathbb E[y^\top F y]&=\operatorname{tr}F,\\
\mathbb E[(y^\top F y)(y^\top H y)]
&=\operatorname{tr}F\operatorname{tr}H\\
&\quad+2\operatorname{tr}(F_0 H_0)+4f_0^\top h_0.
\end{aligned}
$$

分别代入 $(F,F)$、$(F,H)$、$(H,H)$ 即得第 4 节条件四阶矩平均所需的三项。这样绕过 $H_{Zf}$ 与 $V_f$ 的合并公式，再减去 $q^2$，逐流核验 18 个自干扰系数。[重组程序](example.py#L41-L89)还用稠密矩阵重组用户间干扰、保护站泄漏和价格上界。

### 从一条流算到六个用户的最低 SINR

以下数字来自[本次独立运行](example.json)。测试目录只放入 13 个公开 Python 源文件。求解后再与[原始状态表](../propagation/sphere/states/multi-042-084.json)中的 `id=46` 对照，八个方案的最低 SINR、价格上界、逐星功率和泄漏均一致。这里重用公开优化器，独立实现的是上面的矩计算和结果检验。

**第一步，核算一条流。** 在 [MR-TTS-PA 的第 1 星、第 1 用户](example.json#L215-L230)上，均值的直接、反射、相干交叉三项和散射迹给出

$$
\begin{aligned}
q_{11}&=\lVert d\rVert^2+\lVert c\rVert^2+
2\operatorname{Re}(d^Hc)+\operatorname{tr}C\\
&\approx0.53667942+0.12150339+0.51068418+0.00590827\\
&\approx1.17477526 .
\end{aligned}
$$

其中交叉项 0.51068418 大于单独的反射均值模平方。第 4 节给出四阶矩 1.38203193，减去 $q_{11}^2$ 得 $V_{11}\approx0.0019350144$。慢系数 $p_{11}\approx11.42853448$ 对应 $p_{11}q_{11}\approx13.42595958$ W 的平均功率，该流向保护站贡献约 0.000368636 的归一化泄漏。它对用户 1 分母的自干扰项约为 $p_{11}V_{11}=0.02211438$。

**第二步，汇总接收端。** 用户 1 的 GEO 直达与反射交叉项为 $-0.00178408$，符号与上面 LEO 的交叉项相反。计入这个量后，GEO 加噪声合计 $o_1=1.06181856$。代入[逐用户分解](example.json#L231-L278)，

$$
\begin{aligned}
\gamma_1&=\frac{\sum_j p_{j1}q_{j1}^2}
{o_1+\sum_j p_{j1}V_{j1}+\sum_{j,i\ne1}p_{ji}F_{j1i}}\\
&\approx\frac{15.77248518}{1.06181856+0.02211438+0.57781063}\\
&\approx9.49152771 .
\end{aligned}
$$

用户 2 的有效信号更强，达到 32.35740852，受到的其他用户干扰也更大，为 2.29317356。六个用户各自的比值均约为 9.49152771，因此本点最低值也是这个数。这里用逐用户复算确认均衡，并未预先假定人人等速率。

**第三步，核查预算和上界。** [三颗星的平均功率](example.json#L279-L286)约为 $(50,0,49.32551313)$ W。联合泄漏为 0.12，固定相位的价格上界为 9.49152771304623，可行最低值为 9.49152771304582。中心星与保护站处在对准位置。这个解对中心星分配零功率，表明“三星协作”允许调度三颗星，但不强制每颗星发射。比较星数时应同时查看预算和实际分配。

**第四步，检查停止条件。** MR-TTS-PA 采用 AP-AO 选出的面板相位。[AP-AO 最佳起点](example.json#L48-L102)的三轮最低 SINR 依次为 13.42291345、13.42314759、13.42315047。末次相对变化约 $2.15\times10^{-7}$，固定相位上界为 13.42315047。各次相位子问题结束时的最大梯度范数约 $1.00\times10^{-7}$，最后更新波束后重测却为 $1.87\times10^{-3}$。因此此处能报告的是目标变化达标及固定相位的精度，不能据此认定联合变量梯度均已消失。

**第五步，独立检验公式。** 18 条流的方差计算与主实现的最大绝对差为 $8.37\times10^{-16}$。[中心差分](example.py#L92-L118)另取种子 1 的均匀角度，固定上述设计的波束或功率，逐角施加 $\pm10^{-5}$ rad 扰动，避免只在梯度接近零的终点检验。用户 1 的 25 个 AP 导数和 $\mu=0.5$ 时全部 150 个 MR-TTS 导数，[最大绝对误差](example.json#L288-L299)分别为 $1.08\times10^{-10}$、$3.85\times10^{-11}$。误差和起点的末位排序可能受数值库版本影响。

### 同一点还可以怎样改进

在信道和其他预算完全相同、仅放宽 $\zeta$ 时，原相位和原功率仍可行，真实最优值不会降低。逐点独立的有限起点搜索没有这个保证。作为[额外的预算连续性实验](../propagation/wave_budget.py)，在每档多试前一档保留下来的相位，并按新门限再解一次功率。这样保留的是一整套可实现的控制量。

在 `M046`，[两种 TS](../propagation/adjacent.csv#L376-L377)都沿用了从 `M037` 保留下来的相位。MR-S-TS 从 9.102149 提高到 9.476242，MR-TTS-TS 从 9.065962 提高到 9.380562。这些值属于[附加搜索对照图](../propagation/adjacent-04.svg)，没有写回主图。相同点上，第 6 节的功率间隙已经很小，仍有这种增益，恰好说明应把固定相位的功率最优性与跨相位的搜索质量分开。

## 10　从公式定位到图表

[主表程序](../propagation/wave_report.py#L62-L68)按物理配置去重，三星 120 个配置各有 8 个端点，单星 96 个配置各有 2 个端点，共 1,152 个。配置被不同图复用，故[曲线表](../propagation/curves.csv)有 1,360 条记录。[纵轴计算](../updated/clean_table.py#L29-L43)直接读取六个用户同一状态的 SINR。图 2 至 11 用线性最小值，图 12 在相同公平设计上求 $\sum_u\log_2(1+\gamma_u)$，单位为 bit/s/Hz，没有另外最大化总速率。

| 图 | 横轴或对照 | 关键计算 |
|---|---|---|
| [2](../propagation/figure-02.svg)、[3](../propagation/figure-03.svg) | 每星功率 0 至 15、0 至 18 dBW，各步 1 dB，卫星和末段因子同为 20 或 0 dB | [换为瓦数](../updated/clean_model.py#L35-L40)后改变第 6 节资源系数 |
| [4](../propagation/figure-04.svg)、[5](../propagation/figure-05.svg) | $\zeta$ 从 0.01 到 0.12，卫星因子 20 或 0 dB | [干扰预算](../power.py#L14-L20)和第 9 节示例 |
| [6](../propagation/figure-06.svg)、[7](../propagation/figure-07.svg) | 每面 5 至 45 个子面，固定 5 行 | [按子面位置重算](../propagation/propagate.py#L35-L46)，$B,\bar f,V_f$ 也随 $M$ 变化 |
| [8](../propagation/figure-08.svg)、[9](../propagation/figure-09.svg)、[10](../propagation/figure-10.svg) | 末段因子从 $-12$ 到 30 dB，分别固定卫星因子 0、10、20 dB | [同时调整均值与散射](../moments.py#L40-L64)，保持总增益不变 |
| [11](../propagation/figure-11.svg)、[12](../propagation/figure-12.svg) | 总计 48 根天线和 150 W，改变星数、单星纬度和阵形 | [架构对照](../updated/clean_model.py#L49-L59)，图 11 比 1.25° 和 2.5°，图 12 仅比 1.25° |
| [13](../clock9/figure-13.svg) | 四种布局、六种算法，按原刊图注固定卫星 10 dB、末段 9 dB | [成组计时](../clock9/README.md)，墙钟与进程 CPU 分开，另保留[两者均为 10 dB 的实验](../propagation/figure-13.svg) |

图 2、3 的卫星因子按图注排序，地面因子按讨论中的成对设置。六用户之外的推广、阵面参考点和单星阵形都需要额外资料才能唯一确定。关于强弱散射、单星与三星的实际比较，可参阅[配对结果与反转案例](../propagation/REPORT.zh.md)。单点重算证明了从模型到图表的计算链可以闭合，不能把该点的性能排序推广到所有几何和莱斯因子。
