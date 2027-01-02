# 从远场外积到逐单元距离的联合重算

[计算与对照](README.md) · [传播约定](../propagation/MODEL.md) · [反射面朝向](../mount/NORMAL.zh.md)

主方案对末段采用球面距离，对卫星长链路采用远场的一阶相位近似。早期[逐单元代入](../propagation/long-links.csv)发现，保留主方案的相位和发射策略时，改变几何后有 606 项需要超过 $10^{-7}$ 的统一功率回缩。此前已经允许[逐流重分配](../propagation/orbit.csv)。这里把每条长链路的距离也放回求解器内，重新选择波束、功率和反射相位。

## D1　只改变相位计算

设从发射参考点到接收参考点的向量为 $v$，发射、接收单元偏移分别为 $p_n,q_m$。令 $\delta=q_m-p_n$，$D=\|v\|$，$l=v^T\delta/D$。逐单元的路径差可以稳定地写为

$$
\|v+\delta\|-D=l+\frac{\|\delta-lv/D\|^2}{\|v+\delta\|+D+l}.
$$

平方差分解即可证明上式。本几何中 $D>\|\delta\|$，分母为正。逐单元指发射阵元与每个可控子面的参考点，保持子面内的效率模型。信道列中的相位指令是物理反射系数的共轭，末段的距离不重复叠加。分式是远场一阶展开略去的项。两阵列间的修正同时依赖 $n,m$，一般不能拆成发射单元一项与接收单元一项。按信道列 $h$ 对应接收式 $h^Hw$ 的约定，把距离修正 $\varepsilon$ 乘以波数 $k$ 后取 $\exp(ik\varepsilon)$，逐元素乘到原复信道。每个发射单元到用户和保护站、每个高轨源到反射子面也用同一算法。[路径程序](../propagation/wave_paths.py)将稳定展开与三维坐标直接计算的距离核对。

除相位外，参考点增益、散射方差、视距因子和子面效率均不变。安装角、地面高度、物理遮挡和校准都没有由路径计算自动确定。高度改变见[独立的净空试验](../elevated/README.md)。

## D2　一般矩阵下的二阶矩和四阶矩

暂略去卫星与用户下标。令 $N$ 为卫星发射阵元数，$M$ 为反射子面数。记 $U\in\mathbb C^{N\times M}$ 为卫星和反射面之间的确定性矩阵。$d,r$ 为直达和末段的均值。三段的圆对称复高斯散射分别用 $\xi,G,z$ 表示，每项方差分别是 $v_d,v_a,v_r$，各项独立。设 $\Phi=\operatorname{diag}(e^{i\theta_m})$。定义

$$
h=d+\xi+(U+G)\Phi(r+z),\qquad
a=U\Phi r,\quad m=d+a.
$$

给定 $z$ 后，条件均值是 $m+U\Phi z$，条件协方差是 $f(z)I_N$，其中 $f(z)=v_d+v_a\|r+z\|^2$。由全协方差公式得到

$$
\begin{aligned}
B&=v_rUU^H,\qquad \bar f=v_d+v_a(\|r\|^2+Mv_r),\\
C&=\operatorname{Cov}(h)=B+\bar f I_N,\qquad
Q=\mathbb E[hh^H]=mm^H+C .
\end{aligned}
$$

单位模反射和各向同性末段散射使 $B$ 与相位无关。多星的末段在同一用户处共享。这里沿用独立数据流、按非相干功率相加的接收模型，逐星边缘矩足以计算相应的功率项。

令 $q=\|m+U\Phi z\|^2$。给定末段，复高斯二次型恒等式给出

$$
\begin{aligned}
\mathbb E[\|h\|^2\mid z]&=q+Nf,\\
\mathbb E[\|h\|^4\mid z]&=q^2+2(N+1)qf+N(N+1)f^2.
\end{aligned}
$$

取期望并减去二阶矩的平方。利用零均值圆复高斯奇数阶矩消失，以及两个中心二次型的协方差等于系数矩阵乘积的迹乘 $v_r^2$，可得

$$
\begin{aligned}
V_f&=v_a^2v_r(2\|r\|^2+Mv_r),\\
H&=\operatorname{Cov}(q,f)
  =v_a v_r\big(\operatorname{tr} B+2\operatorname{Re}m^Ha\big),\\
\operatorname{Var}(\|h\|^2)
 &=2m^HCm+\operatorname{tr}(C^2)+2(N+1)H+N(N+1)V_f.
\end{aligned}
$$

式中 $\operatorname{tr}(C^2)=\operatorname{tr}(B^2)+2\bar f\operatorname{tr}B+N\bar f^2$。若 $U$ 的秩为一，$\operatorname{tr}(B^2)=(\operatorname{tr}B)^2$。一般情况下 $(\operatorname{tr}B)^2-\operatorname{tr}(B^2)=2\sum_{i<j}\lambda_i(B)\lambda_j(B)$，两项的下标不同，特征值可以相同。把秩一等式用于高秩矩阵会高估自干扰。数值上直接算方差，可以减少两个很大的四阶量相减的损失。

## D3　把均值和协方差接回功率约束

考虑卫星的一条发往用户 $k$ 的数据流，对用户 $i$ 的总接收功率系数用 $T_{ik}$ 表示。下表省去标量功率系数。保护站矩阵记为 $\Psi$，自干扰等于 $T_{kk}$ 减去有用功率。

| 发射策略 | 有用功率 | 发射功率 | 保护站泄漏 |
| --- | --- | --- | --- |
| 确定性波束 $w_k$ | $\lvert m_k^Hw_k\rvert^2$ | $\|w_k\|^2$ | $w_k^H\Psi w_k$ |
| 统计匹配 $w_k=m_k$ | $\|m_k\|^4$ | $\|m_k\|^2$ | $m_k^H\Psi m_k$ |
| 快匹配 $w_k=h_k$ | $(\operatorname{tr}Q_k)^2$ | $\operatorname{tr}Q_k$ | $\operatorname{tr}(\Psi Q_k)$ |

**什么时候能用迹积。** 同一用户的多星链路共享末段。由 D2，在各星散射独立时，不同卫星间仍有 $\operatorname{Cov}(h_{ji},h_{\ell i})=v_r U_{ji}U_{\ell i}^H$。这里按星独立编码，接收时非相干地相加各路功率。对不同用户，三段散射分别独立。保护站只接收直达信号，按[总模型](../theory/README.md)即使和用户 3 同址也假设散射独立。快匹配的功率和泄漏是统计平均值。若只保证不相关，迹积可能失效。例如标量信道 $h_i=Gz_i,\ h_k=Gz_k$，三个因子相互独立且为标准圆复高斯。信道不相关，边缘功率都是一，但 $\mathbb E|h_i^*h_k|^2=\mathbb E|G|^4=2$。共享散射的部署需要另算交叉四阶矩。

确定性波束使用 $T_{ik}=w_k^HQ_iw_k$。快匹配在不同用户间使用 $T_{ik}=\operatorname{tr}(Q_iQ_k)$，同一用户必须改用 D2 的四阶矩。高轨直达与级联视距分量先相加后取模方，再加上随机方差、接收机噪声。其总和记为 $\eta_i$，对本次流功率更新而言是常数。

取用户权重 $t_i$ 与资源价格 $\rho_\ell$，两组各自非负、各自和为一。令卫星 $j$ 的功率上限是 $P_j$，保护门限是 $I_0$。对给定相位，在可任意选波束的 AP 子问题中定义

$$
R_j=\sum_i\frac{t_i}{\eta_i}Q_{ji}
    +\frac{\rho_0}{I_0}\Psi_j+\frac{\rho_j}{P_j}I_N .
$$

这里直达散射方差严格为正，$\eta_i>0$，$t_i$ 至少有一项为正，故 $R_j$ 正定。均值为零的流没有确定性有用功率，可直接关闭。对非零均值的流，最大加权有用功率与总代价比为 $(t_k/\eta_k)m_{jk}^HR_j^{-1}m_{jk}$。这是用 $R_j^{1/2}$ 白化后应用 Cauchy–Schwarz 的结果。对应方向正比于 $R_j^{-1}m_{jk}$。因此[上行价格法](../propagation/MODEL.md)的结构保留，只需把原有的秩一收缩替换为稠密协方差收缩。

## D4　一般矩阵下的相位导数

把所有用户的指令按实角度求导。对固定发射波束，用户 $i$ 关于自己面板的确定性投影为 $s_{jk}=w_{jk}^Hm_{ji}=d_{jk}+c_{jk}^T\phi_i$，其中 $c_{jk}^T=w_{jk}^HU_{ji}\operatorname{diag}(r_i)$，$\phi_i$ 是命令向量。高轨投影写成 $g_i=g_{0i}+c_{gi}^T\phi_i$。将不依赖这块面板相位的噪声及方差合并为 $b_i$，得到

$$
\begin{aligned}
D_i&=b_i+|g_i|^2+\sum_j\sum_{k\ne i}|s_{jk}|^2,\qquad
\gamma_i=\sum_j|s_{ji}|^2/D_i,\\
L_i&=\sum_j s_{ji}^*c_{ji}
 -\gamma_i\Big(g_i^*c_{gi}+\sum_j\sum_{k\ne i}s_{jk}^*c_{jk}\Big),\\
\nabla_{\theta_i}\gamma_i&=-2\operatorname{Im}(\phi_i\odot L_i)/D_i.
\end{aligned}
$$

由于暂时固定了发射波束，每个面板只影响对应用户的投影，可以逐个更新。之后重新优化发射端，原相位在新波束下可能尚有改进空间。程序分开记录每个角度子问题、外层变化和最后一轮更新波束后的角度梯度。

匹配波束还随信道均值或二阶矩改变。令实函数的复余切向量 $b$ 满足 $dF=2\operatorname{Re}(b^Hdm)$，则 $m^HCm$ 贡献 $Cm$，$\operatorname{tr}(Q_iQ_k)$ 关于 $m_k$ 贡献 $Q_i m_k$。对 D2 的自干扰方差，$dm=da$，关于 $m$ 的余切向量为

$$
2Cm+2(N+1)v_av_r(m+a).
$$

把每一项按平滑最弱用户、功率和保护站代价的实系数加权。设 $\bar m_{ji}$ 和 $\bar g_i$ 是合并后的余切向量，$J_{ji}=U_{ji}\operatorname{diag}(r_i)$，则

$$
\nabla_{\theta_i}F=-2\operatorname{Im}
\left(\phi_i\odot
\left[\sum_j J_{ji}^{\mathsf T}\bar m_{ji}^*+c_{gi}\bar g_i^*\right]\right).
$$

[梯度试验](test_exact.py)单独检查了去掉曲率后的退化情形、物理轨道距离以及人为打散各项相位的高秩矩阵。人工控制只检验导数与矩恒等式，不参与仿真图。物理情形中长链路曲率较小，单用物理样本检验很难发现错误地保留了秩一公式。


## D5　固定相位的上界如何用于相位精修

约定所有接收功率都在线性域。令 $S_i$ 为有用功率，$D_i$ 为自干扰、其他流、外来干扰和噪声之和，$T_i=S_i+D_i-\eta_i$ 为卫星产生的总功率。令 $C_\ell$ 为保护站干扰或各星发射功率除以各自预算的比值，$C_\ell\le1$。给定相位和单位单纯形上的权重 $t,\rho$，令 $\lambda_i=t_i/\eta_i$。

若任意单流的加权有用功率都不超过加权总功率加资源成本的 $\xi$ 倍，按流相加得

$$
\sum_i\lambda_i S_i\le\xi\left(\sum_i\lambda_i T_i+
                       \sum_\ell\rho_\ell C_\ell\right)
 \le\xi\sum_i\lambda_i(S_i+D_i).
$$

第二步用到 $\sum_i\lambda_i\eta_i=1$。所以至少一个用户满足 $S_i/(S_i+D_i)\le\xi$。取 $0<\xi<1$，最小 SINR 的上界为 $\xi/(1-\xi)$。AP 用 D3 的最大 Rayleigh 比逐流取上确界。MR 的方向给定，只需取所有流的统计功率比的最大值。

令 $\gamma$ 为功率步取得的最低 SINR。若上下界相等并且满足局部正则性，最优发射解处的加权等式可写为

$$
\mathcal L=\sum_i\lambda_i(S_i-\gamma D_i)
      -\gamma\sum_\ell\rho_\ell(C_\ell-1)=0.
$$

这是将上面的逐流不等式乘以 $1+\gamma$ 后重排。由互补松弛 $\rho^\mathsf T C=1$，$\sum_i\lambda_iD_i\ge\sum_i\lambda_i\eta_i=1$。取满足互补松弛和驻点条件的乘子，在基准点冻结 $\lambda,\rho$。令 $\theta$ 为所有相位的实角向量。对最优值求导，发射参数微分的系数因驻点与活动约束消去，$\partial_\gamma\mathcal L=-\sum_i\lambda_iD_i$，所以

$$
\nabla_\theta\gamma=
\frac{\sum_i\lambda_i(\nabla_\theta S_i-\gamma\nabla_\theta D_i)
 -\gamma\sum_\ell\rho_\ell\nabla_\theta C_\ell}
 {\sum_i\lambda_iD_i}.
$$

对 AP，固定波束后资源成本与相位无关。对 MR，方向会随相位移动，最后一项一般非零。计算此式时仍要在 $D_i$ 中保留 $\eta_i$ 对相位的导数。冻结乘子不等于冻结高轨干扰。代码另用微扰检验固定乘子下的导数。

在天线功率和保护约束同时切换、起作用的数据流改变或乘子不唯一时，不保证上述表达式仍是光滑值函数的唯一梯度。此时它只负责提议下一组相位。每次都按实际预算重算可行功率并检验上界，再决定是否接受。固定相位下的上界没有对其他相位取上确界，不能证明最终解全局最优。

## D6　为什么放宽预算后旧解仍有用

设除预算外的所有物理参数相同。策略类别 $m$ 的可行集合为 $\mathcal X_m(P,I_0)$，若每颗星的预算和保护站容限都不减，则

$$
\mathcal X_m(P,I_0)\subseteq\mathcal X_m(P',I'_0).
$$

所以优化后的最弱 SINR 不应下降。对具体已知解，仍可采用它的命令和发射系数，达到原值。若固定该命令在新预算下重新做功率分配，最佳值至少一样高。在同一几何组内对每个预算使用共同的有限相位集 $\mathcal H$。记某组相位下独立取得的可行值和上界为 $L(h),U(h)$，得到

$$
\max_{h\in\mathcal H} L(h)\le
\max_{h\in\mathcal H}\gamma^\star(h)\le
\max_{h\in\mathcal H} U(h).
$$

较松预算下左端若比原值低得超过功率步精度，需要排查物理输入、候选集或功率解。这是用实际策略检验单调性的办法。和速率只对入选的公平性方案计分，不必随约束放宽而单调。PA 必须跟随本档 AP 相位，换档后允许的相位可能改变，因而不能直接套用相同推论。

单星 $1.25^\circ$、$6\times8$ 阵形、低轨和地面因子 20 与 10 dB 的例子说明了区别。在保护门限 0.10 时，MR-TTS 两阶段解达到 0.445307。把门限改为 0.11，用相同三组初始指令独立求解，第二次功率刷新选出的最低值仅为 0.220208。前一策略仍可行。两个固定相位功率问题都算准了，也不能由后一个数值推断真正的物理退化。两阶段的中间功率点、相邻预算和其他方法的相位可以作为新增候选。各候选均在自己的接收条件下重新定价，不能直接挪用另一个配置的纵坐标。



## D7　固定相位时，价格上界能达到吗

**先恢复物理波束。** 给每条独立数据流一个发射协方差 $X_{jk}\succeq0$，暂不要求它等于 $ww^H$。有用功率、总接收功率和资源消耗都对各 $X$ 线性。对任意一流略去下标，令 $m$ 是所服务用户的均值。取

$$
w=\begin{cases}
Xm/\sqrt{m^HXm}, & m^HXm>0,\\
0,&m^HXm=0.
\end{cases}
$$

有 $|m^Hw|^2=m^HXm$。把 $v^HXm$ 写成两个向量 $X^{1/2}v$ 和 $X^{1/2}m$ 的内积，Cauchy–Schwarz 不等式给出 $|v^Hw|^2\le v^HXv$，所以 $ww^H\preceq X$。各用户总功率、发射开销和保护站泄漏均不增，有用项完全保留。即使入射矩阵 $U$ 是高秩矩阵，这一步也成立。关键是有用功率只依赖一个均值方向，且各流功率独立叠加。

**再证明存在紧上界。** 用 $A_{\ell,jk}\succeq0$ 表示已除以预算的资源系数矩阵，令 $\mathcal K$ 包含所有 $X_{jk}\succeq0$ 且 $C_\ell=\sum_{jk}\operatorname{tr}(A_{\ell,jk}X_{jk})\le1$ 的设计。每颗卫星都有有限功率上限，所以 $\mathcal K$ 紧且凸。定义

$$
F(\xi)=\max_{X\in\mathcal K}\min_i(S_i-\xi T_i)/\eta_i.
$$

目标是最大化所有用户都能达到的有用功率占比 $S_i/(T_i+\eta_i)$。共同占比 $\xi$ 可行恰好等价于 $F(\xi)\ge\xi$。由于 $F$ 连续非增，最优占比满足 $F(\xi^\star)=\xi^\star$。把取最小改为在用户权重单纯形 $\Delta$ 上取最小。加权表达式对 $X,t$ 双线性，两侧可行集紧凸，可交换极大和极小。固定 $t$ 后，取足够小的 $X_{jk}=\epsilon I$ 有严格可行性，半定规划的强对偶得到

$$
\begin{aligned}
F(\xi)&=\min_{t\in\Delta,\ z\ge0}\ \sum_\ell z_\ell,\\
\lambda_km_{jk}m_{jk}^H
 &\preceq \xi\sum_i\lambda_iQ_{ji}+\sum_\ell z_\ell A_{\ell,jk},
 \qquad \lambda_i=t_i/\eta_i .
\end{aligned}
$$

当 $0<\xi^\star<1$ 时，取 $\rho=z/\xi^\star$。价格之和恰为一，矩阵约束等价于 D5 对每个单位方向的逐流不等式。MR 的方向固定，只剩非负功率，按同一思路使用线性规划即可。理论上存在达到上界的价格，数值程序可能没有找到。反射相位也在变化时，不存在由此得到的全局最优性结论。

## D8　用三种余量和两种预算方向检查结果

在给定相位下，$u$ 是逐流价格给出的 SINR 上界，$\gamma$ 是实测最低值，$Z=\sum_i\lambda_iD_i$。引入三个非负量

$$
\begin{aligned}
a&=\sum_i\lambda_i(S_i-\gamma D_i),\\
b&=u(1-\rho^\mathsf T C),\\
c&=u\left(\sum_i\lambda_i T_i+\rho^\mathsf T C\right)
 -(1+u)\sum_i\lambda_i S_i .
\end{aligned}
$$

它们分别由最低速率约束、资源约束和逐流价格不等式得到。利用 $T_i=S_i+D_i-\eta_i$ 与 $\sum_i\lambda_i\eta_i=1$，整理得 $a+b+c=(u-\gamma)Z$。这项检查能区分资源没有用足、受正权重保护的用户过强和波束没有取到最佳方向等情况。

记正预算向量为 $B$，含保护站门限和各星功率上限，令 $B'\ge B$ 且 $\kappa=\max_\ell B'_\ell/B_\ell$。将宽松预算下所有发射幅度除以 $\sqrt\kappa$ 后，一定满足严格预算。外来干扰与噪声不变，用户 $i$ 的新比值是 $S_i/[D_i+(\kappa-1)\eta_i]\ge\gamma_i/\kappa$。同一有限相位集的最优最低值因而满足

$$
\gamma^\star(B)\le\gamma^\star(B')\le\kappa\,\gamma^\star(B).
$$

还可以固定相位，沿用原有价格检验放宽后的值。新解用旧预算归一化时 $C_\ell\le B'_\ell/B_\ell$。逐流相加并利用 $Z\ge1$，得到

$$
\min_i S_i/D_i\le u\left(1+\frac{\sum_\ell\rho_\ell B'_\ell/B_\ell-1}{Z}\right)
\le u\sum_\ell\rho_\ell B'_\ell/B_\ell .
$$

右端的 $u,\rho$ 来自严格预算，$Z$ 以新解的分母和原价格计算。当两套预算共享全部相位时，可逐相位用这个界后再取最大。在可微分支上还可由 D5 推得

$$
\frac{\partial\log\gamma^\star}{\partial\log B_\ell}
 =\rho_\ell C_\ell/Z=\rho_\ell/Z .
$$

实际增益可能远小于预算增长率。公式要求相位固定、活跃约束满足正则性。若赢家换成另一条指令，保存原先的双向不等式即可。

