# 六篇论文的模型、推导与可执行算例

[版本对照](VERSIONS.zh.md) · [逐图索引](coverage/GALLERY.md) · [具体问题](ISSUES.zh.md) · [算法与结果](CORRECTIONS.zh.md) · [重算流程](RUN.md)

各章先写信号和约束，再解释可计算的目标、更新方向、停止条件和结论范围。式号按各章注明的论文版本定位。下方每一章都有可以运行的算例及结果。除另有说明外，数值结论只针对给定的信道、几何和设计类。

| 主题 | 重点推导 | 入口程序 · 数值记录 |
|---|---|---|
| [一　多波束卫星热点](origins/hotspot/theory/README.md) | 二阶矩、保护准入、价格矩阵、相位上界与分时调度 | [算例](origins/hotspot/theory/example.py) · [结果](origins/hotspot/theory/example.json) |
| [二　多星多 RIS](origins/coop/theory/README.md) | 互扰与泄漏、三种发射策略、瞬时匹配的四阶矩、功率上界 | [算例](origins/coop/theory/example.py) · [结果](origins/coop/theory/example.json) |
| [三　双时间尺度可移动天线](origins/ma/theory/README.md) | 统计位置目标、迫零投影、莱斯逆矩与两层下界 | [算例](origins/ma/theory/worked_example.py) · [结果](origins/ma/theory/example.json) |
| [四　旋转阵列通感](origins/isac-kkt/theory/README.md) | 空间姿态、复方向导数、配平速率与误差、耦合二阶步 | [算例](origins/isac-kkt/theory/example.py) · [结果](origins/isac-kkt/theory/example.json) |
| [五　可移动超表面通信](origins/mis/communication-theory/README.md) | 离散位移、最弱方向、静止界、两径分解、行程限制 | [算例](origins/mis/communication-theory/example.py) · [结果](origins/mis/communication-theory/example.json) |
| [六　可移动超表面感知](origins/mis/sensing-theory/README.md) | 互易回波、噪声归一化、公共相位、旁瓣连续域验收 | [算例](origins/mis/sensing-theory/example.py) · [结果](origins/mis/sensing-theory/example.json) |

## 一　为什么先检查保护能力

[图 10 三版对照](../fig10/README.md)采用表 I 的 LoS 参数，保护门限为 $10^{-3/10}\simeq 0.501187$，地面莱斯因子为 $10^{20/10}=100$。这仍然是有散射的信道。表里的地面因子 $\beta_R$ 在式 (31b) 中记作 $\beta_G$。

**两处公式需要说明。** 期刊第 3656 页式 (31c) 给卫星到反射面的直射项和散射项都印了 $\sqrt{\beta_S/(1+\beta_S)}$。若归一化的两个分量各有单位功率，按印刷式相加会得到 $2\beta_S/(1+\beta_S)$，两者的功率比恒为 1。复算沿用 (31a) 的莱斯比例，将散射系数取为 $1/\sqrt{1+\beta_S}$。两项功率之和为 1，直射与散射的比才是 $\beta_S$。式 (32b) 的分母求和只列普通用户。按式 (4a) 的实际接收信号，热点数据也会干扰普通用户，修正版把**其他所有流**都列入分母。

统计波束固定时，令 $C_i=\mathbb E[h_i h_i^H]$，$w_j$ 为第 $j$ 条流。用平均功率设计的信干噪比为

$$
\bar\gamma_i=\frac{w_i^H C_iw_i}{\sigma_i^2+\sum_{j\ne i}w_j^H C_iw_j}.
$$

即使去掉热点数据流，普通用户也可能达不到要求。先给这时的最高共同门限上下界，才能解释重算图上哪些点留空。下文的公共门限和 +3 dB 扩展各有独立的可行条件。若只剩一条热点流，热点二阶矩可写成固定项与随阵面相位改变的秩一项之和。对保护条件加权消去波束，再用矩阵正定条件排除超过某一速率的所有相位。[单热点的十个区间](origins/hotspot/theory/bounds/bounds.csv)由可行下行和逐层排除条件共同确定。

该式与 $\mathbb E[\log_2(1+\gamma_i)]$ 或掉线概率无法相互代替。前者是设计约束。后两者需要知道衰落分布或逐次样本。参见[中断概率](origins/hotspot/RELIABILITY.md)与[六人服务](origins/hotspot/fairness/README.md)。

**求根目标与风险上限。** 固定方向与分组时，每人的失效概率恰等于本人的限额，且用满总功率，才可用等式解的最小功率比论证排除更大的热点功率。9.99% 的等式目标不能排除按 10% 验收的所有其他分配。[分别包围两种预算](origins/hotspot/risk-target/README.md)时，下端逐人可行，上端逐人超限，整帧比较采用预先等份的风险份额。另列配对标准误以描述信道抽样波动。

**阵元间距只知道一个区间时。** 每个间距重新设计和所有间距共用一套波束，对发射机提出的要求不同。把保护门限记为 $\gamma$，令 $\eta=\gamma/(1+\gamma)$，取有限个用户与间距对 $g=(i,s)$，对应噪声归一化协方差为 $C_g$。任取 $b_g\ge0$ 使每一流都满足

$$
 I+\sum_g b_g C_g-\frac1\eta\sum_{g=(k,s)} b_g C_g\succeq0 .
$$

对每条保护约束乘上相应价格再求和，可知固定波束的总发射功率至少为 $\sum_g b_g$。反方向需要实际波束，并在整个间距区间内保护所有人。[价格求解、方向恢复和区间判定](origins/hotspot/pitch/static/DERIVATION.zh.md)分开处理这两个证据。

## 二　哪些信号相加，哪些功率相加

同一个信号经过直达和反射路径到达接收机，要先按复幅度相加。独立卫星发不同的数据流，接收端按可消除顺序译码时，速率和化为由功率和决定的对数。两种叠加不能混用。

用瞬时信道做匹配波束 $w=\sqrt p\,h$，有效幅度是 $\sqrt p\,h^Hh$。若把均值当作已知信号，自干扰功率就是

$$
p\left(\mathbb E\|h\|^4-(\mathbb E\|h\|^2)^2\right).
$$

固定最后一段随机信道，先求条件矩再平均，可以保留级联引起的方差起伏。由此构造功率与保护站预算的共同约束。每个起始相位用固定相位的功率上界验收，再用[相位精修的导数与二阶修正](origins/coop/polish/README.md)解释新增收益。[图 4 末档](origins/coop/theory/README.md)从几何和预算求解八个端点。

**面板应该朝哪里？** 令 $u$ 为面板指向本地用户的单位向量，$s_j$ 为候选来波的单位向量。取正向入射、正向出射的单位法向 $n$，关注最小角度增益 $(n^Tu)\min_j(n^Ts_j)$。任取概率向量 $w$，置 $d=\sum_jw_j s_j$，则

$$
(n^Tu)\min_j(n^Ts_j)\le (n^Tu)(n^Td)
\le \frac{u^Td+\|d\|}{2}.
$$

末项是对称矩阵 $(ud^T+du^T)/2$ 的最大特征值。一个候选法向若能使左、右两端相等，就证明了该方向图指标的最优性。它未考虑多流干扰。不同安装角的用户 SINR 要在[更新传播相位和散射方差](origins/coop/mount/NORMAL.zh.md)后重新优化。此外，[内层求解记录](origins/coop/mount/stage-repairs.csv)标出了哪些固定相位子问题需要额外的上下界检验。

**远场近似会改变什么？** 原来用发射阵列、接收阵列两个响应的外积。换成逐单元距离后，两个方向的相位不再完全可分。用一般复矩阵替代外积后，瞬时匹配的四阶矩可先对末段散射做条件期望，再利用复高斯矩恒等式求平均。[推导 D1–D4](origins/coop/spherical/DERIVATION.zh.md)同时给出角度导数和功率矩阵。为区分近似误差与优化误差，[逐项对照](origins/coop/spherical/README.md)依次保留原控制、重新分配功率和重新求相位与发射方案。

**怎样判断协作优势是否来自对照组搜索不足？** 若两种架构的最优最低 SINR 分别属于 $[L_M,U_M]$ 和 $[L_S,U_S]$，且 $L_S>0$，最优值的比必在 $[L_M/U_S,U_M/L_S]$ 内。左右端分别由可行控制和覆盖所有允许控制的上界组成。比较两套已保存结果本身得不到这种界。[D9–D13](origins/coop/spherical/pool/finish/global/DERIVATION.zh.md)给 AP 确定性波束建立逐流界。[D14–D16](origins/coop/spherical/pool/finish/global/interval/DERIVATION.zh.md)以整数运算核对输入、量化可行控制和界之间的间隔。

**匹配波束的范数也随相位改变。** 如果卫星 $j$ 发给用户 $k$ 的匹配向量为 $b_{jk}$，波束为 $\sqrt{p_{jk}}b_{jk}$，令 $q_{jk}=\mathbb E\|b_{jk}\|^2$。平均功率是 $X_{jk}=p_{jk}q_{jk}$。把每位接收端的外部干扰和噪声记为 $\eta_i$，交叉干扰与自干扰按单位实际功率归一化为 $D_{jki}$，得到

$$
\gamma_i=\frac{\sum_j X_{ji} q_{ji}/\eta_i}{1+\sum_{j,k}X_{jk}D_{jki}}.
$$

固定相位后，给定门限的可行性就是线性不等式。要覆盖所有相位，还需约束每个用户能同时取得的多星增益。[匹配模型推导](origins/coop/spherical/pool/finish/matching-bound/DERIVATION.zh.md)给出各项的矩阵表达和分区法。[整数验证](origins/coop/spherical/pool/finish/matching-bound/interval/DERIVATION.zh.md)解释为何几组很好的可行相位仍会把架构增益估得过高。

**何时该多跑几步？** 在同一组活跃约束下，固定角功率解可以用方程组表示。对它求导，或用伴随方程先求公共目标对资源的价格，都能算出逐角导数。[逐项求导与数值试验](origins/coop/spherical/pool/finish/matching-bound/continuation/DERIVATION.zh.md)另行检查活跃约束、方程病态程度和有限差分。对 360 个起点同时检查真实功率与两种角梯度后，只有 46 个需要继续。这个判据刻画局部一阶条件，不能代替全域上界。

## 三　慢时标位置为何有意义

快时标迫零先将第 $i$ 名用户投影到其他列的正交补。若 $N$ 根天线服务 $M$ 人、$N>M$，独立标准圆对称复高斯矩阵 $Z$ 加上任意确定性均值 $C$，令 $X=Z+C$。这一模型给出

$$
\mathbb E[(X^H X)^{-1}]
\preceq \frac{1}{N-M}\left(I_M+\frac{C^HC}{N}\right)^{-1}.
$$

从 Schur 补得到逆矩阵对角元，由非中心高斯范数和随机投影给出更紧的中间界，再对速率用凸性。这样能解释原式 (37) 在独立散射假设下为什么可以用来选位置。这个推导不担保有限样本的每条曲线都在界的上方，也没有假设空间相关信道有同样的投影分布。[完整证明](origins/ma/theory/README.md)与[功率策略对照](origins/ma/LOADING.md)分别检验理论与实际计算。

**如果不以统计下界计分呢？** 等功率迫零时，每个用户的有效随机增益可写成 $T_i=x_i^HQ_ix_i$，其中 $Q_i$ 将信道投影到其他列的正交补。定义每用户归一化功率 $\beta_i$。由对数的积分恒等式和非负性，

$$
\mathbb E\log_2(1+\beta_i T_i)
=\frac{1}{\ln 2}\int_0^\infty\frac{e^{-t}}{t}
 \big(1-\mathbb E e^{-\beta_i t T_i}\big)\,dt .
$$

给定其他列后，$Q_i$ 的秩固定，投影信道是有均值的复高斯向量。[逆矩、遍历速率与梯度](origins/ma/inverse/DERIVATION.zh.md)完成剩余子空间的积分，并解释弱视距端为何直到莱斯因子二次项才出现位置效应。保持列范数相同时，[正交参照与机械窗口](origins/ma/inverse/ORTHOGONAL.zh.md)给每名用户的增益分布和平均速率提供上界。允许瞬时注水后，功率也依赖所有信道，这个边缘分布比较无法直接推出注水结论。

**天线共用同一孔径。** 单独给每对用户最有利的位置，可能要求同一根天线处在两个地方。[C1–C7](origins/ma/inverse/aperture/DERIVATION.zh.md)把用户对的几何限制合并，再加入机械间距和连续位置的插值误差。下界用满足间距的实际阵形。图 19 和 20 另问在给定网格上如何精确最大化一个统计目标，然后再计算该位置的样本速率。两者的目标函数不能互换。

## 四　旋转角为何需要两侧检验

设 $p$ 为非负方向功率向量，$d$ 为目标图样。对 $p\ne0$、$d\ne0$，最小化 $\|\alpha p-d\|^2/\|d\|^2$ 时，非负比例因子和归一化误差为

$$
\alpha_*=\frac{p^\top d}{p^\top p},\qquad
E_*=1-\frac{(p^\top d)^2}{(p^\top p)(d^\top d)},\qquad
U=R-\rho E_* .
$$

这一步消去一个尺度变量。要求有限正尺度的搜索还要检查目标重叠。固定前后可见的射线集合，能对波束、反射相位与旋转角作联合求导。靠近可见边界时，需检查射线身份是否变化，结合[两侧扰动与高精度核对](origins/isac-kkt/selected/README.md)理解梯度。将离散角度表改为立体角积分后，目标改变了。[角域设计](origins/isac-kkt/sector/METHOD.md)固定两种姿态和阵面相位，重新优化发射协方差，并用保留的感知列恢复实际发射矩阵。

**为何换功率还要再求解？** 若只把波束乘 $\sqrt a$，第 $i$ 名用户的 SINR 变成 $S_i/(I_i+\sigma^2/a)$。归一化方向图误差不变，两点的绝对照射量乘 $a$。用[接收档的真实约束与梯度](origins/isac-kkt/receiving/README.md)复核，可让迁移过来的可行波束继续改善。新增设计还可参与[下一轮同信道比较](origins/isac-kkt/receiving/rounds/README.md)。

**角度在可见边界上时。** 把有效路径方向与天线轴的内积记为 $h(\theta)$。在 $h=0$ 处，沿方向 $d$ 是否可保持原可见性取决于 $\nabla h^\mathsf T d$，切向还可能需要二阶信息。单轴正反试探可以遗漏多个角度同时变化的可行方向。[E1–E3](origins/isac-kkt/receiving/corners/DERIVATION.zh.md)给出同侧与跨侧检验，[独立核验](origins/isac-kkt/receiving/corners/independent/README.md)实际比较二者。

例如一阶约束 $d_1+d_2\le 0$，目标方向导数为 $2d_1+d_2$。四条坐标方向均不可行或不能改进，$(1,-1)$ 却可取且方向导数是 1。若真实约束有曲率，还要校正位置并重算物理场。[角域联动和分量对照](origins/isac-kkt/receiving/coupled/METHODS.zh.md)把线性筛选、有限步和最终采用分开，另把已接受步拆回各轴来检验。

**为什么桥接路径有时可以补偿？** 固定机械角，把第 $m$ 个表面单元的桥接列记为 $h_m$。若换方向约定仅使该列乘上单位模标量 $a_m$，将反射相位乘 $\overline{a_m}$ 就能恢复原场。两条同时可见的桥径若要求不同的补偿，不能直接沿用这个结论。[B1–B9](origins/isac-kkt/bridge/DERIVATION.zh.md)给出复场误差下界和水平表面的镜像配对。

## 五　位移如何影响最弱方向

令 $P_{kj}$ 表示方向 $k$ 在位置 $j$ 的接收功率。若调度可逐人独立选择，没有行程或容量耦合，就有

$$
\max_{j_1,\ldots,j_K}\min_k P_{k j_k}
=\min_k\max_j P_{kj}.
$$

左端每一人都不可能超过本行最大值。让每一人选本行最大列，右端就能同时达到。两层的相位仍需共同优化。这个等式还给概率松弛和舍入方法提供了独立检查。[图 8 四个单元](origins/mis/communication-theory/FOUR_CELLS.md)给出了相位构造和上界。若各次移动需要时间，下一位用户的可选位置取决于上一位，[路径规划](origins/mis/travel/README.md)需另解。

**停点和两层相位能否一起改？** 以 $B$ 为允许的总步数，初末均回到原点。固定相位时先求满足最弱功率门槛的最短路径，再用带预算的动态规划挑选平滑得分高的路线。固定路线时更新两层共享相位。设第二层全部相位为零就能复制第一层的方案。[F1–F4](origins/mis/travel/joint/METHOD.zh.md)给出静止基准、平滑误差、相位梯度和允许切换路线的局部界。

**相对最优静止板有没有优势？** 设静止响应为 $Ax$，$|x_m|=1$。对任意正权重 $w_i$ 和对角矩阵 $D\succ0$，记 $W=\operatorname{diag}(w)$。最弱线性 SNR 不超过加权平均。利用 $\|D^{1/2}x\|^2=\operatorname{tr}D$，再得

$$
\min_i \frac{|(Ax)_i|^2}{100}
\le \frac{\operatorname{tr}D}{100\sum_iw_i}
\lambda_{\max}\!\left(W^{1/2}A D^{-1}A^H W^{1/2}\right).
$$

任意一条可实施移动路线超过这个上界，便能排除所有该规格的静止指令。[G1–G12](origins/mis/travel/joint/interval/DERIVATION.zh.md)还给出两个独立方向时，怎样用双方的上下界判别相等或严格胜出。

## 六　同一目标的两程回波

若互易链路的单程场写作 $a_k^T v$，同一方向的两次传播得到场的平方，对应功率为 $|a_k^T v|^4$。在同一位置接收时，干扰目标也有各自的两程因子。波形相关性和相干积累长度决定回波与噪声的相对系数。[两套归一化](origins/mis/ECHO_MODEL.md)分别报告，避免把系数变化解释成优化收益。

固定其他变量后，若只改变移动层公共相位 $\theta$，每个方向的单程响应都能写成 $a+b e^{\mathrm i\theta}$。可在一段相角上界定各目标功率，再缩小仍可能超过最好可行值的区间。[相位偏移记录](origins/mis/sensing-theory/phase-offset.csv)核对这一维优化。另看[连续旁瓣核验](origins/mis/peaks/README.md)，其中限制的是实际空间方向。

**入射角的符号如何决定？** 发射机在 $-D_1t$，目标在 $D_2u$。单元位于 $r$，两段路程为 $\|D_1t+r\|+\|D_2u-r\|$。在阵心展开，一阶长度变化为 $(t-u)^Tr$。采用 $\exp(-\mathrm i k d)$ 约定，单元的相对系数为

$$
A(r)=\exp\!\left(\mathrm i k (u-t)^Tr\right).
$$

更改入射方向只增加逐元、跨目标共用的相位。连续相位板可以逐元抵消，量化板则要求补偿量也落在码本相位差上。[H1–H9](origins/mis/illumination/DERIVATION.zh.md)从图 15 的二元相位例出发，推到有限字搜索与精确两段距离。[双向上界](origins/mis/illumination/ceiling/DERIVATION.zh.md)进一步限制任意连续相位和停点能达到的最弱回波。

若要求每个目标都达到线性 SINR $\gamma$，则它在所选停点 $s_i$ 的场必须满足

$$
 |F_i(s_i)|^4\geq \gamma\left(\eta^{-1}+\sum_{j\ne i}|F_j(s_i)|^4\right).
$$

当两个目标选同一停点，较弱者一定达不到 1。互异停点情形，把竞争回波放入上述不等式约束后，可由对偶范数控制相位的最大合成场。[六目标推导](origins/mis/illumination/ceiling/priced/DERIVATION.zh.md)给出连续相位上界如何覆盖全部停点指派。用电子板的可行下界除以滑动板的上界再减一，就得到[相对优势的保证下限](origins/mis/illumination/ceiling/comparison/README.md)。

## 怎么运行

在仓库根目录依次运行。算例有的从参数重新求解，有的从原始散射样本重建信道并复评给定控制量。表中的结果文件记录了本次使用的设置。要复算整张图请转至[完整命令](RUN.md)。

```sh
python -B replay/origins/hotspot/theory/example.py
python -B replay/origins/coop/theory/example.py
python -B replay/origins/ma/theory/worked_example.py --identities
python -B replay/origins/ma/theory/worked_example.py --output new-array-example
python -B replay/origins/ma/theory/worked_example.py --compare new-array-example
python -B replay/origins/isac-kkt/theory/example.py
python -B replay/origins/mis/communication-theory/example.py
python -B replay/origins/mis/communication-theory/four_cells.py
python -B replay/origins/mis/sensing-theory/example.py
```
