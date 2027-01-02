# 感知图 15、16 的联合相位与停点上界

即使把两个表面的相角当作任意实数、让每个目标自行选最有利的停点，最弱目标的信干噪比还能有多高？

## 1　对象与可行下界

[方向、孔径及相位字](echo_cells.py)单独构造这两张图的条件。固定面格点 $r\in R=\{0,\ldots,9\}^2$，滑片 $t\in T=\{0,\ldots,7\}^2$，停点 $s\in\{0,1,2\}^2$。行坐标在前。极角 $\vartheta$ 从法向量起算，方位角 $\varphi$ 从第一轴起算。两维响应为

$$
d_i=\sin\vartheta_i(\cos\varphi_i,\sin\varphi_i),\qquad
a_{ir}=\exp(2\pi\mathrm i\,d_i^\mathsf{T} r/3).
$$

图 15 取 $(\vartheta,\varphi)\in\{30,70\}\times\{0,90\}$ 度，功率从 15 到 30 dBm，每次增加 3 dB。图 16 固定 30 dBm、极角 50 度。$K=1$ 时方位角 45 度，$K=2,\ldots,6$ 时在 0 到 90 度间含端点等分。沿用[感知链](../../ECHO_MODEL.md)的两个功率系数。令 $P=10^{(P_{\rm dBm}-30)/10}$ W，`declared` 取 $\eta=P\,10^{-7.388}$，`archived` 取 $\eta=P\,4.096\cdot10^{-6}$。

在 [MIS 模型](../../sensing.py)中，固定相位 $x_r$ 和滑片相位 $\theta_t$ 均模长为一，所有停点共用同一套相位。约定 $t\notin T$ 时 $\theta_t=1$。从 $(-10,0,0)$ 来的平面入射相位可吸收进 $x$。目标函数为

$$
\begin{aligned}
F_i(s)&=\sum_{r\in R}a_{ir}x_r\theta_{r-s},\\
\Gamma&=\min_i\max_s
 \frac{\eta |F_i(s)|^4}{1+\eta\sum_{j\ne i}|F_j(s)|^4}.
\end{aligned}
$$

电控 RIS 能在不同目标的时隙切换整张相位表。对每个目标从 [stops](../stops/) 提取 100 个二比特指令，解码成 $\{1,\mathrm i,-1,-\mathrm i\}$。将上式的 $x_r\theta_{r-s}$ 换成该时隙的指令乘 $\exp(-2\pi\mathrm i\,r_1/3)$，重新求所有方向的回波与同一时隙的干扰，再取最弱目标。只需任意可行码字，无需证明电控全局最优。已存目标值、迭代轨迹和 MIS 解都不进入这个比较。

## 2　重复停点与互异停点

对每个目标任选一个使自身比值最大的 $s_i$。如果 $s_i=s_j$，两行方向响应的 Gram 矩阵最大特征值为 $100+|\langle a_i,a_j\rangle|$。入射后的整面向量范数平方等于 100，所以两者较弱的场强平方不超过

$$
H_{ij}=50(100+|\langle a_i,a_j\rangle|).
$$

其分母至少含有另一个不弱于自己的回波。于是共享停点情形的全局上界是 $\max_{i<j}\eta H_{ij}^2/(1+\eta H_{ij}^2)$。一共有 $K$ 个目标时，剩余情形只需考虑 $9!/(9-K)!$ 个互异指派。变换 $r\mapsto(9,9)-r$、$t\mapsto(7,7)-t$、$s\mapsto(2,2)-s$ 并将两个表面的相位共轭，各场只差一个目标相关的单位模常数和共轭。故 [batches](echo_cells.py) 可略去反转后整体停点集合按字典顺序更小的类，保留每组内的所有目标排列。

固定一组互异指派，令 $S=\sum_i |F_i(s_i)|$。若对所有指派与相位都能证明 $S/K\le U$，则互异分支满足 $\Gamma\le\eta U^4$。这里已放松该分支的干扰，故与重复分支合并时必须取两上界的**较大者**。无需假定最强方案一定使用互异停点。

## 3　单元相消与平移闭环

每个输出引入 $|b_i|=1$。由复数实部的支撑表示和对 $x_r$ 的逐项极大化，

$$
\begin{aligned}
S &\le\max_{b}\sum_r |A_r+Z_r|,\\
A_r&=\sum_{i\notin C_r} b_i a_{ir},\quad
Z_r=\sum_{i\in C_r} z_{ir},\quad z_{ir}=b_i a_{ir}\theta_{r-s_i},\\
C_r&=\{i:r-s_i\in T\},\qquad n_r=|C_r|,\quad m_r=K-n_r .
\end{aligned}
$$

把同一单元上被滑片覆盖的目标间的相消记为

$$
D_r=\sum_{\substack{i,j\in C_r\\i<j}}\bigl(1-\Re(z_{ir}\overline{z_{jr}})\bigr),\qquad
|Z_r|^2=n_r^2-2D_r .
$$

### 3.1　闭环代价

若 $L$ 个单位复数的积为 $e^{\mathrm i\delta}$，其中 $|\delta|\le\pi$，则它们实部之和至多是 $L\cos(\delta/L)$。证明时先把每项除以 $e^{\mathrm i\delta/L}$。新积为一，可逐项取累积乘积 $u_\ell$ 使原项写作 $e^{\mathrm i\delta/L}\overline{u_{\ell-1}}u_\ell$，并有 $u_L=u_0$。循环移位的特征值是全部 $L$ 次单位根。该实部二次型最大特征值为 $\max_h\cos((\delta+2\pi h)/L)=\cos(\delta/L)$，且 $\|u\|^2=L$。

对任意三目标 $i,j,k$，沿三个滑片格点

$$
t,\quad t+s_i-s_j,\quad t+s_k-s_j
$$

依次取目标对 $(i,j),(k,i),(j,k)$，对应固定面格点为 $t+s_i,t+s_i-s_j+s_k,t+s_k$。三条相位比相乘后，$b$ 与 $\theta$ 全部消去，主值相差是

$$
\delta=\operatorname{wrap}\!\left(\frac{2\pi}{3}
\left[(d_k-d_j)^\mathsf{T}(s_i-s_j)-
(d_i-d_j)^\mathsf{T}(s_k-s_j)\right]\right).
$$

每个平移副本贡献至少 $3(1-\cos(\delta/3))$。副本数等于 $N=\prod_{h=1}^2(8-\max_{\ell=i,j,k}s_{\ell h}+\min_{\ell=i,j,k}s_{\ell h})$，每个副本对同一目标对使用不同固定面格点。可将全部三元组的代价相加除以 $K-2$，也可选择不共用任一目标对的三元组并直接相加。

### 3.2　相同平移的余边

同一组中未被三角形使用的目标对按 $e=s_j-s_i$ 分组，目标顺序按停点字典序排列。若组内有 $p$ 对，则对这 $p$ 对，滑片乘积 $\theta_t\overline{\theta_{t-e}}$ 和 $N=(8-|e_1|)(8-|e_2|)$ 个格点完全相同。各对所乘的方向相位为 $g_{ij}(t)=\exp(2\pi\mathrm i(d_i-d_j)^\mathsf{T}t/3)$，另有与 $t$ 无关的单位模常数。以 $\rho_{uv}=|\sum_t g_u(t)\overline{g_v(t)}|/N$ 表示组内两对的相关幅度。先放松每个滑片乘积，再对 $t$ 用柯西不等式，剩余代价至少为

$$
N \left(p-\sqrt{p+2\sum_{u<v}\rho_{uv}}\right).
$$

[cycle_cost](integer_screen.py) 在上述各个合法组合中取最大值，给出 $L\le\sum_r D_r$。三角形与平行边的贡献只在不重复计算同一目标对时才相加。

## 4　无需离散化的边缘界

令 $q_r=n_r+\sqrt{m_r}>0$。将 $2q_r |A_r+Z_r|\le q_r^2+|A_r+Z_r|^2$ 展开，得到

$$
|A_r+Z_r|
\le n_r+\frac{m_r}{q_r}+\frac{|A_r|^2-m_r}{2q_r}
+\frac{\Re(\overline{A_r}Z_r)}{q_r}
-\frac{D_r}{q_r}.
$$

末项合计至多 $-L/K$。其余非常数项中，令索引 $p=(i,j)$ 遍历有序且不同的目标对，$v_p=b_i\overline b_j$。定义

$$
\begin{aligned}
P_p&=\sum_{r:i,j\notin C_r} a_{ir}\overline a_{jr}/q_r,\\
G_{pt}&=\mathbf1_{\{j\notin C_r\}}a_{ir}\overline a_{jr}/q_r,\qquad r=t+s_i .
\end{aligned}
$$

先按滑片格点 $t$ 汇总，固定的 $\theta_t$ 只出现一次，可利用绝对值取其支撑。再对每个非空列应用任意正切点 $h_t$ 的二次上界，

$$
\begin{aligned}
\sum_r |A_r+Z_r|&\le\sum_r(n_r+m_r/q_r)-L/K+
 \tfrac12\Re\sum_p P_p v_p+
 \sum_t\Big|\sum_p G_{pt}v_p\Big|\\
&\le\sum_r(n_r+m_r/q_r)-L/K+\tfrac12\sum_t h_t\\
&\quad+\tfrac12\Re\left(\sum_p P_p v_p+
 \sum_{p,u,t}G_{pt}\overline G_{ut}v_p\overline v_u/h_t\right).
\end{aligned}
$$

括号里是 $b$ 的低阶三角多项式。先合并相同指数的系数，再加总模长。比如 $v_{ij}\overline v_{\ell j}=v_{i\ell}$，若直接对不同来源逐项取模就丢掉了相消。每个分量的指数只在 $[-2,2]$ 内，[gather](loop_screen.py) 用五进制精确分组。[exterior](integer_screen.py) 对全部互异指派使用这一界。

## 5　只离散输出相角的加强界

取 $J$ 次单位根，$b_1=1$，其余 $b_i$ 遍历这些根。把固定输出乘共同转角 $\alpha$，每个目标选择实部最大的根。所得和函数 $f(\alpha)$ 以 $2\pi/J$ 为周期，周期内积分等于 $2\sin(\pi/J)S$。相邻换根点间是单一正弦曲线。长度 $\ell$ 的区间上的积分等于中点函数值乘 $2\sin(\ell/2)$。一周期至多 $K$ 段，由正弦的凹性，积分至多为 $2K\sin(\pi/(KJ))\max f$。共同转角可以吸收进 $x$，再整体平移根编号即可将第一项固定为 1。故求完网格后，回到连续域须**除以**

$$
c_{K,J}=\frac{\sin(\pi/J)}{K\sin(\pi/(KJ))}\le1 .
$$

对固定根组合，令 $B_r=|A_r|,\ Q_r=n_r+B_r$，记混合格点集合为 $\mathcal M=\{r:0<m_r<K\}$。此时

$$
\begin{aligned}
|A_r+Z_r|^2&=Q_r^2-2D_r-2E_r,\\
E_r&=n_r B_r-\Re(\overline A_r Z_r)\ge0.
\end{aligned}
$$

先扣除 $D_r/Q_r\ge D_r/K$，再对混合格点的 $\sqrt{Q_r^2-2E_r}$ 求和并用柯西不等式。令 $Q=\sum_{r\in\mathcal M}Q_r$，把 $E_r/Q_r$ 按共享 $\theta_t$ 聚合，有

$$
\begin{aligned}
H&=\sum_{r\in\mathcal M}\frac{n_r B_r}{Q_r}-
\sum_t\left|\sum_{i:r=t+s_i\in\mathcal M}
   \overline{b_i a_{ir}}\, A_r/Q_r\right|,\\
\sum_r |A_r+Z_r|&\le \sum_{r\notin\mathcal M} Q_r+
 \sqrt{Q(Q-2H)}-L/K .
\end{aligned}
$$

若格点完全未覆盖且 $B_r=0$，直接记 0，无须做除法。[Star.caps](star_grid.py) 实现该式。若一个指派有多个有效上界，可取最小值，最终再对所有指派取最大值。

两个目标时还可把 $r$ 看成有向边，从 $\theta_{r-s_1}$ 指向 $\theta_{r-s_2}$。未覆盖端的相位恒为一。相邻边的固定面格点相差 $s_1-s_2\ne0$，故分成若干开链。设一链有 $m$ 条边，沿边相位比的积为 $e^{\mathrm i\delta}$，链内所有滑片相位在积中消去。若每条边两项相位差的主值为 $h_j$，链对总和贡献 $\sum_j 2\cos(h_j/2)$。将每个 $e^{\mathrm i h_j/2}$ 重复两次，应用 3.1 的结论得上界 $2m\cos(\delta/(2m))$。[chains](star_grid.py) 在每个输出比值上直接汇总 36 条链，并检查恰好覆盖所有单元。

## 6　仍接近门槛的输出角

以下两种检验都对同一组输出根 $b$ 成立，可以逐点取最小。所有连续域结果仍按第 5 节除以保留因子。门槛只控制何时提前停止求更紧的界，任一步未达门槛均保留已证明的上界。`directions.json` 中的 `looser` 记录尚未压到预定门槛的指派数，计数缺省为零。

### 6.1　非负二次型的切平面

固定 $b$ 后，令 $C$ 为 $100\times64$ 的矩阵，$C_{r,t}=b_i a_{ir}$ 当 $t=r-s_i\in T$，其余为零。因停点互异，同一矩阵位置至多有一项。令 $Z=C\theta$。下述推导也适用于取整后的复系数。

任选 $d_r>0$，记 $P=\operatorname{diag}(1/d_r)$。柯西不等式给出

$$
\begin{aligned}
\|A+C\theta\|_1
 &\le \tfrac12\left(\sum_r d_r+
 (A+C\theta)^*P(A+C\theta)\right),\\
H&=C^*PC\preceq\operatorname{diag}(p),\\
p_t&=\sum_r \frac{b_{rt}\,\sum_u b_{ru}}{d_r},
\qquad b_{rt}\ge |C_{rt}|.
\end{aligned}
$$

这里 $b_{rt}$ 只是实数幅度上界，与输出参考根 $b_i$ 区别开。还可把每对滑片格点相同的项先复数相加。对每对 $t\ne u$ 从 $p_t,p_u$ 各减去

$$
\sum_r b_{rt}b_{ru}/d_r -
\left|\sum_r \overline{C_{rt}}C_{ru}/d_r\right|.
$$

这是合法的，因为剩余对角元仍至少为对应 $H$ 的对角元加上该行非对角绝对值和。[corrections](disk_step.py) 只处理确有多个来源的同位移组，且只减一个非负下界。

令 $L=\operatorname{diag}(p)-H\succeq0$。将 $(\theta-v)^*L(\theta-v)\ge0$ 展开，用 $|\theta_t|=1$ 逐项取线性支撑，得到对任意 $v\in\mathbb C^{64}$ 都成立的界

$$
\|A+C\theta\|_1\le
\tfrac12\left(\sum_r d_r + A^*PA+\sum_t p_t +v^*Lv\right)
+\|C^*P A-Lv\|_1 .
$$

[finish](disk_step.py) 以零为初值，做 10 次圆盘投影。每次先算 $C^*P(A+Cv)$，逐维除以对应 $p_t$ 并将超出圆盘者缩回，零除情形以正数下限处理。最终每个实坐标四舍五入到 $1/64$ 的网格。整数复核只把它当作任意 $v$，不假定迭代收敛。

### 6.2　带矩阵因子的界

把外露项并入一列，$W=[A,C]$，$u=[1;\theta]$。记 $B=W^*P W$。任意复矩阵 $Y$ 都满足 $B\preceq B+YY^*=G$。于是

$$
\|Wu\|_1\le
\tfrac12\left(\sum_r d_r+\operatorname{tr}G+\sum_{i\ne j}|G_{ij}|\right).
$$

[proposals](spectral_tail.py) 用六维单位向量替代单位复数，交替归一化 $W V$ 和 $W^*U$ 的行，获得候选切点与对角价。对角价减去 $B$ 后，尝试用 Cholesky 因子抵消非对角元。特征值补偿只为了产生较好的候选矩阵。实际采用的 [exact_majorant](spectral_tail.py) 将 $d,Y$ 转成整数后从右式重新计算，既不使用浮点特征值的符号，也不把一次矩阵分解成功当作半正定的证明。若 48 步仍不够紧，会保留它的界并另试 192 步。

[certify.py](certify.py) 对图 15 请求平均幅度 86、输出 12 次根。图 16 的 $K=3,4,5$ 分别请求 89.6、87、87，根数为 32、12、9。$K=2$ 用 256 次根和开链，$K=6$ 只用第 4 节的界，$K=1$ 则可逐单元相干。请求值只是减少后续验证量的参数。当压不到请求值时，返回保守向上取到十分位的实际界，或此前更紧的界。三目标的目标顺序停点编号 $(6,0,2)$ 就保留了 89.7 的结果，导出还额外向上取整。

## 7　向外取整与复核

[exact_geometry](exact_geometry.py) 先用 Python 整数给端点，单位为 $2^{-128}$。Machin 恒等式 $\pi=16\arctan(1/5)-4\arctan(1/239)$ 各取 32 项，余项小于一个单位。复指数约化到距最近四分之一圈不超过 1 弧度，余弦保留到 34 次，正弦保留到 35 次，余项用 $1/35!$ 向外包住。功率系数中的有理指数用整数幂比较二分。二比特指令的浮点解码只负责选择某个合法码字，其性能完全按精确四次单位根回代。

### 7.1　整数筛选

向量化阶段令 $D=2^{20}$，下面的误差都以 $1/D$ 为单位。每个实坐标的取整误差显式检查不超过 1，故每个复数的模误差可保守取 2。

- 三角闭环主值中的两个内积用已取整方向计算。四个分量各至多有 $2\times 2$ 的误差，故先从折回周期后的绝对值扣 16，再向下取角度。对两目标链先扣 $2\sum_r(r_1+r_2)$。两处都用 $3.141592\le\pi$ 和 $1-\cos x$ 在 $0\le x\le\pi/2$ 上的八次下界，按符号交替取整。令 $y=x^2$，$y/2-y^2/24+y^3/720-y^4/40320$ 在 $0\le y\le2.5$ 单调递增，故可先向下取 $y$。余边方向相关幅度由两列量化后的单位模项相乘，单个乘积误差至多 $4+4/D<5$。
- 第 4 节中，$\sum_r(n_r+m_r/q_r)$ 逐项向上取，$L$ 向下取。设 $P_p$ 中一共含 $N_P$ 个有序加项，$G$ 的第 $t$ 列有 $u_t$ 个非零项。先把 $P$ 的加项与 $G$ 的元素分别取整，再应用切线，需加的总误差为 $(N_P+2\sum_t u_t)/D$。$h_t$ 只要严格正就合法。程序取该列有贡献项的 $1/q_r$ 向上舍入之和的 $4/5$ 再向上取整，空列直接略去。
- 记取整后的混合矩阵为 $\widehat G$，计算二次项时第二个因子 $\widehat G_{ut}/h_t$ 每个实坐标就近舍入，模误差小于 $1/D$。混合位置 $q_r\ge2$，故 $|\widehat G_{pt}|\le1$。附加误差至多 $\sum_t u_t^2/(2D)$。代码使用两倍场幅的整数单位，并把全部误差向上加回。
- 第 5 节中，$A_r$ 误差至多 $2m_r/D$。用整数向上开方给 $B_r$，另向两侧留出上述误差及向下时的一个单位。$n_r B_r/Q_r$ 对 $B_r$ 单调递增，用下端点。计算 $H$ 的第二项时，用近似量 $\widehat A,\widehat Q$，其中 $\widehat Q\ge|\widehat A|$ 且混合格点 $Q\ge1$。单位相位误差、复向量误差、除数误差和最后一次就近取整，合计在每个混合加项上至多 $2+(1+2/D)(4m_r+1)+1\le4m_r+5$ 个单位。由此将 $H$ 向下取且截到非负，$Q$ 向上取。最终除以 $c_{K,J}$ 的向下端点，防止将网格值误当成连续相位界。

### 7.2　计算范围

每次平方根可用浮点建议一个整数，采用前都验证 $(u-1)^2<x\le u^2$，零单独处理。复数模先把两个绝对分量同向上取整到安全量级再求平方和，随后恢复比例。每个三角多项式的有序对至多 30 个，列至多 64 个。混合矩阵两个因子的每个整数坐标分别不超过 $D$ 与 $2D$，即使把全部绝对值累加，系数仍不超过 $(30\cdot100+4\cdot30^2\cdot64)D^2<2^{59}$。格点和上界的平方小于 $(601D)^2<2^{59}$。大整数幂、端点除法和最后四次方使用 Python 整数。核心筛选不需要信任浮点线性代数的舍入方向。

### 7.3　两种矩阵余量的取整

第 6 节两种方法均先把 $b_i a_{ir}$ 取到最近网格，末尾加回 $200K/D$ 的场幅误差。

- `disk_step.py` 用 $b_{rt}=\lceil D|C_{rt}|\rceil/D$，$d_r$ 取 $\sum_t b_{rt}$ 加向上取整的 $|A_r|$，至少为 $1/D$。同位移对角扣除中，每项的幅度乘积向下取整，复内积商各留一个单位误差。式中常量合并成每行一个分数再向上取整，对角扣除向下。最后的线性支撑只涉及复数就近取整，每个滑片单元至多 $K$ 项加一个对角修正，附加 $64(K+1)/D$。
- `spectral_tail.py` 只对 $PW$ 的各复条目就近舍入，每个非零条目模误差小于 $1/D$。若 $W$ 第 $r$ 行有 $l_r$ 个非零元，那么 $B$ 的所有条目绝对误差和至多 $\sum_r l_r\sum_j|W_{rj}|/D$，程序用实虚部绝对值之和向上取。矩阵积采用整数累加，最后逐项向上取整。

## 8　两条 10 米链路上的可迁移结论

在[两段实际距离](../two_legs.py)中，波长 $\lambda=0.025$ 米，格点坐标 $\xi_r=(r-(4.5,4.5))/120$ 米。发射机距阵面中心和目标距阵面中心都取 10 米。令 $p_{ir}=d_i^\mathsf T\xi_r$，

$$
R_{0r}=\sqrt{100+20\xi_{r,1}+\|\xi_r\|^2},\qquad
R_{ir}=\sqrt{100-20p_{ir}+\|\xi_r\|^2}.
$$

绝对公共相位可去掉，两段合起来的单程场系数是

$$
h_{ir}=w_{ir}\exp\!\left(-\frac{2\pi\mathrm i}{\lambda}(R_{0r}+R_{ir}-20)\right).
$$

仅相位时 $w=1$，计入距离扩散时 $w_{ir}=100/(R_{0r}R_{ir})$。分子与干扰仍按同一个四次方回波模型。二比特解直接用这些系数重放，保持先前相位字不动。

对 MIS，入射相位可归入第一层相位。出射部分与平面响应只差一个目标相关常相位以及剩余相位 $-2\pi\Delta_{ir}$，其中 $\Delta_{ir}=(R_{ir}-10+p_{ir})/\lambda$。任选目标参考 $a_i'$、单元参考 $b_r'$ 以及 $0\le g_r\le1$，定义单元残差总和

$$
\epsilon_i=\sum_r
 \left|w_{ir} e^{2\pi\mathrm i(a_i'+b_r'-\Delta_{ir})}-g_r\right|.
$$

参考 $a_i'$ 在取输出模长时消失，$b_r'$ 可吸收进共同第一层。允许共同第一层再乘 $g_r$ 后，其系数位于闭单位圆盘。第 3 节的上界仍然适用，因为逐格点最大化实部在圆周上即能取得。第 2 节的两行谱界也仍适用，因为输入向量范数平方不会增加。[sphere_transfer](sphere_transfer.py) 交替取六轮行列中位数得到候选参考，相应的逐单元幅度中位数裁到 1。它们不需要是最优参考，最后直接用向外取整的 $\epsilon_i$。

任一停点的实际场幅至多比该共同平面问题的场幅多 $\epsilon_i$。因此互异停点分支的平均场幅上界可取

$$
\min\left\{U+\tfrac1K\sum_i\epsilon_i,\quad
 \tfrac1K\sum_{i,r} w_{ir}\right\}.
$$

共享停点分支将第 2 节的场幅上限改为 $\sqrt{\max_{i<j}H_{ij}}+\max_i\epsilon_i$，再用较弱者面临至少同等干扰的比值界。这样只在平面问题中使用对称性，**没有假定两段球面距离本身在反转后不变**。本表检验一组指定距离、自由空间单元权重和相位控制假设。它没有把这两种理想化传播条件当作实测信道，亦未包括近场互耦、多径、距离分辨或跨时隙相干合并。

## 9　反方向检查全部电子码字

[reverse.py](reverse.py) 另做相反方向的比较，并将结果写入 [opposite.csv](opposite.csv)。二比特只查图 16 的一、二目标，一比特则查全部条件。两段实际距离均原样保留平面设计的硬件指令。

### 9.1　实际可用的 MIS 指令

从 [polish](../polish/) 的每份 `chosen.x` 中只读 164 个十进制弧度，前 100 个按 $+r_1/3$ 圈补回照射，后 64 个保持不变。在三种几何下逐个重建九个完整孔径，分别计算同一停点的所有方向，向下取每个比值，再按目标取最大、跨目标取最小。无需信任存档的停点、数值或原迭代的停止判断。表中 `selected_stops` 以数字 $3s_1+s_2$ 指示停点，按目标顺序排列。

一、二目标还能从几何直接构造。[commands](reverse.py) 对单目标取共轭相位，滑片设为一。双目标取 $(0,0),(2,2)$，不加相对输出转角。沿第 5 节每条链 $\mathcal L$，记

$$
e_r=(d_2-d_1)^\mathsf T r/3,\qquad
\delta=\frac{\sum_{r\in\mathcal L} e_r-\operatorname{round}(\sum_{r\in\mathcal L}e_r)}{m}.
$$

角度均用圈计，$m$ 是链长。若左侧滑片相位为 $v$，右侧取 $v+\delta-e_r$，未覆盖端以零开始，末端自动回到整数圈。固定面硬件相位取 $r_1/3-d_1^\mathsf T r/3-v-\delta/2$。平面模型中本单元对两个期望方向分别贡献 $e^{-\pi\mathrm i\delta},e^{\pi\mathrm i\delta}$。同停点的其他方向仍须计入分母。表内 `chain_lower` 来自这一构造，独立于数值解。在图 16 的两目标存档档位，解析可行值至少 351.999764678，而第 5 节的全局上界为 352.183508317。

### 9.2　全字母表上界

令电子孔径单元向量为 $c$，$Q=2$ 或 $4$，$\mathcal A_Q$ 为 $Q$ 次单位根，$J=256$。对每个字的输出都能在 $QJ$ 次根中找到角距不超过 $\pi/(QJ)$ 的参考。利用电子字母表的旋转周期，参考只需覆盖一个基本区间。

$$
\max_{v\in\mathcal A_Q^{100}}|c^\mathsf T v|
\le B_Q(c)=
\frac{\max_{0\le l<J}\sum_r
 \max_{\zeta\in\mathcal A_Q}\Re(e^{-2\pi\mathrm i l/(QJ)}c_r\zeta)}
{\cos(\pi/(QJ))}.
$$

一比特内层取实部的绝对值，二比特再与虚部绝对值取大。量化参考和 $c_r$ 各有复数误差至多 $2/D$。程序逐项检查 $|c_r|\le4$，故投影误差至多 $11/D$，对 100 项向上加回 $1100/D$。取 $c=h_i$ 即可得任何方向的无干扰上界 $\eta B_Q(h_i)^4$。逐目标上界中的最小值记为 `coherent_ris_upper`。

六目标存档系数下，该界不足以判别一比特排序。另选第三个目标 $i$，用任意复权 $w_j$ 把响应写成 $Y_i=c^\mathsf T v+\sum_{j\ne i} w_jY_j$，其中 $c=h_i-\sum_{j\ne i}w_j h_j$。将 $(\eta^{1/4} B_Q(c),|w_j|)$ 与 $(1,\eta^{1/4}|Y_j|)$ 代入 Hölder 不等式，

$$
\frac{\eta|Y_i|^4}{1+\eta\sum_{j\ne i}|Y_j|^4}
\le \left[(\eta B_Q(c)^4)^{1/3}
 +\sum_{j\ne i}|w_j|^{4/3}\right]^3.
$$

程序采用前期一比特定价结果四舍五入到千分位的五个复数。实际距离模型从阵面中心量起，先把每个价格乘以 $e^{3\pi\mathrm i((d_j-d_i)_1+(d_j-d_i)_2)}$，使参考价随方向的中心相位平移。即使两段实际距离带有曲率，任意价格仍产生合法上界。保留与原无干扰界中的较小值，三种模型所得一比特上界为 43.317470735、43.426728241、43.430063055，均低于持用同一平面硬件指令重新计算的 MIS 可行值。
