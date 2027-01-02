# 图 4、5 的额外相位精修

[原主图](../propagation/README.md) · [物理模型推导](../theory/README.md) · [相邻档位对照](../propagation/adjacent.csv) · [逐项结果](results.csv) · [搜索过程](paths.csv) · [梯度抽查](derivatives.csv) · [English](#english)

在 72 项中，51 项精修结果超过了所有候选起点各自的固定相位上界至少 $10^{-6}$，包括 48 项 MR。图 4 中两种 MR 相对各自主解的中位涨幅约为 5%，图 5 低于 0.05%。AP 的大部分剩余收益来自换起点。原主图与相邻档对照均不改动。

**问题。** 固定相位下功率分配的上下界很接近，能否说明相位也选得足够好？以同一套球面末段模型重新检查图 4 和图 5。每星平均功率上限 50 W，受保护站总平均干扰相对噪声的限额从 0.01 到 0.12，步长 0.01。图 4 和 5 的低轨链路莱斯因子分别是 20 和 0 dB，地面末段均为 10 dB。六位用户各用一个有 25 个可控相位的面板。主精修步骤联合调整 150 个角度。

这里保留 AP-AO、MR-S-TS、MR-TTS-TS 原有的发射策略类别。AP 可重新设计确定性发射向量，MR-S 沿统计平均信道匹配，MR-TTS 按瞬时信道匹配并优化长期系数。三者仍以原统计 SINR 的六人最小值为目标。瞬时匹配需要更强的信道信息，功率和保护约束按均值核实。

这些方法名标明起点与发射类别。原[两阶段匹配法](../angles.py)用平滑最小值与受保护站干扰偏差的平方惩罚调整相位，分阶段更新发射系数。这里另加了逐次重解功率并按实际最弱 SINR 验收的步骤。所得数值是增加计算量后的对照，原图与原停止记录保留。

## 怎样区分多算一次和选了更好的起点

- `own` 从当前档位的原主方案出发。`primary_refined` 只给它增加相位和功率优化预算。
- `neighbor` 固定上一档保留下来的相位，按本档限额重算功率。只有当它按原相邻档规则胜出时，才额外启动这条搜索。上一档不使用本实验的精修结果。
- 两种 MR 方案另从同档原 AP 相位和该 MR 的功率分配启动 `ap`。这等价于引入原来的 PA 对照作为额外起点。`no_extra_ap` 只在前两类搜索中选优，`selected` 再允许这个额外起点。

每条路径最多接受 160 步，最多试探 320 次。每条路径都保留初始解。`over_main` 是最终值减去主图值。`phase_only` 则先在**全部起点**中取最大可行值再相减。更严格的 `over_input_upper` 用每个起点固定相位时的功率上界作对照，先取上界中的最大值。若该差值大于 $10^{-6}$，可排除仅仅改进起点功率分配的解释。三类比较的搜索成本不同。

实际搜索顺序和起点由[物理参数与相位生成器](search.py#L312-L379)确定，任何归档中的参考分数只用于校验。使用 `--fresh` 时由几何参数、直接链路对齐和两个固定伪随机起点重新计算主解，不读取此前的数值表。

## 功率步与角度步

相位向量记为 $x$，发射策略参数记为 $v$。$S_i,D_i$ 分别为第 $i$ 人 SINR 的分子和分母，$n_i$ 是分母中与发射参数无关的项，含接收噪声和静止轨道干扰。记

$$
r=\left(I_{\mathrm{GT}}/I_{\max},\,P_1/50,\,P_2/50,\,P_3/50\right)^\top .
$$

[功率内问题](../power.py)返回用户权重 $t$ 和资源权重 $\rho$，分别非负且和为 1。令 $\lambda_i=t_i/n_i$。对单条发射流，在允许的发射方向中取加权有用功率与加权总成本之比的最大值。总成本含所有用户的信号与干扰贡献和该流的资源代价。记所有流中最大的比为 $\xi$。由逐流不等式相加、$\lambda^\top n=1$ 和 $\rho^\top r\le1$，

$$
\lambda^\top S
\le\xi\left[\lambda^\top(S+D-n)+\rho^\top r\right]
\le\xi\lambda^\top(S+D).
$$

所以当 $\xi<1$ 时，任一可行的最弱 SINR 不超过 $U=\xi/(1-\xi)$。直接计算发射方案得到下界 $g=\min_i S_i/D_i$。[额外价格修正](../propagation/wave_prices.py)只在必要时启用。上界只对该相位、该发射策略类别有效。

对固定的 $g,\lambda,\rho,v$，考虑

$$
\mathcal L(x)=\lambda^\top(S-gD)-g\rho^\top(r-\mathbf{1}).
$$

在内问题精确解处，活跃用户满足 $S_i=gD_i$，有正资源权重的约束取等号。若最优分支局部光滑并满足一阶最优条件，求导时最优发射参数与乘子的变化项相消，得到

$$
\nabla_x g^\star
=\frac{\nabla_x\mathcal L}{\lambda^\top D}.
$$

AP 冻结发射向量时，保护站与每星功率不随用户的反射相位变化。MR 冻结慢系数时，波束本身还会变，必须包含 $-g\rho^\top\nabla_x r$。使用 [`Point.differential`](search.py#L100-L114) 计算这个方向，再用实际功率重解验收。遇到价格不唯一或活跃集合切换，只把它用作候选上升方向。

既有 AP 迭代在相位块优化后刷新发射向量。因此[冻结新向量逐人求得的相位块梯度](../angles.py)和刷新前的残差可不同。`primary_ap` 与 `selected_ap` 为各用户角度梯度二范数的最大值。`primary_inf` 与 `selected_inf` 为上述功率重解敏感度的无穷范数，二者的定义和量纲尺度应区分。

## 为什么增加一次功率精修

当相位步只改善很小的量时，即使价差小于原容许值，求解误差也可能大过相邻试探步的收益。因此在原求解器后加入[局部牛顿修正](face.py)。若相对价差已不超过 $2\times10^{-13}$ 且原证书通过，直接沿用。

把功率写成各发射流实际使用的瓦数 $p$。设 $A$ 为有用功率系数，$B$ 为含有用功率在内的全部接收系数，两者各列已除以 $n_i$。$C$ 为归一化资源成本。每行对应一条单位发射功率的流，$q=(t,\rho)$。先只保留有功率的流与正价格的资源。固定候选活跃集合后，共同的分式变量 $\xi=g/(1+g)$ 满足逐分量等式

$$
\frac{At}{Bt+C\rho}=\xi\mathbf{1},\quad
\frac{A^\top p}{\mathbf{1}+B^\top p}=\xi\mathbf{1},\quad
C^\top p=\mathbf{1}.
$$

第一式使使用的流达到价格上界，第二式均衡用户，第三式使有价格的资源用满。再加两个价格和为 1 的约束。精确解处有一个冗余条件，故用最小二乘求牛顿方向。MR 的方向固定时这些系数已知。AP 的单位方向 $v=R^{-1}h/\|R^{-1}h\|$ 随价格变化。$R$ 是价格加权的分母矩阵，令 $z=-R^{-1}(dR)v$，则

$$
dv=z-v\operatorname{Re}(v^Hz).
$$

单条流自己的最大比值在方向上已一阶平衡，第一式可直接对价格求导。第二、三式还要代入 $dv$，因为实际接收功率和资源占用仍随方向改变。[雅可比检查](face.py)用实变量中心差分核对全部方程的方向导数。

候选集合先保留功率大于 $10^{-5}$ W 的流，必要时把阈值改成 $10^{-12}$ W，两次支持集相同就只算一次。资源价格门槛为 $10^{-9}$。每个集合最多 8 次局部修正。验收时恢复所有流与资源，按最紧预算重新缩放实际功率，检查未激活方向的价格上界。只有价差缩小、原始可行值未发生超出舍入门槛的损失，才使用新解。错误支持集或病态方程不会替换已验证的原解。每次修正的状态保存在 `trace` 的 `face` 项。

## 怎样判断精修是否可信

[回溯搜索](search.py#L185-L270)使用最多 12 对有限记忆 BFGS 修正。单个角度的一次变化上限为 0.6 弧度。试探步最多折半 19 次。每个试探相位都重解受保护站与功率约束，要求相对价差 $(U-g)/\max(1,U)$ 位于 $[-10^{-9},2\times10^{-7}]$。只在可行下界至少增加线性预期增益的 $10^{-4}$ 且超过舍入门槛时接受。区间可能重叠，所以单步小幅上升仍需结合价差解释。终点诊断要求包络梯度无穷范数至多 $5\times10^{-8}$，AP 另要求最差相位块梯度至多 $5\times10^{-6}$。

每个 [`records`](records/) 文件对应一个限额和方法。`paths` 下每条路径都有起点和终点的全部 150 个相位、18 个功率或匹配系数、用户和资源价格、三颗卫星功率、保护干扰以及六人 SINR。AP 的单位波束方向由价格与信道恢复。中间试探记录按 `columns` 解释，包括拒绝点、价格修正和无法闭合的状态。按记录的起点可重做整条搜索。`steps`、`proposals`、`backtrack` 分别表示耗尽迭代步数、总试探次数或单步回溯次数。这些停止原因不作为通过角度检查的证据。

[两个差分检查](search.py#L273-L309)分别回答两个问题。

1. 冻结发射策略参数、乘子和 $g$。对 $\mathcal L$ 做中心差分并除以中心点的 $\lambda^\top D$，核对解析导数。固定一个覆盖所有坐标的方向，并在梯度非零时另查梯度方向。步长为 $10^{-5}$。
2. 每次扰动后重新优化功率。设左右扰动的可行值和上界为 $g_-,U_-$ 与 $g_+,U_+$，中央割线被夹在

$$
\left[\frac{g_+-U_-}{2h},\frac{U_+-g_-}{2h}\right],
\qquad h\in\{10^{-3},10^{-4}\}.
$$

该区间只考虑功率步精度，不能消去有限差分截断误差。程序在上界因舍入略低于可行值时将它提高到可行值。[表中](derivatives.csv) `miss` 是预测导数到区间的距离。`left`、`right` 给两侧可行值的单边斜率。`mask_changed` 检查扰动前后功率大于 $10^{-7}$ W 的发射流、距上限不足 $10^{-7}$ 比例的资源和价格大于 $10^{-7}$ 的资源是否变化。这只是活跃集合变化的提示，既不能证明存在折点，也不能排除未检测到的退化。

[Python 审计](judge.py)对各终态重新收缩稠密矩阵，并重复上述价格扰动。独立的 [MATLAB 检验](check_polish.m)用球面弦长与两个面板轴上的坐标直接计算末段距离，复算各条路径的两端，并对全部 72 个入选终态的 10,800 个实角度分量逐一做中心差分。这里核查固定拉格朗日量，未在 MATLAB 中另行求解功率内问题。

## 固定发射向量时还能改进多少

AP 下，用户 $i$ 的面板只改变本人的信号与干扰。固定当前发射向量，把常数 1 放在相位向量之前，得到 $u=(1,e^{\mathrm{i} x_1},\dots,e^{\mathrm{i} x_M})^\top$。每一路确定性场都可写成一个行向量乘 $u$。把有用场对应的外积相加得到 $A$，把干扰场、静止轨道场的外积和白噪声及散射常数 $c>0$ 合成 $B$，于是

$$
f_i(u)=\frac{u^HAu}{u^HBu},\qquad u^HBu\ge c .
$$

令 $v$ 是当前相位，$r=f_i(v),\ H=(A-rB)/c$。取 $D$ 为对角矩阵，其对角为 $\operatorname{Re}(\bar v\odot Hv)$。若 $\delta\ge\max(0,\lambda_{\max}(H-D))$，对任意单位模 $u$ 有

$$
u^HHu\le u^H(D+\delta I)u
=\operatorname{tr}D+(M+1)\delta.
$$

因此在**同一发射向量**下，即使在整个相位圆上重新挑选所有面板相角，这位用户的 SINR 也不会超过

$$
r+\max(0,\operatorname{tr}D+(M+1)\delta).
$$

取六个上界中的最小值也给出固定发射向量时的最弱 SINR 上界。[核验程序](judge.py#L348-L388)给特征值加入 $10^{-12}\max(1,\|H\|_\infty)$ 的数值余量，并用这个二次型独立复算相位导数。[逐用户表](ap-blocks.csv)同时保留原状态和精修终态。这个界与前面的固定相位功率界分别回答两个条件问题。它们都不能排除两类变量一起调整的收益。

## 进一步检验 AP 的微小残差

按同一标准留下所有停止记录后，再用独立的[逐面板牛顿步骤](block_finish.py)检查 AP，避免把相位梯度很小和实际收益很大混为一谈。沿用上一节的 $A,B$。写 $d=u^HBu$，$H=A-f_i(u)B$，$Z=\operatorname{diag}(u)$，有

$$
\begin{aligned}
q&=Z^HHu,\qquad b=2\operatorname{Im}(Z^HBu),\\
a&=\nabla_x f_i=2\operatorname{Im}(q)/d,\\
T&=\operatorname{Re}(Z^HHZ)-\operatorname{diag}(\operatorname{Re}q),\\
J&=\nabla_x^2 f_i=\frac{2T-ab^\top-ba^\top}{d}.
\end{aligned}
$$

先把 $u$ 的所有分量视作可转动，再去掉代表常数的首个坐标。二阶导中两个外积分别来自分母的变化和 $H$ 内 $f_i$ 的变化。逐人先用步长 $10^{-5}$ 对梯度做中心差分，检查 $J$ 乘一个稠密方向的结果。

取 $\sigma=\max(0,\lambda_{\max}(J)+10^{-7}\max(1,\|J\|_\infty))$，解正定系统 $(\sigma I-J)\Delta=a$。每人至多三步，梯度二范数不超过 $2\times10^{-9}$ 时提前停止。最大单角增量 0.05 弧度，每步最多十次试探。步长 $t$ 从 1 开始折半，要求新梯度二范数至多为原来的 $1-0.02t$ 倍，单人 SINR 损失不超过 $10^{-12}\max(1,f_i)$。把六块一起更新后重解功率。以原入选终态为起点，最多 20 轮。只保留两项残差经各自门槛归一化后的最大值严格减小、功率区间闭合、最弱 SINR 不低于起点减 $10^{-10}\max(1,g_\text{start})$ 的轮次。这次 AP 角块门槛收紧到 $10^{-7}$，包络门槛仍取 $5\times10^{-8}$。

[全部终态和日志](equilibria.json)及[汇总](balance.csv)单列，`rebalanced` 也进入逐用户表。这个对照允许小于数值门槛的回落，不回写前述相位搜索成绩，不计入方法排名。图 6 的单点压力测试[单独留档](wide.json)，不并入图 4、5 的 72 项。

## 直接看数值

下表按[实际六用户最小 SINR](results.csv)列出四种预算的结果。数值是线性比值。中间列前者仅保留相邻档胜出相位后重分功率，后者从本档主解独立精修。最后一列把额外起点也加入精修。

| 图号、限额、方法 | 原主解 | 保留相邻档 / 仅精修原解 | 全起点精修 |
|---|---:|---:|---:|
| 4，0.04，AP | 4.5472824 | 4.5937112 / 4.5472826 | 4.5937137 |
| 4，0.12，MR-S | 9.1021492 | 9.4762420 / 9.7235796 | 9.7235796 |
| 4，0.12，MR-TTS | 9.0659618 | 9.3805623 / 9.6238430 | 9.6238430 |
| 5，0.06，AP | 2.7515458 | 2.7515458 / 2.7515459 | 2.7515459 |
| 5，0.06，MR-S | 2.5835078 | 2.5960106 / 2.5837777 | 2.5965025 |
| 5，0.06，MR-TTS | 3.4641067 | 3.4641067 / 3.4648429 | 3.4648429 |

三个现象值得分别看。

- **同档放宽迭代预算就能有效。** 图 4 末档 [M046 的 MR-S](records/M046-MR-S-TS.json)，仅沿原解搜索就达到 9.7235796。相邻档保留下来的相位来自 M037，按本档功率重算后是 9.4762420，接着精修到 9.7084895。AP 起点用 MR-S 发射时为 9.5914911，其固定相位功率上界同样只到 9.5914911 附近。此处 9.7235796 的收益无法仅由功率分配解释。
- **换起点的作用可能更大。** 图 4 的 [M038 AP](records/M038-AP-AO.json) 原解精修只涨约 $1.9\times10^{-7}$。沿相邻档相位重新分功率已经达到 4.5937112，随后又涨约 $2.5\times10^{-6}$。相位梯度小的解仍可能停在不同的局部解。
- **两种匹配策略非常接近时，比较结果会变。** 图 4 限额 0.05 的 MR-S 与 MR-TTS 从 4.77057 与 4.77442 变为 4.97162 与 4.96957，限额 0.08 时从 6.87588 与 6.89219 变为 7.33516 与 7.30147。这是本次搜索下的两个次序反转。在这两档，仅保留相邻档相位时 MR-S 也已经略高。图 5 的 MR-TTS 在这三种方法中仍保持领先，它使用瞬时信道，这种比较包含信息条件的区别。MR-TTS 的快波束被约束为瞬时信道乘慢系数，一般不能复制统计匹配的固定波束。因此，知道更多信道信息并不自动给出这两个受限类别之间的大小关系。

### 全部 72 项的比较口径和计算量

下面每一行含 12 档。“提高”统一用线性 SINR 绝对差 $>10^{-6}$。中位数逐档计算 $(g_{\mathrm{selected}}/g_{\mathrm{main}}-1)\times100\%$ 再汇总。这里是确定性的参数扫描，各档位不当作独立随机样本。

| 图号和方法 | 仅原解精修比主解提高 | 全起点精修超过全部起点功率上界 | 相对主解的中位变化 |
|---|---:|---:|---:|
| 4，AP | 0 | 1 | $0.00000551\%$ |
| 4，MR-S | 12 | 12 | $5.425\%$ |
| 4，MR-TTS | 12 | 12 | $5.261\%$ |
| 5，AP | 0 | 2 | $0.00000061\%$ |
| 5，MR-S | 12 | 12 | $0.0270\%$ |
| 5，MR-TTS | 12 | 12 | $0.0477\%$ |

由[汇总](summary.json)可见，51 项超过全部起点的功率上界。其中 AP 只有 M038、M058、M059 三档，均与相邻档起点有关。MR 在全部 48 项中越过了各自的起点上界。若在精修后的 `own`、`neighbor` 之上再增加 `ap` 起点，图 4 两种 MR 分别还有 9 档和 10 档提高，图 5 都是 0 档。各方法按本轮选优的结果，放宽保护限额时均未出现超过 $10^{-6}$ 的回落。这里没有在精修终态之间另做强制单调处理。

共 152 条路径，含 72 个本档起点、32 个相邻档起点和 48 个 AP 迁移起点。5,756 个角度试探中接受 4,750 次，拒绝 1,006 次，未发生无解或功率价差不闭合。原有切平面修正未触发。额外牛顿修正在 1,137 次试探中启动，997 次采用了更紧的解。72 个入选终态的最大相对价差约 $1.80\times10^{-13}$，最大单星功率在浮点精度内为 50 W，最大保护干扰与限额之比为 $1+1.42\times10^{-13}$ 以内。

[轨迹表](paths.csv)的 `after_8`、`after_32`、`after_64` 按接受步数截取每条已完成的轨迹，早停者沿用终点。仍在同一起点集合中选优，按每条至多 8 个已接受步回看，图 5 的 36 项都已距最终结果 $10^{-6}$ 以内，图 4 两种 MR 的 24 项都还没有。回看到第 32 个接受步，全部 72 项已在该范围内。这是对保留轨迹的事后诊断，不能把 32 个接受步等同于 32 次功率重解或推广成新的固定停止标准。

### 角度停止和可实现设计

135 条路径达到了指定梯度门槛，余下 17 条用满了单步回溯次数。严格按最大可行值取出的 72 条中，60 条通过，未通过的是图 4 的 10 条 AP 和 M045 两种 MR。该档两条 MR 的 `ap` 路径都通过了梯度验收，和各自最大值的差小于 $10^{-6}$。`near_pass` 列出所有落在此范围内且通过的路径。对于数值几乎持平的候选，`winner` 仅指出精确按浮点值选了哪一条。

若需要一组满足较紧停止条件的可实现参数，AP 使用 [`equilibria.json`](equilibria.json) 对应档位的 `final`，MR 依次取[结果表](results.csv)的 `near_pass` 中任一路径在原记录下的 `end`。这样无需混用不同路径的波束和相位。24 条 AP 加上额外的 M054 均在 1 至 3 轮补充迭代后通过，最大块梯度 $8.72\times10^{-8}$，最大包络梯度无穷范数 $5.42\times10^{-10}$，相对各自补充前的值，SINR 最大绝对变化约 $1.07\times10^{-11}$。海森矩阵乘法的方向差分误差按 $1$ 与预测最大绝对分量中较大者归一后至多 $9.28\times10^{-12}$。

图 4 和图 5 共 144 个 AP 用户块。固定波束的逐人全相位上界与当前值的最大距离，从原方案的 $2.42\times10^{-4}$ 降至统一搜索后的 $5.67\times10^{-9}$，再到逐块牛顿后的 $4.32\times10^{-10}$。因此即使部分角度未通过第一轮严格停止条件，固定发射向量下剩余的 SINR 提升空间已经很小。这个判断只适用于逐人条件问题。

### 角度导数的下降能否换来同等比例的 SINR 收益

图 6、每人 45 个可控相位、限额 0.06 的 M054 是单独的压力测试。它的主方案在第三轮外迭代停止，相邻两轮最弱 SINR 相对变化约 $2.64\times10^{-6}$。原交替法记录的 18 次单人相位求解中，最大终点梯度二范数约 $3.23\times10^{-8}$，最后重解功率后重新计算的最坏角块梯度却是 0.01473289。两者对应不同的发射向量。下面给出[按几何重算的例子](wide_probe.py)。

| M054 的 AP 设计 | 最弱 SINR | 包络梯度无穷范数 | 最大角块梯度 |
|---|---:|---:|---:|
| 原方案末次重算功率后 | 10.8946809990 | $1.06\times10^{-5}$ | 0.01473289 |
| 统一搜索，50 次接受后回溯停 | 10.8946827911 | $2.72\times10^{-8}$ | $1.26\times10^{-5}$ |
| 另加一轮逐块牛顿与功率重解 | 10.8946827911 | $5.80\times10^{-11}$ | $7.97\times10^{-8}$ |

严格检查揭示了两种残差的差异，也验证了改进空间确实很小。统一搜索后最弱 SINR 绝对增加约 $1.79\times10^{-6}$。进一步精修把最大角块梯度再压低两个数量级，最弱 SINR 保留到表中最后一位。

### 区分活跃集合变化和功率分配精度

576 条双侧差分中有 14 条在位掩码上发生改变，均为 AP，集中在 M046、M065、M066。以 [M046 原主解](records/M046-AP-AO.json) 的最陡方向为例，步长 $10^{-4}$ 时，左侧下界差商约 $1.65\times10^{-3}$，右侧约 $2.84\times10^{-5}$，看似有折点。负向扰动的功率价差约 $1.24\times10^{-8}$，乘以 SINR 尺度再除以步长后足以影响这个比较。中央割线区间约为 $[1.1162\times10^{-5},8.4134\times10^{-4}]$，仍覆盖预测的 $1.1171\times10^{-5}$。仅看两个可行下界不足以判定折点。

[额外检查](switches.py)把中心和左右两端的功率支持集作为候选。每个候选再尝试去掉一条正功率流，若有用户失去全部发射流便跳过。对每个不同的候选流集合与正资源集合，分别用同一个集合在三处解活跃方程，照常查遍所有流和约束。保留三处都可行且最大绝对相对价差最小的一组。按这个选择标准不要求三处最终位掩码相同。[记录](switch-trials.json)按中心、负向、正向的顺序列出试算状态与选中候选的完整发射参数，[对照表](switches.csv)单列中央割线与左右单边割线的上下界。原始差分值和全部方法排名都保留。

66 个候选集合中逐组选优，14 条差分都找到了三处位掩码一致的重解。最大相对价差约 $1.14\times10^{-13}$，中央割线区间的最大宽度从 $1.03\times10^{-3}$ 降到 $1.13\times10^{-8}$，14 个区间均包含预测斜率。上述 M046 例子的区间收紧为约 $[1.11667,1.11780]\times10^{-5}$。证据支持数值求解精度足以解释这些标记变化，仍不保证整个相位域可微。

在全部 288 个方向上，固定拉格朗日量的中心差分与预测斜率的最大绝对差约 $4.81\times10^{-10}$。原配对重解中，步长 $10^{-3}$ 与 $10^{-4}$ 下，预测斜率到中央割线区间的最大距离分别为 $2.17\times10^{-9}$ 和 $5.07\times10^{-11}$，含上述标记变化。活跃方程雅可比乘方向的分量差分误差按每项预测绝对值与 1 中较大者归一后，最大为 $7.28\times10^{-9}$。末位数值受线性代数库影响，各处上界都是浮点核验。

### 跨语言比较的精度边界

[独立几何的 MATLAB 表](native.json)查了 152 条路径的 304 个端点，以及 72 个入选终态的 10,800 个实角度分量。逐分量中心差分步长为 $2\times10^{-5}$ 弧度。表内 `max_endpoint` 依次记录各用户 SINR、最弱 SINR、固定相位上界、每星功率、保护干扰的最大绝对差，以及重算功率和干扰的最大越界量。`max_gradient` 依次为包络梯度无穷范数、二范数、稠密方向投影、最大 AP 块梯度二范数与逐分量的最大绝对差。

独立按几何重建时，最大最弱 SINR 差约 $1.32\times10^{-6}$，每星功率和受保护站干扰分别至多超限 $2.64\times10^{-7}$ W 和 $2.06\times10^{-9}$ 个噪声单位。逐角差约 $1.22\times10^{-7}$，已经大于 Python 的包络停止阈值。仅凭这组跨语言结果不能辨别角度是否通过极紧的停止条件，功率可行性也必须注明数值容差。

[第二次 MATLAB 检验](matched.json)沿用独立的波束与矩计算，只令两端共用[传播相量和功率增益](wave-inputs.json)。独立几何与共用几何的相量最大绝对差约 $1.91\times10^{-6}$，增益的最大相对差约 $2.44\times10^{-15}$。长距离的传播相位对距离舍入很敏感。换成同一输入后，304 个端点的最弱 SINR 最大差降到 $8.58\times10^{-13}$，保护干扰超限量低于 $10^{-14}$ 个噪声单位，每星功率超限低于 $3\times10^{-14}$ W。10,800 个角度导数的最大分量误差为 $5.17\times10^{-9}$。全部 72 项的停止判定与 Python 一致，仍为 60 项通过。

共同输入检验另查了 M045 两条 MR 备选路径的 300 个分量、M054 统一搜索终点的 270 个分量、25 条 AP 额外终态的 3,870 个分量，以及活跃集合对照的 42 个状态。MR 备选使达到门槛且距各自最高值不超过 $10^{-6}$ 的档位与方法组合增至 48 个。AP 额外终态 25 个均通过更严条件，差分得到的最大角块梯度约 $8.72\times10^{-8}$。这组检查分离了几何输入差异与梯度实现差异，不能把 $10^{-9}$ 量级的同输入误差推广到独立几何。

## 执行方式

在本目录使用 Python 3.12、NumPy 和 SciPy，按[复现环境](../../../RUN.md)在进程启动前将 BLAS 和 OpenMP 设置为单线程。路径参数使用新的目录名。

```sh
python -B -m unittest test_polish
python -B search.py --cases M046 M060 --out two-settings
python -B search.py --fresh --out experiment/records
python -B wide_probe.py --out experiment/wide.json
python -B block_finish.py --records experiment/records --wide experiment/wide.json --out experiment/equilibria.json
python -B judge.py --records experiment/records --out experiment/tables
python -B wave_inputs.py --out experiment/wave-inputs.json
python -B cold_check.py --quick
python -B cold_check.py
```

短测从图 4 最紧限额的几何和三组初值生成主解，另做最多三次精修。默认的 `search.py` 从[已核验的主图相位](../propagation/sphere/states/)开始。加 `--fresh` 后从几何重算主解及相邻限额所需前缀，不加载存档。指定 `--cases` 限制要精修的档位。`--base-prices` 可单独观察省去活跃集合牛顿修正时的轨迹，这个消融选项不进入正式汇总。用于表格的各次重算请使用新的独立目录，避免混入不同设置的同名文件。`judge.py` 的完整表格需要 24 档全部完成。直接运行 `python -B judge.py` 核实已发布记录，另与原主相位和相邻档表比对。`wide_probe.py` 单独从几何重解图 6 的 M054。

[从零重放](cold_check.py)在生成全部三类策略和搜索轨迹后才打开比对用记录。对每个 JSON 仅去掉标识起点来源的 `seeds` 字段，按键排序并紧凑序列化，计算 SHA-256。[本次 72 条摘要](cold.json)与使用主图相位作为输入的版本逐条相同，覆盖 152 条路径与 5,756 次试探。`--quick` 只比对发布摘要，去掉它才会重新求解。跨平台软件栈变化时摘要不保证一致。

[共用链路输入](wave_inputs.py)靠几何生成两组规格的相量和标量增益。它们不含反射命令、发射解、价格或目标值。在 MATLAB R2022b 同一目录运行 `q = check_polish()`。新算的完整 72 条结果可用 `check_polish('experiment/records','experiment/tables/switch-trials.json')`。若记录目录的同级存在 `wide.json` 和 `equilibria.json`，会在独立字段中一并核查 M054 和 AP 额外终态。若没有支持集变化的探针，可以省略第二个路径参数。读取共同几何时，可执行以下命令之一。

```matlab
m = check_polish([],[],'wave-inputs.json')
m = check_polish('experiment/records','experiment/tables/switch-trials.json','experiment/wave-inputs.json')
```

数值库或平台的变化会改变活跃集合和局部收敛路径，复跑时先比较可行性、价格区间与残差。

## English

This is an additional optimization experiment for Figures 4 and 5. Each setting uses 50 W of average power per satellite, a common expected interference limit at the protected receiver and the spherical terminal link. For the two maximum-ratio methods the slow coefficients stay fixed when differentiating, so the derivative includes the power and interference terms created by the changing matched beams. For adaptive precoding the beam vectors stay fixed within that derivative. Each trial then solves its own transmission problem.

The `own` path refines the original design. The `neighbor` path is added where the existing retained-phase rule selected an earlier solution. For MR, the additional `ap` path starts from the original adaptive RIS phases. Compare `primary_refined` with `main` to isolate the extra optimization on the original design. Compare `no_extra_ap` with `selected` to assess the additional MR initialization. The strongest test is `over_input_upper`, the selected minimum SINR minus the largest transmission upper bound at any supplied command. These upper bounds apply only with the phase vector held fixed.

The [active-set Newton correction](face.py) refines power prices and used stream powers only when the ordinary interval is too wide for small angular steps. It differentiates normalized AP beams, checks every original resource and recomputes the ratio bound over all streams. A separate [fixed-beam upper bound](ap-blocks.csv) applies to AP angles at unchanged transmit vectors. Neither conditional upper bound certifies the joint problem.

The angle direction is the derivative of the normalized fixed Lagrangian. At a regular inner optimum it gives the local gradient after optimizing transmission. A resource or stream support change can break differentiability. The [finite differences](derivatives.csv) separate the frozen derivative from two-sided reoptimization at each perturbation. In the latter experiment `low` and `high` bracket a finite secant in real arithmetic. They omit truncation error. The support masks use numerical thresholds. Small residuals cannot certify global optimality over the phases.

A separate [AP precision check](balance.csv) combines per-panel damped Newton steps with fresh power solutions. It checks the ratio Hessian by gradient differences and imposes a tighter block threshold of 1e−7. Tiny roundoff losses are possible within the declared tolerance. The comparison table always keeps the results from the common search protocol. The single Figure 6 stress case is also separate.

**Numerical findings.** With a threshold of 1e−6 in linear minimum SINR, 51 of the 72 retained policies beat every input phase's fixed-command upper bound, including all 48 MR settings. Median improvements over the original spherical designs in Figure 4 are 5.425% for MR-S and 5.261% for MR-TTS. At interference limits 0.05 and 0.08 the order of these two strategies reverses. In Figure 5 the median increases are 0.0270% and 0.0477% respectively and MR-TTS still leads among these three policies. Its instantaneous matched beam can only be scaled by a slow coefficient. It cannot generally reproduce the statistical matched vector, so these two restricted policy classes need not be nested. Repricing and refining each adaptive primary design alone never gained more than 1e−6 in these two figures. The three larger AP gains involved a retained phase from an earlier limit.

Of 152 search paths, 135 met the angular tolerances and 17 exhausted backtracking. Among the 72 best scores, 60 met those tolerances. For the two MR exceptions at M045 an alternative initialization reached the same score within 1e−6 and met the tolerance. The [additional block test](equilibria.json) for all 24 AP cases and M054 took at most three cycles per case, with score changes below 1.1e−11 from the refined state. M054 in Figure 6 originally had a block gradient norm of 0.01473 after the beam refresh. The two stages brought that down to 7.97e−8, while minimum SINR moved from 10.8946809990 to 10.8946827911.

Fourteen of the 576 paired perturbations changed a numerical activity flag. For each, an [explicit support comparison](switches.csv) found three closely bounded power solutions at the center and both sides with identical activity flags. All tightened central secant intervals contained the predicted slope. A change in those original flags alone would be insufficient evidence of a kink.

[MATLAB with independent geometry](native.json) differed by up to 1.32e−6 in minimum SINR and 1.22e−7 in individual angular derivatives. The latter exceeds the gradient threshold. [With common propagation inputs](matched.json) those errors fell below 8.58e−13 and 5.17e−9 respectively across 304 endpoint checks and 10,800 winning angles. The 72 stopping decisions agree. Both alternative MR paths at M045 and all 25 additional AP endpoints passed their corresponding gradient tests with the shared channels.

**Running the checks.** Use the shell commands above with a single-threaded numerical library. Run `q=check_polish()` in MATLAB from this directory, then `m=check_polish([],[],'wave-inputs.json')` for the same-input comparison. The short test needs no stored solution. Add `--fresh` to `search.py` to generate primary designs from geometry. Without that option the original numerical states provide initial policies. `python -B cold_check.py` generates all 72 records before opening any comparison archive. Canonical hashes match for every trajectory on the recorded software stack. `--quick` skips solving and only compares the [supplied digests](cold.json). Each [path record](records/) contains the two complete endpoints, every accepted and rejected lower and upper value where available, numerical failures and the stopping reason. [Python](judge.py) independently reconstructs the state and evaluates the sensitivity probes again. [MATLAB](check_polish.m) checks dense channel moments and uses one central difference per angular component of the selected solutions.
