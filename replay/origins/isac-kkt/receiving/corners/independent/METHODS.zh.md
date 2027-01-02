# 转角边界、保护带与附加搜索

[核验结果和命令](README.md) · [原始角域推导](../DERIVATION.zh.md) · [中心表](controls.csv) · [逐法向价格](multipliers.csv) · [全部试探](probes.csv) · [分阶段统计](summary.json)

## 两种残差与有限扰动

| 阶段 / stage | 记录数 | 普通 / ordinary | 同侧 / 加两项试探 |
|---|---:|---:|---:|
| 处理前 / start | 63 | 0 | 2 / 0 |
| 局部搜索后 / local | 63 | 5 | 49 / 49 |
| 限位复查 / box | 14 | 0 | 14 / 14 |
| 局部结果以限位复查替换对应键 | 63 | 5 | 63 / 63 |
| 合并轮次 / rounds 1–4 | 60, 6, 2, 1 | 1, 4, 0, 0 | 59, 5, 1, 1 / 59, 5, 1, 1 |
| 四轮按目的键取最新 / latest updates | 66 | 5 | 66 / 66 |

同一设置和信道在不同阶段可以重复出现。前 63 项来自 [八轮后余下的组合](../../rounds/remaining.csv)，再核对 63 项局部搜索、14 项机械限位复查和 69 项合并轮次入选。表中两行合并统计不另计样本。MATLAB 与原表的普通、同侧、有限扰动三类判定逐项一致。合并轮次中曾有新转入控制未过，按最终目的键计才是 66/66。**这 66 项中仅 5 项通过普通残差**。

[MATLAB](audit_controls.m) 直接旋转阵元，以旋转轴与阵元位置的叉乘计算导数。独立的 [NumPy 正向计算](field_check.py) 在接收端收缩两条桥接路径，以局部坐标基及其显式偏导重建场。两者均按实际功率计算通信干扰、66 个方向的图样以及效用。原表与 MATLAB 的效用、普通残差、同侧残差最大绝对差分别为 $4.55\times10^{-13}$、$1.20\times10^{-10}$、$5.30\times10^{-10}$ 以内。两次场计算在所有有效试探上的效用增量差不超过 $1.32\times10^{-11}$。

普通残差取功率球面投影、相位梯度均方根和机械盒转角投影三者的最大值。同侧检验另在每个可动面板拟合转角梯度 $g$。以真实限位及 $|c|\le2\times10^{-6}$ 的路径外法向组成 $N$，解非负最小二乘。设 $\lambda\ge0$，$r=g-N\lambda$。程序[枚举至多三个线性无关法向](face_projection.m)，复查 $N^\mathsf T r\le0$ 和 $r^\mathsf T N\lambda=0$，各面板的剩余范数按平方和开根号合并。另将价格乘以每个余弦距离求和，真实限位距离取零。同侧残差用这两项代替普通转角投影。投影相同时乘子可能不唯一，数值枚举中各顶点的松弛代价最大相差 $1.70\times10^{-14}$，未检出能无限增加代价的方向。

在可动欧拉角上分别正负移动 $2\times10^{-7}$ rad 和 $0.01^\circ$，裁到实际限位，固定波束和相位。3,852 次中，118 次无位移，181 次未过能量条件，2 次未过稳定性条件，3,551 次有效。令目标重叠 $A=p^\mathsf T d$，图样平方和 $B=p^\mathsf T p$。要求 $A>10^{-14}$、$B>10^{-20}$、逆缩放为正，零指数还要求所有绝对余弦大于 $10^{-9}$。以原地效用为基准，每种步长取最大正增量。两者均不超过 $10^{-6}$ 且同侧残差不超过 $10^{-5}$ 才记 `clear`。例如设置 0 第 80 个信道的起点通过同侧残差，但 $0.01^\circ$ 仍能提高效用约 0.007166。

[高精度复算](decimal_check.py) 使用存储的二进制控制和随机量、数学常数 $\pi$ 与十进制物理常数。49 个弱重叠中心和 304 次门限附近的试探均未改变能量判定。最小中心重叠仅为保护线的 1.000000232 倍，不能据此推断每个目标均得到服务。[近零余弦](contacts.csv)按 44 位与 66 位十进制重算，133 条中心记录的符号均与 MATLAB 原始符号一致，含全部 91 条存档接触记录。另有 290 个有效试探含接近零的余弦，并且没有其他明确换侧的方向。两套计算给出的换侧标志一致，这里不对这些试探的精确侧别作保证。

**原协议仍在无 RIS 时对两条不参与传播的基站桥接列检查可见性。** 本次无 RIS 中心这两列的最小绝对余弦是 0.0391664。法向关于欧拉角的雅可比范数不超过 1，以上两种单轴位移和 E2 球均不足以令其接近临界面。这个结论只覆盖这里重评的中心和邻域，没有改写其他搜索轨迹。

The residual cutoff is $10^{-5}$. A same-side pass plus gains no larger than $10^{-6}$ at both clipped coordinate scales defines `clear`. All 3,551 valid steps and the rejection decisions agree between the two independent field calculations. Five of the 66 latest entries also pass the ordinary test. The original rule includes the two unused BS bridge columns when RIS is off. They cannot switch within the tested neighborhoods here. These tests do not establish global or smooth stationarity, performance in untested directions or a minimum service per target.

## E2 的松弛量

用 [E2 的刻度](../DERIVATION.zh.md)，波束除以 $\sqrt P$，相位步按 $\sqrt{36}$ 放大，角度按弧度。去除固定角度后，令 $g$ 为相应效用梯度，$D$ 为对应的不等式法向矩阵，$h$ 为余量，$\delta=10^{-4}$。对任意 $D^\mathsf Tu\le h,\ \|u\|\le\delta$ 和非负价格 $p$，

$$
g^\mathsf T u\le \max_v\{g^\mathsf Tv:D^\mathsf Tv\le h,\ \|v\|\le\delta\}
\le\delta\|g-Dp\|+h^\mathsf Tp .
$$

[线性程序](linear_check.py)重做四个权重及零价格对照，再枚举小维活动面，把球上剩余步长分给投影梯度，产生新的原始方向和价格。只采纳通过检查的方向，保留更紧的非负价格。核验时把输入浮点数当成精确二进制有理数，逐条检查线性约束和半径，平方根用整数平方根向外包围。证书针对存储的线性系数，不覆盖信道计算的舍入误差或非线性曲率。解的唯一性不影响这些上下界。

| 63 个输入的模型 / incoming model | 上界小于 $10^{-8}$ | 下界至少 $10^{-8}$ | 未决 |
|---|---:|---:|---:|
| 只加已到的限位 / at_box | 29 | 34 | 0 |
| 再加距离至多 $10^{-12}$ rad 的限位 / near_box | 35 | 28 | 0 |
| 再加极弱重叠保护 / linear_bound | 50 | 13 | 0 |

原 63 项各三个模型，加上 63 个局部控制和 14 个限位控制的第三模型，共 266 个问题。所有夹逼区间宽度均小于 $3.74\times10^{-14}$。第三模型在 63 个输入上，即使重新定价，最多也只能再缩小原四权重对照上界约 $2.51\times10^{-13}$。原表与重算价格上界最大差小于 $5.41\times10^{-14}$。价格不是未通过的主要原因。

按理想满功率中心计算时，功率行的右端为零。另按已存波束试算 $q=\|W\|_F/\sqrt P$。若 $q\le1$，对单位外法向计入平方功率线性化余量 $(1-q^2)/(2q)$。若 $q>1$，先归一化波束和相位，再重算场及梯度。63 项中 43 项仅有舍入级超量，最大 $|q-1|$ 小于 $2.76\times10^{-16}$。这一处理和全部归一化两种读数都保持 29、35、50，价格界最大变化小于 $1.58\times10^{-15}$。

[附加比较](guard.json)在第三模型中补入球内可能生效的全部限位、同侧射线和总重叠约束。再对 $b=0$ 恢复数值保护带，把射线右端从 $|c|$ 改为 $|c|-10^{-9}$。最后对距保护线 $10^{-12}$ 以内的行，用十进制重算余弦距离作为敏感性检查。63 个输入新增 6 条角限和 22 条射线，补全约束使线性最优值最多下降约 $1.75\times10^{-11}$，恢复保护带后另有约 $3.88\times10^{-8}$ 的最大下降。三个步骤均保持 50/63。局部 63 项与限位 14 项分别有 52 和 14 个低于阈值，按本地键合并后为 **56/63**，另外 7 项的线性下界大于阈值。

[Prices](prices.csv) and `proof-1.json` through `proof-4.json` give the original and improved dual prices, scaled gradients, constraints and feasible directions. Only the first 140 controls are linearized. Proofs apply to those stored linear coefficients, with an ideal full-power constraint. Normalizing the center or using its tiny actual power allowance leaves the three counts unchanged. [Additional rows](guard.csv) tighten the angular and overlap constraints, then restore the linearized visibility guard and check its smallest margins at higher precision. The `guard-*.json` files inherit the preceding witness where a pair is empty. The combined 56/63 figure below $10^{-8}$ is a linear-model result, distinct from the 63/63 side and probe outcome.

## 从线性证书到真正的联动试探

[附加方向](direction_probe.py)只对合并后线性下界仍超过 $10^{-8}$ 的七个控制开展。程序逐条检查它们与最后一次入选的设置、信道、波束、相位及转角完全相同，且均为 $b=0$。先只取证书中每个可动面板的前两角分量 $h$。控制第三角、数字波束和 RIS 相位不变，试验步长比例为 $1,0.875,0.75,0.5,0.25,0.125,0.0625$。

设当前面板单位法向为 $n$，其两列角度雅可比为 $J$，单位射线为 $a_i$，侧别为 $\sigma_i$。直接加欧拉角时，线性余弦条件可能因二阶项而失效。为此，另将缩放后的二维增量投影到以下半平面交集，再重新得到单位法向。

$$
\begin{aligned}
\sigma_i a_i^\mathsf T(n+Jv)&\ge 10^{-9}+10^{-12},\\
n'&=\frac{n+Jv}{\sqrt{1+\|Jv\|^2}}.
\end{aligned}
$$

只须对 $|a_i^\mathsf T n|\le2\delta$ 建立投影行。其余射线到边界的距离超过一阶位移上限。二维最近点可以通过投影前的增量本身、各直线的垂足和两线交点枚举。由于 $n^\mathsf T J=0$，归一化对余弦的影响是一个已知的共同因子。用法向的三个分量还原角度，分别取 $\operatorname{atan2}(-n'_y,n'_z)$ 和 $\operatorname{atan2}(n'_x,\sqrt{(n'_y)^2+(n'_z)^2})$。最终在原始场上重查实际角度、步长、目标能量和每条射线的符号。只对保护带外还多出 $5\times10^{-13}$ 裕量的点择优。

49 个直接相加试探中 8 个满足原门限和同侧要求，49 个法向重构试探全部满足。每个中心最佳的额外试探都使用完整比例。与原控制相比，[这七次增益](directions.csv)均为正，但各自的波束或相位残差已超过 $10^{-5}$。因此这些点仍须校正。十进制复核使用 42 位及 62 位重算完整传播链和全部 66 个感知方向。对入选增量，两次结果之差小于 $10^{-31}$，与双精度最大差小于 $2.32\times10^{-14}$。

## 小步校正与限制

[第一次校正](correction.py)固定上一步得到的两块面板法向，在功率球上修正波束，在单位圆上转动各 RIS 相位，并允许各自的第三角调整。若 $w$ 是数字波束的实坐标单位向量，新波束使用 $(w+s)/\|w+s\|$，求导时保留归一化的雅可比。对约化梯度做步长 $2\times10^{-6}$ 的对称差分，取负雅可比的对称部分为曲率矩阵 $H$。其特征值下限设为 $10^{-3}$，用于处理近乎不变的自由度。试探必须通过实际物理条件，并且效用不降低、约化残差下降。首轮最多接受四次调整，保留每一步的回溯次数、约化梯度范数和效用。

这次调整先求牛顿方向，再按剩余半径等比例缩短。七项中有五项通过，设置 0、6 的第 80 个信道仍未通过。[保留这两次失败](correction.csv)，另从原联动试探出发，做一次[半径约束校正](bounded.py)。令 $H=V\operatorname{diag}(\lambda_i)V^\mathsf T$，$\ell_i=\max(\lambda_i,10^{-3})$。在正定二次模型下，约化梯度为 $g$ 时，半径约束解为

$$
s(\mu)=V\operatorname{diag}\left(\frac{1}{\ell_i+\mu}\right)V^\mathsf T g .
$$

若 $\mu=0$ 的步长可用，直接取它。否则对 $\mu\ge0$ 二分，直至步长不超过剩余半径的 95%。与等比例缩短相比，给曲率加同一正偏移会优先抑制低曲率方向的过大位移。两次替代试验均通过。保留[首批全部七个完整控制](corrected.json)和[后两项替代控制](bounded.json)。每个 `w`、`phase` 的第一块是实部，第二块是虚部。按 `number` 对应到 [原表](controls.csv)，只有 64、66 使用第二批替代项。

从原入选点直接计算实际位移，数字波束项是 $\|\Delta W\|_F^2/P$，相位项是 $36\|\arg(\theta'\overline{\theta})\|^2$，再加实际欧拉角位移范数平方。七项总距离均在 $10^{-4}$ 内。MATLAB [另外验算](check_correction.m)全部 16 个中间和最终状态、288 次试探。通过数量为 0、5、2，效用和同侧残差与 Python 的最大绝对差分别小于 $2.85\times10^{-14}$ 和 $1.81\times10^{-13}$。原 209 项在增设此核验入口后已完整重跑，结果相同。

[补充控制的线性界](seven.json)说明为什么要区分松弛来源。仅看原 E2，在七个新中心仍有五个线性下界超过 $10^{-8}$。恢复真实数值保护带的一阶条件后，七个上界均小于 $8.25\times10^{-11}$。每项价格、方向和带保护条件的证明均保存于 [seven-proof.json](seven-proof.json)。这些数值仅约束相应中心的线性子问题。例如设置 86、信道 19 的真实效用增量略高于原中心的线性上界，两者相差约 $8.74\times10^{-11}$，正说明不能将一阶界当成真实曲面上的收益上界。

[七个高分控制](seven.csv)用于说明原两项单轴试验的局限和可行改进量。它们没有重新加入跨设置比较，没有替换任何已发布曲线，也不能据此估计总体样本的典型增益。
