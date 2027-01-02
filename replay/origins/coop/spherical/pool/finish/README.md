# 共享候选选优后的角度收尾

**73 项全部通过原角度检验，合并后为 552/552。** [原控制](../states/)保持不变。新增求解只对选优后未达标的角度进行。按存档最低 SINR 计，71 项提高，另两项的降低均小于 $3\times10^{-12}$。收紧功率以确保正余量后，仍有 [25 项超过旧指令全集的功率上界](supply.csv)。多数收尾只影响精度。最大相对改善为图 9 的 AP 方案，约 **0.2103%**。

[逐项对照](finish.csv) · [联动 PA 方案](pa.csv) · [固定 AP 波束的角度上界](phase_bounds.csv) · [预算对照](comparisons.csv) · [公开复算](#公开复算)

## 看图与核对曲线

[图 2](figure-02.svg) · [图 3](figure-03.svg) · [图 4](figure-04.svg) · [图 5](figure-05.svg) · [图 6](figure-06.svg) · [图 7](figure-07.svg) · [图 8](figure-08.svg) · [图 9](figure-09.svg) · [图 10](figure-10.svg) · [图 11](figure-11.svg) · [图 12](figure-12.svg)

[1,360 行数据](curves.csv)包含六个单独的 SINR，各图的最低值与和速率来自同一条物理记录。图 12 沿用原版的纬度范围。[架构比较](architecture.csv)还列出单星在 2.5° 时的和速率。图中共 1,726 个点，同一控制在不同分面可重复出现。图 11 和 12 单独对齐候选预算的实验见[等候选数对照](../matched/README.md)。

在这里执行 `python -B curves_finish.py` 会加载两批控制，逐用户验证合并后的完整状态，再重算每个点并核对图表文件。用 `python -B curves_finish.py --out fresh-panels` 可生成新的图和表。`--states` 可指定新解的目录，其中需包含全套 `angles-*.json`。图 13 的计时另属[独立基准](../../../clock9/README.md)，不代表新增步骤的时间。

## 哪些变化值得区分

### 图 9 的 M096，角度改动和重新分配功率都有作用

取地面 Rician 因子 6 dB、低轨因子 10 dB、每星 50 W、保护门限 0.06 倍接收噪声、每用户 25 个单元。[上次选优](../candidates.csv)中，同一组 MR-TTS 候选角度被 AP、MR-S、MR-TTS 同时选中。只有 MR-TTS 的角度已经通过本方法的检验。重新计算时保持各自的发射规则。

| 图 9 方案 | 原最低 SINR | 新最低 SINR | 相对变化 |
|---|---:|---:|---:|
| AP-Joint | 5.68206512 | 5.69401389 | +0.2103% |
| MR-S-Joint | 4.96868644 | 4.96987918 | +0.0240% |
| MR-TTS-Joint | 5.01453224 | 5.01453224 | 沿用 |
| MR-S-PA | 4.96868644 | 4.96167461 | −0.1411% |
| MR-TTS-PA | 5.01453224 | 5.00388510 | −0.2123% |

AP 用原波束单独改相位时，最低 SINR 的增加量上界为 0.004493。重新分配波束与功率后实际增加 0.011949，超过只改相位的上界。新端点的三颗星分别用 23.06550、0、21.71065 W，保护站干扰约为 0.06，和速率从 16.44176 增至 16.45723 bit/s/Hz。原联合梯度与最大用户块梯度为 0.01383 与 0.10868，[31 次 L 步及 1 次 B 步后](states/angles-20-29.json)分别降至 $1.46\times10^{-10}$ 和 $2.02\times10^{-8}$。

PA 只使用 AP 选定的相位，最低 SINR 没有参与 AP 的目标选择。38 个多星 AP 更新后，两个 PA 方案都重新求功率，共 76 项。其中 32 项增加，44 项降低，最大相对降低发生在上表的 MR-TTS-PA。原 AP 配原 PA 的整套结果仍可用。比较同一组 AP 指令时不能混用前后的 PA 值。

### 图 6 的 M054，变化主要来自功率精度

每用户 45 个单元时，AP 的原区间为 $[10.89640822037,\,10.89640836077]$。相位不动，先用活动集校正将可行值提高到 10.89640836076。随后一次角度块更新得到 10.89640836078。前后差值约 $1.40\times10^{-7}$，其中高于旧相位功率上界的部分仅约 $1.56\times10^{-11}$。这是唯一一次活动标志变化。将全部差值解释为角度收益会夸大效果。

两个极小的负变化来自单星 AP。S083 低 $2.66\times10^{-12}$，S087 低 $9.15\times10^{-13}$。S083 从价格和指令重建的旧可行值本身与原档末位有差异。两例的初末固定相位数值区间均有交集，完整数值保留在表中。

### 收紧预算余量，再和旧指令全集比较

浮点数在边界附近可能略微超限。另用 [supply.py](supply.py) 将 1,152 个控制的每条流**功率**乘 $\alpha=1-10^{-7}$，对 AP 相当于把发射幅度乘 $\sqrt{\alpha}$。高轨干扰和噪声不变，新 SINR 满足

$$
\frac{\alpha S_i}{D_i}
\le
\frac{\alpha S_i}{\alpha(D_i-\eta_i)+\eta_i}
\le
\frac{S_i}{D_i}.
$$

[逐链路回代](supply.json)得到的每星功率余量均大于 $9.99\times10^{-8}$ W，保护站余量均大于 $9.99\times10^{-10}$。任一用户相对损失小于 $10^{-7}$，对原价格上界的最大归一化价差低于 $9.98\times10^{-8}$。收紧仅用于展示带正余量的可行策略，原表和角梯度仍按未缩放的控制核对。

[严格可行值对照](supply.csv)还取出原来该配置、该方法**全部入围指令**各自的功率上界，令 $U_{\rm pool}$ 为这些上界的最大值。若收紧后的新最低值仍超过 $U_{\rm pool}$，就无法仅靠选取原集合内另一指令并重解功率达到该新值。用 $10^{-9}\max(1,U_{\rm pool})$ 作数值区分阈值，73 项中有 25 项越过它，包括 AP 4 项、MR-S 3 项和 MR-TTS 18 项。最小越界量约 $7.54\times10^{-7}$。M096 的 AP 收紧后仍达 5.69401338，对应旧集合上界为 5.68206512。对未超过上界的各项，不能凭此比较判定哪组指令更好。

## 为什么统一在角度和功率两处验收

[共享候选搜索](../README.md)把同一信道条件下的候选指令重新定价，预算各自独立。若本档最后选中了邻档或另一方法的角度，这个角度未必也在当前组合下做过收尾。功率的上下界只能回答固定指令时发射端还有多大改进空间。这里冻结入选的 552 个控制，按原阈值找出 73 个待查项，逐个续算。已经通过的 479 个不增加搜索预算。

本实验保留档案键名，便于从 [pool/states](../states/) 找到对应记录。三种方法经过共享指令和联合精修，对比时用 Joint 名称。原始三起点结果在[上两级目录](../../README.md)。

| 档案键名 | 续算含义 | 多星 | 单星 |
|---|---|---:|---:|
| AP-AO | AP-Joint，联合设计统计波束与角度 | 38 | 5 |
| MR-S-TS | MR-S-Joint，统计匹配方向随角度变化 | 5 | 0 |
| MR-TTS-TS | MR-TTS-Joint，快时标匹配方向随角度变化 | 3 | 22 |

全程沿用[有限距离模型 D1–D5](../../DERIVATION.zh.md)，每个面板到本用户的路径、每个发射单元到每个面板单元的路径均带实际距离相位。每星每用户一条独立数据流，卫星间的有用功率相加。输入包括单星原有的 $6\times8$ 和 $4\times12$ 两种阵形。没有更换信道、预算、用户或散射模型。

### 固定相位的价格和可行解

用每颗星的平均功率除以对应上限，保护站干扰除以门限，组成无量纲向量 $C$。$S_i,D_i$ 为用户 $i$ 的有用功率与分母，$\eta_i$ 为该分母中的高轨来波与噪声。选取两个单位单纯形价格 $t,\rho$，$\lambda_i=t_i/\eta_i$。计算所有流的加权有用功率对加权卫星总接收功率加资源成本之比的最大值 $\xi$。AP 对任意发射方向取最大 Rayleigh 比，MR 用相应的二阶和四阶矩。由逐流不等式求和得到

$$
\begin{aligned}
\sum_i\lambda_i S_i
&\le \xi\left[\sum_i\lambda_i(S_i+D_i-\eta_i)+\rho^\mathsf T C\right]\\
&\le \xi\sum_i\lambda_i(S_i+D_i).
\end{aligned}
$$

用 $L=\min_i S_i/D_i$ 表示可行方案的最低 SINR。对 $0<\xi<1$，固定当前角度有 $L\le\gamma^\star\le U=\xi/(1-\xi)$。保存每个端点的价格、功率系数、全部六个用户的 SINR 和归一化价差 $(U-L)/\max(1,U)$。

[定价步骤](close_angles.py)先用上一次功率支持集作初值，以 $10^{-10},10^{-4},10^{-2}$ W 为候选截断，仅尝试不同支持集。[活动集牛顿校正](../../../polish/face.py)在该子集上解互补条件，价差检验重新放回全部流和全部约束。未闭合时可回到[原求解器](../transfer.py)做热启动和冷启动。每个接受步要求归一化价差的绝对值至多 $2\times10^{-10}$，每星超额至多 $10^{-8}$ W，保护站超额至多 $10^{-9}$ 接收噪声单位。这些是浮点验收容差。没有从邻点搬用功率或上界。

### 两种角度步

令 $\theta$ 为所有单元的实角度，$Z=\sum_i\lambda_iD_i$。在当前解冻结 $L,\lambda,\rho,Z$，也冻结 AP 的发射波束或 MR 的未归一化匹配方向前的**系数**。使用

$$
G(\theta)=\frac{\sum_i\lambda_i(S_i(\theta)-L D_i(\theta))
               -L\rho^\mathsf T C(\theta)}{Z}.
$$

在功率最优、活动集正则且最优值光滑时，$\nabla_\theta G$ 给出最优值的导数。MR 中发射功率与保护站泄漏都随匹配方向而动，AP 中固定波束后这两项为常数。两者都要对高轨干扰求导。L 步采用 12 对历史向量的 L-BFGS 上升方向，单分量至多 0.6 rad。遇到活动集切换时，这个方向仅供试探，是否接受取决于重新定价后的可行值。

AP 还检查每个用户的无权角梯度，避免小价格压低联合梯度而掩盖某个用户的可改进量。固定波束 $w_{jk}$，令 $x_i=[1,z_i^\mathsf T]^\mathsf T$ 包含常数与用户 $i$ 的单位模指令。用直达均值 $d_{ji}$、稠密级联矩阵 $J_{ji}$、散射协方差 $V_{ji}$ 组成行向量

$$
r_{jki}=[w_{jk}^H d_{ji},\ w_{jk}^H J_{ji}].
$$

记 $r_{gi}$ 为高轨直达与级联均值组成的行向量，$\nu_i$ 为高轨散射功率，$e_0$ 为常数坐标。则单用户比值为

$$
\begin{aligned}
A_i&=\sum_j r_{jii}^H r_{jii},\\
B_i&=\sum_j\sum_{k\ne i}r_{jki}^H r_{jki}+r_{gi}^H r_{gi}\\
&\quad+\left(1+\nu_i+\sum_{j,k}w_{jk}^H V_{ji}w_{jk}\right)e_0e_0^\mathsf T,\\
f_i&=\frac{x_i^H A_i x_i}{x_i^H B_i x_i}.
\end{aligned}
$$

所有用户的散射功率都进入分母，包括本用户信号对应的散射。B 步对每个块做至多三次带平移的实角 Hessian 牛顿更新，把六行的提议同时送回功率求解器。[二次型导数与更新](../../../polish/block_finish.py)可复用，这里的矩阵构造直接处理 $J,V$，不采用切平面的秩一分解。P 步只收紧输入相位处的功率区间。

原检查为 $\|\nabla G\|_\infty\le5\times10^{-8}$，AP 另要求 $\max_i\|\nabla f_i\|_2\le5\times10^{-6}$。将各残差除以各自阈值，取适用项最大值 $R$。本次求解目标为 $R\le0.72$，留出跨平台复评空间。每项最多 270 次 L 步提议和 24 次 B 步提议，每次最多测试 18 档长度。AP 联合梯度至多 $5\times10^{-7}$ 或 L 步失败时可试 B 步。正斜率方向按 $10^{-4}$ 倍线性预测增长量做回溯判断。若收益不足，仅允许残差减少超过 12% 且最低 SINR 低于历史最好值的量不超过 $2\times10^{-12}\max(1,L_{\rm best})$ 的数值平局。

### 独立角度检查

在单个角度上对真实场做移相，直接使用固定系数重算 $G$ 中的非常数项。[harmonics.py](harmonics.py) 不调用求解器的导数。AP 场关于 $e^{it}$ 仿射，功率至多含一次谐波。MR 方向随场改变，最高次来自四阶矩，至多二次谐波。对变化后的 $F(t)=G(\theta+t e_k)$，令 $A=[F(\pi/2)-F(-\pi/2)]/2$，得到

$$
F'(0)=
\begin{cases}
 A,&\text{AP},\\
 (1-\sqrt{2})A+F(\pi/4)-F(-\pi/4),&\text{MR}.
\end{cases}
$$

原因是奇部至多为 $b_1\sin t+b_2\sin(2t)$，两档移相恰好提取 $b_1+2b_2$。这里冻结的 $Z$ 与 $L$ 不随移相重算。该恒等式核实的是带固定乘子的实角导数，不能替代对重优化后最优值可微性的判断。AP 还逐用户将 Hessian 乘向量与[直接波束表达式](../../dense_links.py)的梯度中心差分对照，步长 $10^{-5}$ rad。

### 固定 AP 波束，还能从任意相位获得多少收益

梯度小并不排除鞍点或其他更好的相位。本次还对每一个 AP 用户块计算可独立复验的上界。固定现有发射波束，对某用户略去下标，定义

$$
Q=A-fB,\qquad y=\operatorname{Re}(\bar x\odot Qx).
$$

原指令满足 $\sum_k y_k=x^H Qx=0$。取 $c\ge0$ 使 $\operatorname{diag}(y)+cI-Q\succeq0$。对任意另一个增广单位模向量 $u$，设 $b_0=1+\nu_i+\sum_{j,k}w_{jk}^H V_{ji}w_{jk}>0$，有

$$
\begin{aligned}
u^H Q u &\le \sum_k y_k+(M+1)c,\\
f(u)-f(x)&\le\frac{\sum_k y_k+(M+1)c}{b_0}.
\end{aligned}
$$

分母下界来自不随相位变化的噪声和散射，其余项是模平方之和。计算时取 $Q-\operatorname{diag}(y)$ 的最大特征值与零的较大者，再加 $16(M+1)\epsilon_{\rm mach}\max(1,\|A\|_\infty,f\|B\|_\infty)$ 并做 Cholesky 复核。这是双精度检验，没有采用区间算术。把六个 $f_i$ 分别加上该上界再取最小，减去当前最低值，可得固定全部发射波束时，任意六行相位一起改变的收益上界。若重新定价、改变发射波束或采用随相位而变的 MR 方向，该界便不适用。固定相位的发射上界和固定波束的相位上界都很小，也不能将两者相加推断联合全局最优。

## 数值验收和解读范围

[新增项核验及重算摘要](rebuild.json)、[全量核验](checks.json)和[MATLAB 独立回代](native.json)使用相同的完整状态。

| 检验 | 本次续算 | 合并全部 |
|---|---:|---:|
| 角度检验通过 | 73 / 73 | 552 / 552 |
| 端点物理回代，含 PA | 149 | 1,152 |
| 联合梯度最大无穷范数 | $3.60\times10^{-8}$ | $4.99\times10^{-8}$ |
| AP 用户梯度最大二范数 | $1.44\times10^{-6}$ | $4.66\times10^{-6}$ |
| 移相检验的角坐标数 | 10,980 | 82,800 |
| AP Hessian 方向检验数 | 258 | 1,296 |

- 73 项合计重新定价 620 次，接受 555 步，包含 511 步 L、43 步 B 和 1 步 P。65 次回溯拒绝，没有因价差未闭合而弃用的角度试探。76 次 PA 定价另计。
- 149 个新端点的最大绝对归一化功率价差小于 $2.74\times10^{-13}$。[独立 Python 回代](../../verify_exact.py)重建二阶和四阶矩，用 Cholesky 分解检查 AP 方向，合并全网格的最大数值偏差小于 $5.41\times10^{-12}$。移相检验最大绝对误差小于 $7.49\times10^{-14}$。含续算前的 AP 方向检验，最大 Hessian 相对尺度误差小于 $8.12\times10^{-12}$。
- 216 组最终 AP 固定波束后，再改任意相位的最低 SINR 收益上界均小于 $9.22\times10^{-11}$，任一单用户块的收益上界小于 $1.41\times10^{-9}$。未发现最大实角 Hessian 特征值超过 $10^{-8}$ 的用户块。这些检查都只在当前发射选择下成立。
- MATLAB 自行重建几何和传播相位，核对 6,912 个用户 SINR。最大 SINR 差小于 $4.45\times10^{-10}$，最大每星功率超额小于 $1.14\times10^{-13}$ W，保护站超额小于 $4.18\times10^{-12}$。没有超出原 Python 的功率、干扰或价差容差。跨语言回算的最大归一化价差约为 $6.10\times10^{-10}$，大于收尾时采用的严格价差阈值。该阈值用于同一数值模型内的步长选择，不能用跨语言回算宣称相同精度。
- 按[上一级预算检查](../audit.py)复评 4,592 个可比的预算与策略组合，含 624 个相邻比较。以 $10^{-7}\max(1,L_{\rm low})$ 判断下降，前后都只有 4 处 PA 下降，其中 3 处相邻。PA 必须采用本档 AP 指令，预算放宽后这条指令可以更换。其余方法没有越过该阈值的下降。本次只在原来的 73 个终点增加计算，对新角度没有跨预算再次共享。这个现象是逐项复查结果，不保证其他信道或换用其他优化器后也满足单调性。

### 如何对应原始记录

- [finish.csv](finish.csv) 与 [pa.csv](pa.csv) 中的最低 SINR 是线性值。before 和 after 来自存档，fraction 为相对变化，upper0 和 upper1 为各自相位处的上界，beyond 为新可行值减去旧上界，gap 为新归一化价差。sum0 和 sum1 是 $\sum_i\log_2(1+\mathrm{SINR}_i)$，单位 bit/s/Hz。PA 行用相同 index 关联 AP 行。
- [phase_bounds.csv](phase_bounds.csv) 的 joint 是固定 AP 波束时任意六行相位对最低 SINR 的改进上界，individual 是六个单用户改进上界的最大值，eig 是六个用户块 Hessian 中最大的特征值。后缀 0、1 分别表示续算前、后。
- [states](states/) 保存新角度、发射系数、价格、资源占用、逐用户 SINR 和每次接受的路径。path 每行依次为步骤类型、减半次数、最低值、功率上界、联合梯度无穷范数、最大用户块梯度二范数。没有 AP 用户块检验的 MR 项最后一列为空。initial 为用存档指令和价格重新构造的起点。表中的 before 则直接保留原值。
- [comparisons.csv](comparisons.csv) 仅列出现过预算回落的组合。cover 为 1 表示两档间没有另一组预算同时位于二者之间。

## 公开复算

使用[项目的 Python 环境](../../../../../RUN.md)，进入本目录。简短验收和完整回代都只读，按所有已存指令重新算场和功率，核对导数和表格。

```sh
python audit_finish.py
python audit_finish.py --full
python supply.py
```

从上一级的原始入选控制重新求解 73 项，指定尚不存在的输出目录。求解器不读本目录的结果，也不读图。索引以 [finish.csv](finish.csv) 为准。预览时可加 `--first 22 --stop 23` 单独求 M054。正式验收需完整的 0 到 72，不自动填补空缺。

```sh
python close_angles.py --out my-finish
python audit_finish.py --archive my-finish --full --tables my-tables --export my-replay
python supply.py --archive my-finish --out my-supply.csv
```

使用可选导出时，Python 将原控制与新控制在内存合并，只把回代需要的字段写入独立目录。随后在本目录启动 MATLAB，调用已发布的[逐链路复核程序](../../check_exact.m)。

```matlab
addpath('../..')
m = check_exact('multi', fullfile(pwd,'my-replay'));
s = check_exact('single',fullfile(pwd,'my-replay'));
```

同一计算环境下从原控制再次执行求解入口，重算完毕后才读取本目录归档比较，8 个状态文件逐字节一致。大规模重算的来源是[完整距离三起点求解器](../../solve_exact.py)及[共享候选搜索](../README.md)。本目录专门验证选优之后还有多少未消除的角度残差，依赖上一级的完整状态，单独运行不会从几何重新生成这些起点。不同数学库可能改变活跃集合或最后几步的顺序，应以完整物理回代、价差和实际角梯度为准。

## English summary

The original pooled results stay intact. Of 552 selectable phase controls, 73 missed at least one applicable gradient threshold. All 73 passed after extra angle and power steps. Repricing the 76 dependent PA controls can lower their scores. The entire merged run has 1,152 endpoints and was also checked in MATLAB. With every stream power multiplied by 0.9999999, 25 corrected controls still beat the maximum fixed-phase price bound over their previous finite menus. The AP phase bound holds at fixed beams. Neither it nor the fixed-phase power bound certifies a joint global optimum.
