# 多星协作功率步中的零边际

[物理模型](../theory/README.md) · [原始复算记录](../regeneration/README.md) · [修正程序](price_path.py) · [从头重算](run_prices.py) · [快速检验](check_prices.py) · [English](#english)

**复算结论。** 在 3,494 个线性规划步中，有 60 步的资源边际全为零。修正后在这些步直接回退目标，全程未触发数值警告。重新求出的 216 个配置、1,152 个方法端点、11 幅主图和曲线表逐项一致。本次实验中，原先发生零除的中间结果并未用于更新功率。

## 为什么会出现除零

[从源码重算图 2–12](../regeneration/README.md)时，线性规划求解成功，但有些中间步出现 `invalid value encountered in divide`。这是公开复现的 [Python 功率求解器](../power.py#L149-L178)中的数值处理问题。论文未指定这套线性规划实现。这里单独修正和验证，主图、历史代码与早先的重算摘要均保留。

沿用[理论篇第 6 节](../theory/README.md#L295-L352)的记号。给定相位、波束方向及目标 $0<\xi=\gamma/(1+\gamma)<1$，令 $x$ 是各条流实际消耗的平均瓦数。$A,B$ 分别对应每瓦产生的有效信号和总接收功率，均已除以用户各自的外部噪声与干扰。$H$ 的各列衡量每瓦占用的归一化保护站干扰预算及逐星功率预算。程序内部用正的对角缩放改善条件数。还原到瓦特，辅助线性规划为

$$
\begin{aligned}
\max_{x\ge0,\ \eta\ge0}\quad &\eta\\
\mathrm{s.t.}\quad &(A-\xi B)^{\mathsf T}x\ge\eta\mathbf 1,\\
&H^{\mathsf T}x\le\mathbf 1 .
\end{aligned}
$$

原问题的目标 $\xi$ 可行当且仅当 $\eta^\star\ge\xi$。即便 $\xi>0$ 定得过高，辅助问题仍有零解 $x=0,\eta=0$。因此求解器返回成功时，也可能恰好得到 $\eta^\star=0$。

令 $t,r$ 是用户和资源约束的非负乘子。代码最小化 $-\eta$，将求解器返回的不等式边际取负得到这两组乘子。最大化形式的拉格朗日函数为

$$
\mathcal L=\mathbf1^{\mathsf T}r+
(1-\mathbf1^{\mathsf T}t)\eta+
x^{\mathsf T}\!\left[(A-\xi B)t-Hr\right].
$$

在 $x,\eta\ge0$ 上取上确界可知，对偶最小化 $\mathbf1^{\mathsf T}r$，要求 $\mathbf1^{\mathsf T}t\ge1$ 且 $(A-\xi B)t\le Hr$。每条流至少占用一颗卫星的正功率份额，辅助线性规划有界且可行。由线性规划强对偶及互补性，

$$
\mathbf1^{\mathsf T}r=\eta^\star,\qquad
\eta^\star>0\Longrightarrow \mathbf1^{\mathsf T}t=1.
$$

所以 $\eta^\star=0$ 时，资源边际必然全为零。若先除以各自的分量和，再检查目标值，资源价格就会产生 $0/0$。这一步也没有理由将资源价格随意补成均匀向量。

## 怎样保留有效的更新

[修正版](price_path.py#L70-L136)保留原线性规划、正的变量缩放、求解器及容差。只有在有限且为正的 $\eta$ 下才计算两组归一化价格。此时检查分量和、对偶恒等式以及返回值的有限性。令 $t$ 为归一化的用户价格。局部解和乘子唯一且对目标光滑时，包络导数为 $d\eta^\star/d\xi=-x^{\mathsf T}Bt$。求 $\eta^\star(\xi)-\xi=0$ 的牛顿步为

$$
\xi_{\rm next}=\xi+
\frac{\eta^\star-\xi}{1+x^{\mathsf T}Bt}.
$$

分支变化时将它当作试探步。后续按实际波束、平均发射功率、保护站泄漏和价格上下界验收。

- 若 $\eta=0$，先记录中间步，再将 $\xi$ 减半。该步不使用任何归一化价格。这与原算法遇到零值后采用的目标相同。
- 若第 20 步仍返回零，显式报告 `PriceError`，不返回未定义价格。若第 20 步为正但未通过 $|\eta-\xi|<10^{-10}$，保留临时候选并在 `capped` 记载，仍须通过外层检验。
- 若 $\eta>0$ 但任一组价格之和为零，立即报告错误。负目标值、非有限价格或小于 $-10^{-9}$ 的价格同样报错。对处于求解容差内的微小负价格，延续原有截零处理并记录数量和最负值。两组原始边际和的误差分别按绝对值和除以 $\max(1,\eta)$ 检查，限值为 $10^{-6}$。

[调用范围](price_path.py#L144-L163)限定在一次单独运行的进程内。临时替换 `power` 和 `wave_prices` 两处引用的价格归一化与功率分配函数，结束或抛出异常时恢复。请在独立进程运行，避免与同进程的其他求解线程共用这些模块。修正路径把 `RuntimeWarning` 提升为错误。只在特定的旧版反例检查中捕获预期的警告。

## 在图 11 的一次实际求解中复现

取 [S075](../propagation/curves.csv#L1116-L1117)，单星纬度为 $2.5^\circ$，天线排布 $4\times12$，功率预算 150 W，保护站干扰限额为噪声功率的 0.07 倍。[第 1,264 次功率分配](skips.csv#L2)是本次遇到的首个零值。它来自 MR 分支的一次中间求解。

[实际输入](witness.json)包含 $A,B,H$ 和目标 $\xi=0.9543427508490435$。第一步的两个资源乘子都是零。利用这组数据，可以只做六个内积就验证最优值确实为零。取下面的非负向量，它将[求解器返回的用户乘子](witness.json#L134-L143)取八位小数，并把第四项从零调到 0.001，以便在所有不等式上留出余量。

$$
\begin{aligned}
\tilde t=\big(&0.03108658,\ 0.55603357,\ 0.37248158,\\
 &0.001,\ 0.00929563,\ 0.03110263\big)^{\mathsf T}.
\end{aligned}
$$

直接代入可得 $\mathbf 1^{\mathsf T}\tilde t=1.00099999$，$(A-\xi B)\tilde t$ 最大分量约为 $-1.0084\times10^{-6}$。所以 $(\tilde t,0)$ 对偶可行，给出零上界。辅助线性规划取零也可行，上下界相等。这里用调整后的乘子作数学验算，优化器始终使用它自己求得的乘子。

```python
import json
from pathlib import Path
import numpy as np

w = json.loads(Path("witness.json").read_text(encoding="utf-8"))
t = np.array([.03108658, .55603357, .37248158, .001, .00929563, .03110263])
residual = (np.array(w["signal"]) - w["target"] * np.array(w["total"])) @ t
assert t.sum() > 1 and residual.max() < -1e-6
```

程序先把下一步的目标减半到约 0.47717138，第 5 步得到 $\eta\approx0.83635085$。这次内部调用返回的六条流合计约 13.523923 W，归一化资源价格为 $(1,0)$。[整套相位搜索后](endpoints.csv#L1112-L1113)，S075 的 MR-TTS-TS 使用约 13.524665 W，保护站干扰达到噪声功率的 0.07 倍，六人最低 SINR 为 5.11127180。图 11 展示的是最后选定的可行设计。

## 检验与复算命令

在本目录使用 [Python 3.12、NumPy 和 SciPy](../../../RUN.md)。先复查中间步骤、分支与全量归档摘要，或直接从头求解再比较。输出路径请指定尚未创建的目录。

```sh
python -B check_prices.py
python -B run_prices.py --out fresh
```

如需让生成和比对完全分开，按下列顺序从本目录执行。第一步复制[已有的 18 个源文件](../regeneration/rebuild.py#L17-L21)和[本目录的 3 个脚本](run_prices.py#L16-L17)，没有任何历史解、输入表或图片。第二步只用源码副本，第三步才读取[主图目录](../propagation/)。

```sh
python -B run_prices.py --copy-code src-only
python -B src-only/guarded/run_prices.py --standalone --out separate
python -B check_prices.py --run separate
```

[快速检验](check_prices.py#L41-L127)会解几组很小的线性规划，不做相位搜索。[检验记录](tests.json)覆盖以下情形。

- 在实际系数上，对老程序把警告升为异常，确认能复现。单独允许老程序记录该警告并完成求解，再与严格模式下的修正版比较。功率、两组价格和步数完全相同。
- 取 $A=2,B=3,H=1$。原始分式最大值为 $2/(1+3)=0.5$。从 0.25 开始两步得到该值。从 0.9 开始，先遇到零值，退到 0.45，再用两步达到同一结果。
- 改为 $A=0$，连续 20 步都为零，触发异常。两组价格均未发生除法。
- 逐项确认归一化函数会拒绝全零向量、非有限值和明显负值。再检验正目标下边际和不符合对偶恒等式时能否报错。另测容差内微小负值的截零记录和抛出异常后的函数恢复。

## 从头求解后的差异表

本次计算只在含有上述 21 个源码文件的副本中求解和绘图，用时约 221 秒。环境为 Python 3.12.16、NumPy 2.3.5 和 SciPy 1.18.1。生成结束后另开比对流程，从[原始状态](../propagation/sphere/states/)构造参考端点。[对比结果](comparison.json)如下。

| 核对对象 | 数量 | 差异数 |
|---|---:|---:|
| 三星配置与控制记录 | 120 | 0 |
| 单星配置与控制记录 | 96 | 0 |
| [逐配置、逐方法端点](endpoints.csv) | 960 + 192 | 0 |
| [曲线表](../propagation/curves.csv) | 1,360 行 | 0 |
| [图 2–12](../propagation/README.md) | 11 个 SVG | 0 |

配置按[规范化 JSON](../regeneration/rebuild.py#L52-L72)的 SHA-256 摘要逐个比较。端点表中的 `minimum` 是最低线性 SINR，`total` 是六人的频谱效率之和，单位为 bit/s/Hz。`upper` 是固定相位下最低 SINR 的功率步上界，`gap` 是上界减去可行值再除以 $\max(1,\mathrm{upper})$。`watts` 是各星平均发射功率的最大值，`gt` 是保护站干扰功率除以噪声功率。`sha256` 还覆盖几何版本、配置、方法、控制和停止记录。PA 复用 AP 的相位，[计算摘要时一并纳入](run_prices.py#L42-L55)。

本次生成的曲线表和 11 个 SVG 共 884,510 字节，均与主档逐字节一致。另由六人 SINR 重构每行指标，逐图检查 1,726 个点的数值标签。图 12 在最低 SINR 设计上求和，其他图取最低 SINR。若在另一环境复算不一致，`changed_settings`、`changed_files` 和 `endpoint_differences` 会分别列出配置、文件与每个变化端点的前后两行。源码摘要也参与比较。保留原文件的 LF 行尾有助于复核。脚本用非零退出码表示比较失败。

[求解统计](summary.json#L13-L23)中的 1,440 次调用指进入线性规划的功率分配次数。[直接均衡已成功](../power.py#L181-L194)的求解不会进入这条路径。3,494 步中有 3,434 步取正值，归一化前的对偶边际和最大误差小于 $3.34\times10^{-15}$。没有一次线性规划分配触及步数上限，也没有微小负值需要截零。

[全部 60 次零值](skips.csv)集中在 10 个单星配置的 MR 分支。每次均发生在第 1 步，资源价格之和为零。30 次在第 5 步结束，另 30 次在第 6 步结束。`call` 是整次扫描中线性规划分配的调用序号，`step` 和 `stop` 是该次调用内的迭代序号，`final_eta` 是该次分配最后的辅助目标。记录中的 `-0.0` 等于零。

[外层停止情况](summary.json#L54-L126)也保留不变。1,656 个相位起点中有 5 个未通过功率步间隙检查。M006 的三个 AP 起点都在其中，固定胜出相位做 14 轮价格修正后，间隙由 $5.81\times10^{-7}$ 降至 $8.05\times10^{-8}$。S079 和 S086 各有一个未通过的起点。全部 1,152 个输出端点通过功率、泄漏与固定相位上下界检查，最大间隙约 $1.63\times10^{-7}$。相位本身仍由有限起点的局部搜索确定，见[额外精修](../polish/README.md)。图 13 的[计时实验](../clock9/README.md)未在这里重复。

## English

Run `python -B check_prices.py` here for small LP regression tests, the real intermediate failure, and a check against the released solver states and figures. Run `python -B run_prices.py --out fresh` to solve all 216 settings and draw Figures 2–12 before opening the reference bank. The three commands above using `--copy-code`, `--standalone` and `--run` separate the two stages.

The previous Python reconstruction normalized two groups of LP multipliers before checking the auxiliary objective. Strong duality makes the sum of the resource multipliers equal to that objective. At zero, division gives an undefined price. The revised solver records the event, halves the trial target and skips both divisions. It rejects an unresolved zero at the last step. At positive steps the solver keeps the established update and checks the two dual sums. A direct inequality check on [S075](witness.json) above proves that a zero LP optimum can occur with real physical coefficients.

The source-only run recorded 60 zero steps among 3,494 LP steps. All occurred at the first iteration of a single-satellite MR allocation. All 1,152 endpoints matched, including the controls. The 11 SVGs and one CSV were byte-identical. Five phase starts still missed a stopping test. All selected endpoints passed the fixed-phase power checks. The correction leaves the limitations of the local phase search intact.
