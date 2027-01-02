# Low-Altitude ISAC with Rotatable Active and Passive Arrays

[Ziyuan Zheng et al., preprint v2](https://arxiv.org/abs/2512.20987v2) · [Figs. 2–17](../isac-kkt/receiving/final/README.md) · [Reference comparisons](GALLERY.md) · [Numerical findings](RESULTS.md) · [Run Python and MATLAB](RUN.md) · [Parameters](PROVENANCE.md) · [Method](METHOD.md) · [Data](DATA.md)

**Recommended figures.** The [combined Figs. 2–17](../isac-kkt/receiving/final/README.md) and [706 plot rows](../isac-kkt/receiving/final/coordinates.csv) include further optimization at the receiving settings and tests near angular limits. Each draw uses one feasible design for rate, sensing error and utility. To compare budgets, follow the [first transfer](REVISED.md), [fourth-stage rescan](FINAL.md), [first joint selection](../isac-kkt/README.md) and [receiving-setting search](../isac-kkt/receiving/README.md).

![Utility over transmit power after combining the receiving-setting refinements](../isac-kkt/receiving/final/charts/final-03.svg)

**How much does joint rotation help in independent runs?** At 30 dBm with directional elements, two users and sensing weight 10, allowing both arrays to turn raises mean utility from 1.820 to 3.979 compared with rotating only the base station. Mean sum rate rises from 8.954 to 10.025 bit/s/Hz and beampattern NMSE falls from 0.713 to 0.605. Those are independent designs on the same 100 simulated channels, before sharing any feasible states across settings.

![Paired effects of allowing both arrays to rotate at 30 dBm](charts/paired.svg)

## 中文导读

核心思路是把基站和 RIS 的机械姿态纳入通感联合设计。基站旋转既会改变用户直达信道，也会改变照射到 RIS 的信号。RIS 旋转会再改变入射和出射的阵列响应。代码联合优化两端的六个欧拉角、36 个反射相位、通信及感知波束和方向图缩放系数。

建议使用[合并后的图 2–17](../isac-kkt/receiving/final/README.md)和[对应数表](../isac-kkt/receiving/final/coordinates.csv)。在相同信道与相容约束内，第一次复用替换了 39,000 个终态中的 16,210 个，含 3,348 次功率换算。对这些方案再优化，并在同一信道上重新比较。30 dBm、b = 2、ρ = 10 的双端旋转组（设置 42），前四阶段平均效用依次为 3.979、6.697、6.970 和 7.018。查看[首次复用记录](selection/)和[第四阶段来源](../isac-polish/rescan-sources.csv)可以区分架构本身与追加搜索的影响。

随后用联合二阶法更新发射波束、反射相位和转角，再做[首次联合选择](../isac-kkt/selection.csv)和[逐项复核](../isac-kkt/selected/README.md)。这个设置的平均效用达到 7.12744。按接收档重新优化和交换、补算限位难例再合并，平均效用为 7.20461，和速率为 9.44007 bit/s/Hz，NMSE 为 0.22355。各阶段额外计算量不同。

这里保留三种证据。第一种是可以直接对应历史文件的数值。图 8–10 中固定基站和固定 RIS 的三条线，按论文的前 100 个信道取均值，15 个读数均在读图精度内。第二种是按核实后的参数重新求解的 16 张仿真图。更正求解方式及边界条件后，图 2–16 的 558 个独立新均值均超出旧图极窄的读数余量，差值[逐图列出](RESULTS.md)。第三种是用相同信道检查参数口径和求解策略对结果的影响。

| 关注的问题 | 查看位置 |
|---|---|
| 功率、天线数、用户数、转角范围与感知权重的新版数据 | [合并主图](../isac-kkt/receiving/final/README.md) · [首次联合选择](../isac-kkt/README.md) · [第四阶段](FINAL.md) · [首次复用](REVISED.md) |
| 旧图、独立求解和复用的差别 | [逐图比较](GALLERY.md) |
| 当年使用的噪声、随机信道、目标区域和分支归属 | [参数来源与分组](PROVENANCE.md) |
| 共轭、感知项符号、角度单位、后向响应和迭代策略 | [公式推导和修正](METHOD.md) |
| 如何先跑两个种子，再扩展到整张图 | [操作说明](RUN.md) |
| 不同方案是否真的使用同一信道，哪些返回触及预算 | [逐列说明](DATA.md) |

### 30 dBm 下独立求解的配对结果

基站 2 × 2、RIS 6 × 6、两名用户。下表为权重 10 下、独立优化后未复用其他方案的均值。和速率单位为 bit/s/Hz。固定 RIS 仍优化相位，“移除”表示通信和感知的反射路径均关闭。

| 基站 / RIS | b = 0 效用 | b = 0 和速率 | b = 0 NMSE | b = 2 效用 | b = 2 和速率 | b = 2 NMSE |
|---|---:|---:|---:|---:|---:|---:|
| 旋转 / 旋转 | 4.293 | 8.989 | 0.470 | 3.979 | 10.025 | 0.605 |
| 旋转 / 固定 | 3.603 | 8.750 | 0.515 | 1.820 | 8.954 | 0.713 |
| 旋转 / 移除 | −0.202 | 8.496 | 0.870 | 0.169 | 9.075 | 0.891 |
| 固定 / 旋转 | 2.257 | 6.462 | 0.421 | −0.212 | 6.225 | 0.644 |
| 固定 / 固定 | 1.252 | 5.903 | 0.465 | −2.959 | 5.321 | 0.828 |
| 固定 / 移除 | −1.734 | 5.615 | 0.735 | −4.402 | 5.316 | 0.972 |

两个指数下，双端旋转的平均效用都在六个方案中最高。单项指标有不同取舍。例如 b = 0 时，固定基站、仅旋转 RIS 的平均 NMSE 降至 0.421，代价是和速率也降到 6.462。论文中的“无 RIS”还有只关闭用户侧链路的解释，另做了[保留感知反射的对照](charts/user-taps.svg)。

### 哪些地方需要修正

| 观察结果 | 处理和证据 |
|---|---|
| 历史增益函数先截断负余弦，再取零次幂，导致 b = 0 时背面也有增益 | 主表显式判断正面。另保留历史双面求解，以及球面平均增益不变的同设计复评 |
| 旧波束更新中复共轭位置与感知损失符号会共同影响方向 | 500 个相同起点上，每个起点固定缩放量走 50 步。旧系数有 1,011 步下降，两处一起修正后为 0 步。旧代码另有整块拒绝机制，下降步数不能直接当成原实验失败次数 |
| 角度输入标为度，部分求解路径会直接传给弧度三角函数。若功率初值保持 1 W，26 dBm 时会超出预算 | 在创建场景时统一单位，在初始化和每次迭代后检查功率。历史固定阵列的角度均为零，不受单位影响 |
| “无 RIS”既可能表示关闭用户侧反射，也可能表示拆除整座反射面 | 两个版本分别计算，波束图中仍保留感知反射的版本单独列出 |
| 旧文件中有不同样本数、噪声和抽头方差的实验，部分表仅记录是否有返回 | 按加权 NMSE 分支重新生成输入。主结果保留全部种子，另列共同路径、停止状态与额外求解的影响 |

历史缓存能直接核对的只有图 8–10 固定方案的 15 个均值。其余设置的完整随机数消耗顺序、最终变量、外部工具箱版本和线搜索轨迹没有保存在相应结果里。这里逐项列出可验证的差异，不根据旧图反调参数。

### 如何理解图 2–16 的偏差

图 2 的效用平均绝对偏差为 4.204。只改回旧双面增益并重新优化时，偏差降至 1.583。再将“无 RIS”改为只关闭用户侧链路，偏差为 0.668。图 8 相应为 5.083、1.764 和 1.272。在 b = 2 的图 3，双面与正面公式一致，此时改变“无 RIS”的定义反而使效用偏差从 1.138 增至 1.177。完整的[逐点对照表](interventions.csv)保留所有方案。这些数值说明不同口径会影响可比性，不能反推出未保存的历史版本。

方向性阵列在 30 dBm 下双端可旋转时，只关闭几何初值筛选，效用会从 3.979 变为 2.768。若保持原物理解，只把信道抽头改成先前严格对照使用的单位方差，和速率从 10.025 变为 16.910。各组的效用、和速率、NMSE 都按对应权重从同一物理解计算。对于旧图 14–16 中有 16 处读图值不满足效用恒等式的情况，分别列出原读数和新计算值，不调整权重使其吻合。

### 有效返回与优化停止分别核验

39,000 个主实验终态全部保留，36,851 项在原预算内满足联合目标停止，1,660 项达到步数上限，489 项提前停滞。给所有 2,149 个未过项追加一次有界求解后，新增 1,881 项达标，仍有 268 项未过。原表上的 94.49% 和补测后的 99.31% [分开报告](charts/extension.svg)。小幅变化停止不代表达到了全局最优或一阶驻点。

MATLAB 独立复算了 [61,000 个常规终态](matlab.json)和 [4,849 个补充终态](matlab-extension.json)，包括信号、感知、功率、相位、转角和三类梯度残差。65,849 是核验的终态数，多项实验共享同一组 100 个信道。按每项用 1 与参照值幅度中较大者缩放，物理量最大差距小于 1.82 × 10⁻¹²，梯度残差最大差距小于 5.21 × 10⁻⁹。公开示例包含每个主表设置的第一信道，另有全量重算入口。

### 一个信道上的几何直观

![同一信道下三种阵列姿态对应的感知栅格](charts/pattern.svg)

橙框标出两个期望照亮的采样点。主实验始终在论文的 66 个方向上计算 NMSE。第一种子仅用于展示一个可独立复核的物理解。衡量平均性能请看完整样本曲线。

## What was recovered?

The weighted NMSE branch specifies noise power 0.001 and expected total path powers of 0.01, 0.01 and 0.0001 for the direct, BS–RIS and RIS–user links. It has a 200-channel fixed-pose aperture study. Only its first 100-channel block reproduces all 15 fixed-pose readings across Figs. 8–10. See the [saved statistics](historical.json) and [separate gain-law comparison](charts/archive.svg). The file contains numerical returns without trajectories.

The new experiment regenerates the input stream independently. Earlier initialization snapshots check the path order, angular support, beam subspace, coordinates and two-spot mask on 20 channels. Applying that generator outside the archived aperture study is a reconstruction choice. The older [strict numerical replay](../../strict/validation/rotatable-isac-20261229/README.md) documents distinct unit-variance simulations and difficult arithmetic cases.

## How the solver changes the experiment

1. Apply the visible half-space explicitly, including at exponent zero. Initialize at the actual power and convert angular limits once. Compare the physical removal of the surface with disabling only the reflected user links.
2. Make the quadratic-transform linear coefficient and the majorizing sensing loss consistent with the utility gradient. On the first 50 fixed-scale beam updates at 500 common starting points, the historical coefficients gave 1,011 decreasing steps and the corrected coefficients gave zero. A separate MATLAB solve checks the [four variants](changes.json).
3. Combine feasible geometric starting points, alternating digital beamforming, Riemannian phase search and projected orientation updates. Add a joint improvement with independent step lengths and stopping decisions per channel. [The fixed-scale comparison](frozen.py) preserves the article's update order under an explicit budget.
4. Retain each independent result and optionally reuse compatible designs from the **same** channel. Wider angle limits contain the narrower feasible sets. The optional comparison therefore enforces nondecreasing utility as the limits widen. The main panels show the independent results first.

A finite solution and an objective stop answer different questions. At the directional 30 dBm joint-rotation point, 76 of the 100 runs passed the specified four-change test. All 100 returned usable physical designs and remain in the mean. The [longer continuation](budget.py) checks sensitivity to that budget. No reported value certifies a global optimum.

## Start with two channels

```sh
python -B test_isac_origin.py
python -B revised.py
python -B rescanned.py
python -B experiments.py 42 --seeds 1 10 --exchange example.mat
```

```matlab
sample = native_review();
fresh = verify_states('example.mat');
```

Run these commands in this directory, using a fresh exchange filename. Python uses NumPy and SciPy. MATLAB only needs its base installation. The chapter includes independently generated numerical inputs, aggregate evidence, per-channel scores and one complete example per main setting. The original workspace, toolbox files and publication graphics stay outside the release.
