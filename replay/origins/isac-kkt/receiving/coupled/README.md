# 单轴试探会漏掉哪些转角收益？ · Coupled-angle checks

[九张图](charts/) · [全部图点](coordinates.csv) · [390 个设置](settings.csv) · [实际更换](selected.csv) · [方法与推导](METHODS.zh.md) · [双语复算指南](RUN.md) · [原主图](../final/README.md)

**两档单轴试探和同侧残差都通过后，我们仍从联合转角里找到了改进。** 从[原有最终控制](../final/)恢复全部 4,535 个普通残差未通过的样本，逐一重算物理方向、线性可行方向、实际联动和局部校正。在不改变可见侧、总归一化位移不超过 $10^{-4}$ 的条件下，1,457 组新控制通过按实际路径计算的同侧残差与两档试探检查，且效用提升超过 $10^{-7}$。收益很小。获益最多的设置 72（图 8，两面板均可转，六阵元线阵）在 100 条信道上平均提高 $9.06145\times10^{-7}$，配对标准误 $1.52334\times10^{-7}$。本页是额外计算预算下的补充试验，原图、原始控制和原判定全部保留。

| 接收设置与信道组合 | 原普通残差未过组 | 按设置选的通过对照 |
|---|---:|---:|
| 重新构造并评分 | 4,535 | 255 |
| 输入通过同侧残差及两档单轴试探 | 4,535 | 255 |
| 带保护线性方向下界达到 $10^{-8}$ | 1,843 | 0 |
| 首轮仅改角度，实得增量大于 $10^{-7}$ | 1,409 | 0 |
| 首轮仅改角度，实得增量大于 $10^{-6}$ | 388 | 0 |
| 主补充表最终采用 | 1,457 | 0 |

4,535 个原例外中，$b=0$ 有 2,683 个，$b=2$ 有 1,852 个。检查中所有例外都有物理路径满足 $|c_i|\le 2\times10^{-6}$。其中 714 个例外的两目标总功率不到 $10^{-10}$，高精度核对仍高于本模型的 $10^{-14}$ 数值下限。

普通检查取波束、相位、机械盒下角度残差最大值。另一个检查允许近可见性边界的法向参与拟合，要求同侧残差及价格松弛量不超过 $10^{-5}$，且原位两档逐轴试探都不能改善超过 $10^{-6}$。对照来自同样的 255 个设置，每个设置按固定循环次序取一个普通检查已通过的信道。它们从 34,465 条普通通过记录中抽取，仅用于诊断，另有 34,210 条未在本试验重测。

## 怎样从角度试探走到可用控制

- [首轮试探](tests/)对每个控制试七个比例、两种角度恢复方式。339 个原例外没有可评分且满足额外安全裕量的角步，仍保留记录。直接提高效用超过 $10^{-7}$ 的 1,409 条中，有 1,380 条随即超出同侧残差门槛。换了角度通常还要重配数字波束、RIS 相位和面内转角。
- [第一次校正](corrections/)保留 1,414 次尝试，其中 1,405 次通过，7 次未找到可接受的下一步，2 次用尽局部预算。每条输入可试至多两次。另有 4 条未过，设置及信道依次为 (24,86)、(72,99)、(78,63)、(78,76)。[第二轮](second/)重新核验三个线性区间，补测前一轮未接受而预测增益仍有意义的输入。共复查 53 条，52 条成为可用改进，含前述四条。
- [同时求解](joint/)从原终点出发，把波束、相位和角域不等式放在同一局部模型中，覆盖全部 1,843 条线性下界过线的记录，其中 50 条复用第二轮已完成的相同计算。候选必须满足真实物理条件、增益和停止规则。与分步结果相比，[仍有进一步方向的 26 条](remaining.csv)全部得到更优解，其中 14 条又提高超过 $10^{-7}$。这里替换的是同一批中的 26 条，不重复计算获益次数。
- [更低门槛的敏感性分析](small/)另列 386 条实得增量介于 $10^{-10}$ 和 $10^{-7}$ 的可行候选。其中 385 条提高超过 $10^{-8}$。保留这批后，4,535 个原例外的带保护**线性模型**上界均小于 $10^{-8}$。按主补充表的 $10^{-7}$ 采用门槛，仍有 386 个模型的下界达到 $10^{-8}$。[低门槛方案](small/settings.csv)使 51 个设置、137 个[图点](small/coordinates.csv)发生变化，本页九张图沿用主补充门槛。

**联动具体带来什么？** [拆开 1,457 个改进的控制](parts/)后，每例至少有两轴实际改变量超过 $10^{-12}$ rad。只代入最终角度、保持原波束和相位，全部 1,457 例的效用提高超过 $10^{-7}$，但只有 71 例通过同侧残差和两档单轴试探。反过来，只换电子控制，没有一例提高超过 $10^{-7}$。将新角度按轴拆开，每次只换一轴，用原同侧和保护带筛选，仅 288 例能找到一个分量单独超过 $10^{-7}$，余下 **1,169 例** 的组合超过阈值而任一有效分量均未超过。另加安全裕量后，288 例降至 182 例，再加终态检查后有 18 例。这里没有遍历所有单轴步长。

普通残差仍有 **34,465 / 39,000** 通过，不能据此声称所有样本都找到了普通光滑驻点。新检查限于所选可见侧和局部预算，无法排除越过边界、更大步或其他起点的改进。几乎贴边的方案可能对姿态误差敏感。上述数值也不保证每个目标均得到服务。

## 主补充图

每个设置都用全部 100 条信道。没有更换的样本差值为零。左图显示新均值，右图显示同一信道前后差的均值和一倍标准误。右侧纵轴单独缩放，不能将小量的放大视作原量级上的大变化。390 个不同设置中有 318 个用在原 706 个图点上。42 个设置、126 个图点发生变动。

| 实验 | 效用 | 和速率 | 归一化图样误差 |
|---|---|---|---|
| 发射功率，$b=0$ | [图 2](charts/paired-02.svg) | [图 4](charts/paired-04.svg) | [图 6](charts/paired-06.svg) |
| 线阵规模，$b=0$ | [图 8](charts/paired-08.svg) | [图 9](charts/paired-09.svg) | [图 10](charts/paired-10.svg) |
| 机械角限，$b=2$ | [图 14](charts/paired-14.svg) | [图 15](charts/paired-15.svg) | [图 16](charts/paired-16.svg) |

![图 2 的附加预算与同信道差值](charts/paired-02.svg)

例如，图 8–10 的设置 72 在 100 个样本里改用了 53 个控制。此处 $\rho=10$，角限均为 $90^\circ$，发射功率 30 dBm。接收同一批控制后，三个指标的变化满足 $\Delta U=\Delta R-10\Delta E$。

| 设置 72 | 原均值 | 补充均值 | 配对均值差 ± 标准误 |
|---|---:|---:|---:|
| 效用 $U$ | 9.397139541 | 9.397140447 | $(9.061\pm1.523)\times10^{-7}$ |
| 和速率 $R$（bit/s/Hz） | 12.559522352 | 12.559522837 | $(4.853\pm1.364)\times10^{-7}$ |
| 图样误差 $E$ | 0.316238281 | 0.316238239 | $(-4.208\pm0.853)\times10^{-8}$ |

效用为 $U=R-\rho E$。1,457 次更换中，486 次速率降低、297 次误差增加，方向统计忽略绝对值不超过 $10^{-10}$ 的差。所有更换都提高效用，其中 400 次提高超过 $10^{-6}$。还复查同信道上放宽角度、放宽功率和交换权重后的必要排序。三组都没有超过 $10^{-7}$ 的逆序。

同一阵元数、同一用户数时，信道编号跨设置配对。例如图 14–16 只在设置 134、161 有变化，分别将基站角限设为 $27^\circ$、$72^\circ$，RIS 角限均为 $90^\circ$。两处改进都来自第 87 号信道，速率和误差同时增加。每个设置只有一个改进，差值均值的标准误等于该均值的绝对值。不能当作两次独立的性能改善证据。

### 只在较低门槛下改变的图点

[低门槛坐标表](small/coordinates.csv)另外覆盖图 11–13 各一个点（均为设置 97，3 个用户，基站可转、RIS 固定）和图 17 的八个点。前者的效用、速率、误差均值变化依次为 $4.21\times10^{-10}$、$8.38\times10^{-11}$ 和 $-3.37\times10^{-11}$。图 17 横坐标是误差均值，纵坐标是速率均值，两个方向都可能改变。下列是变化量，完整坐标及各自配对标准误见数表。

| 图 17 设置 | 权重 $\rho$ | $\Delta E$ | $\Delta R$（bit/s/Hz） |
|---|---:|---:|---:|
| 237 | 2 | $-1.157\times10^{-9}$ | $-2.188\times10^{-9}$ |
| 312 | 70 | $7.410\times10^{-11}$ | $5.451\times10^{-9}$ |
| 324 | 90 | $1.342\times10^{-11}$ | $1.702\times10^{-9}$ |
| 330 | 100 | $-2.913\times10^{-11}$ | $-2.186\times10^{-9}$ |
| 342 | 300 | $-2.879\times10^{-12}$ | $-6.186\times10^{-10}$ |
| 354 | 500 | $-1.168\times10^{-12}$ | $3.980\times10^{-10}$ |
| 360 | 600 | $-3.513\times10^{-12}$ | $-1.795\times10^{-9}$ |
| 384 | 1,000 | $-1.540\times10^{-11}$ | $-1.485\times10^{-8}$ |

设置 324 改了 2 个控制，其余七行各改 1 个。设置 237 固定基站、转动 RIS，其余各行两端均可转。这些小量变化只用于读出采用门槛的影响，不能解释为通信和感知两项都提高。

## 可复查的误差来源

1. 无 RIS 时去除两条未连接的基站桥接方向，保留每个用户两条实际路径及 66 条图样方向。数据来自原始决策及[无 RIS 的物理检查点](../active/README.md)。该处其他额外起点和此前七条补充控制均未作为本次优化起点。
2. [四次近零符号差异](contacts.csv)集中于三个 $b=2$ 终点。在设置 342、信道 91，所选侧的角残差从原表约 27.34 改为约 153.06，仍未通过普通检查，同侧判定保持。双精度场值几乎不变，斜率对接近零的符号敏感。[功率舍入与临界点复判](margins/)未改变本试验 6,633 个控制的线性判定或单轴试探结论。
3. 对[此前七个例子](seven.csv)，分别报告原 E2、恢复可见性保护带后的界及这次重新计算的收益。七例的新旧增益最多相差 $8.64\times10^{-13}$。新解中旧 E2 仍有五个下界超过 $10^{-8}$，补齐可达面及保护带后七个上界都低于 $5.35\times10^{-11}$。
4. 在[全部 4,535 个例外](bounds/summary.json)上做同样的分层。原输入、主补充方案、再加低门槛候选后，按旧 E2 行规则分别有 1,846、409、23 个下界达到 $10^{-8}$。补全可达面后计数不变，恢复保护带则降至 1,843、386、0。末尾 23 个预测只存在于放宽的线性问题，不能当作已经实现的增益。
5. [MATLAB 独立验证](native.json)覆盖 4,790 个输入、4,426 个可评分的首轮最佳角度试探，以及 1,869 条校正、替换和小量候选，共 11,085 条不同阶段记录。在统一的高精度近界标记下，效用最大绝对差 $5.69\times10^{-13}$ 以内，普通与同侧残差最大差 $1.16\times10^{-9}$ 以内。四条[需说明的记录](native-details.csv)均为旧控制。两个二次指数样本有三次余弦符号差异，按高精度标记选侧。两个二值指数样本在 MATLAB 原始精度下临界余弦未过保护线，高精度复判通过，单轴有效试探数仍与 Python 相差四次。两侧程序最终判定一致。

## English summary

We revisited all 4,535 final controls failing the ordinary projected-gradient test and one passing control from each affected setting. The frozen decisions already meet their specified side-residual and coordinate-probe checks. Using active propagation paths only, we found 1,843 original exceptions with a same-side linear lower bound of at least $10^{-8}$. We evaluated finite two-axis steps, reoptimized electronic controls and rotations, and compared those results with a simultaneous constrained Newton step. The worst-case scaled move is bounded by $10^{-4}$. All comparisons use the original channel, power, weight and limits.

The main supplement accepts **1,457** improvements above $10^{-7}$ in weighted utility. Its nine charts show absolute means and small paired differences with one standard error across all 100 draws of each setting. The largest mean utility gain is $9.061\times10^{-7}$ at setting 72. Both changed $b=2$ configurations use the same channel draw, 87. In 1,169 adoptions the complete angular substitution clears the utility threshold, while none of its admissible individual axis substitutions do. Only 71 of the complete angular substitutions pass all stops with the electronics held fixed. These are fixed substitutions, with no new optimization of individual axes.

The separate lower-threshold alternative adds 386 candidates. Its [paired table](small/coordinates.csv) also records small changes at one point each in Figures 11–13 and eight in Figure 17, where both coordinates may move. All 4,535 revisited **guarded** linear models then have upper bounds below $10^{-8}$. That concerns the specified linearization only. Neither the original tests nor the new ones establish ordinary stationarity on a smooth domain or global optimality across visibility changes.

Use `python -B verify.py` or `matlab -batch "short_native()"` here. See the [run guide](RUN.md) for full opt-in reoptimization, native checks, an index of the key fields and input provenance. [Summary](summary.json) includes residual counts, non-adoptions, nested-setting comparisons and separate rate and error changes.
