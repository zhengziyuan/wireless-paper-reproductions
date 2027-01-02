# 逐人中断约束下，固定方向能给热点多少功率？

[策略与信道](../RELIABILITY.md) · [108 个整帧结果](frames.csv) · [数值汇总](summary.json) · [独立计数复查](native.json) · [English](#english)

## 三类数字必须分开

- **原求根点** 使用 [逐人](../reliability/) 和 [整帧](../frame-risk/) 目录中的原始成功时隙。旧程序对风险等式容许带符号的数值残差。逐人验收检查最大个人风险 $<0.10$，整帧验收检查边际概率之和 $<0.10$。
- **目标域 goal** 给每名受保护用户规定上限 $\epsilon_i=0.0999$。整帧策略把同一预算平分，给每人 $\epsilon_i=0.0999/K$。这里的 $K=16-U$ 是整帧不同受保护用户数，与当前时隙人数无关。保守点逐人满足预分配上限。
- **灵敏度对照 limit** 把上述预算从 $0.0999$ 移至 $0.10$，仍给每人同样的份额。两点相差 $0.01$ 个百分点。在整帧对照中，$F_i<0.10/K$ 足以保证 $\sum_i F_i<0.10$。只限制总和时允许风险份额不等，下面的同类上界不能套用到那个更大的可行集。

$F_i$ 是用户在分配给它的时隙中，瞬时 SINR 低于 $10^{0.3}$ 的模型概率。所有策略均沿用 [图 10](../INSTANT.md) 的 100 W 功率、每个受保护终端独立的 Rician 信道、相同 RIS 相位、相同原始波束方向、相同槽长与分组。对 RIS 只服务热点这一假设，保护侧的高斯二次型计算见[概率公式](../RELIABILITY.md)。一帧内每名受保护用户只出现一次，因此固定波束下，至少一次掉线的模型概率为 $1-\prod_i(1-F_i)$。并集上界 $\min(1,\sum_i F_i)$ 不需要独立性。

逐人和整帧两种策略的分组可能不同。表中的同策略比较始终冻结分组。既不跨策略借用功率，也不根据衰落样本选取方向、功率或时隙。

## 数值结论

同一组 18 个几何与卫星莱斯因子配置，每组采用直达、两阶段和交替三种方法。两种策略分别有 54 个结果。新计算逐一保留全部 498 个入选时隙与 1,350 条保护链路，分别求四个新功率向量。旧点仅用于起步和对照。

| 结果 | 逐人限额 | 整帧等份限额 |
|---|---:|---:|
| 时隙数，按方法分别计数 | 180 | 318 |
| 保护链路数 | 675 | 675 |
| 最大逐槽热点功率区间宽度，W | $2.36\times10^{-7}$ 以内 | $3.06\times10^{-6}$ 以内 |
| 最大整帧热点和速率区间宽度，bit/s/Hz | $1.78\times10^{-7}$ 以内 | $1.54\times10^{-7}$ 以内 |
| 调回目标域保守点相对原求根点的最大均值损失，bit/s/Hz | $8.86\times10^{-8}$ 以内 | $8.37\times10^{-8}$ 以内 |
| 从 9.99% 放宽到 10% 时两保守点的均值增量范围，bit/s/Hz | 0.0000782 至 0.0346992 | 0.0000652 至 0.0020274 |

区间宽度取两个预分配方案的较大值。末行按同样的 1,000 次信道逐次相减后取均值，显示值经过四舍五入。图中的误差棒是配对差的均值两侧各 1.96 个标准误，按整次信道计算。它们提供逐点抽样误差参考，未作多重比较修正。相同配置在多种方法中复用，同一批信道还跨相容的配置复用，不能把 108 个结果当作 108 次独立试验。

![相同波束方向下，个人预算或整帧等份预算从 9.99% 放宽至 10% 的速率变化](sensitivity.svg)

**例一，修正数值余量的成本。** [case 13 的整帧 AO](frames.csv#L79) 使用 20 dB、一个热点和十五名受保护用户。整帧平分 0.0999，每人上限为 0.00666。两个等长时隙的 [热点功率下端](goal-slots.csv#L438-L439) 分别为 54.2711402391 和 64.6036602415 W。下端各用户风险之和约 0.09989999625，按独立关系计算的整帧失效概率约为 0.09537442275。原求根点的和速率为 13.38842162954 bit/s/Hz。目标域区间向外显示为 $[13.3884216202,13.3884216389]$。保守调整的均值损失约为 $9.32\times10^{-9}$ bit/s/Hz。

**例二，放宽真正的设计条件。** [10 dB、两个热点、逐人 AO](frames.csv#L46) 对两个预分配最优样本均值的差给出 $[0.03469899,0.03469935]$ bit/s/Hz 的数值区间。两保守点的配对均值差约 0.03469917，标准误约 0.00002926。严格区分上限与求根目标有实际意义，即使本次消去求根残差本身的代价很小。

## 旧表的计数为何不同

以下均用同一批旧功率，不阐释为新的失效频率。逐人按最大边际中断概率比较，整帧按边际概率的和比较。后者也不等于逐人检查所有 $0.0999/K$ 约束。

| 风险严格大于 0.0999 的计数方式 | 逐人，共 54 | 整帧，共 54 |
|---|---:|---:|
| [原网络表](../network.csv) 的 11 位有效数字 | 51 | 36 |
| 原解文件记录的双精度概率 | 54 | 54 |
| 同一组功率的 Python 复算 | 54 | 54 |
| MATLAB 独立泊松计数法 | 54 | 44 |
| 三种未截短读数均高于 0.0999 加诊断带 | 48 | 25 |

[逐项核对表](resolution.csv)记录了显示、原始概率、积分法与计数法四列。原表按 [11 位有效数字](../corrected_rows.py#L25-L33) 写入。以[场景 8 的整帧直达法](resolution.csv#L53)为例，积分给出 0.099900000000013311，计数给出 0.099899999999986999，表中显示 0.0999。浮点误差与积分误差均可能影响这种最后几位的符号。诊断带按每条链路 $2\times10^{-11}$ 取值，检查总和时乘 $K$。它用于显示微小差值的敏感性，没有严格舍入保证。旧策略在所有读数下均满足 10% 验收。这里没有依据微小残差判定旧方案物理失效。

## 逐槽的双向比较

固定一个时隙，记 $\mathcal A$ 为受保护用户集合。对 $i\in\mathcal A$，$v_i$ 是单位范数波束。热点矩阵 $V_H$ 包含全部热点列并满足 $\|V_H\|_F^2=1$。给定功率 $p_i$ 和 $h$，发射列是 $\sqrt{p_i}v_i$ 和 $\sqrt h V_H$。保护端接收行为 $g_i$，噪声归一化为 1。令 $a_{ij}=|g_i v_j|^2$，$b_i=\|g_i V_H\|^2$。于是

$$
\begin{aligned}
s_i(p,h)&=\frac{p_i a_{ii}}{1+\sum_{j\ne i}p_j a_{ij}+h b_i},\\
F_i(p,h)&=\Pr\{s_i(p,h)<10^{0.3}\}.
\end{aligned}
$$

同一时隙中希望最大化 $h$，要求 $\sum_i p_i+h\le P=100$ W，$F_i\le\epsilon_i$。原试验还要求把上式信道增益替换为各自的均值后得到的 SINR 至少为 $10^{0.3}$。下端检查这项条件。上端证明即便去掉它也成立。

### 下端

找到 $(p^-,h^-)$，检验**每一个** $F_i(p^-,h^-)<\epsilon_i$，总功率小于 $P$，均值约束也通过。它给出可行功率及对应速率。若要求用满预算，所有发射功率可同乘同一个大于 1 的因子至总和为 $P$。噪声不变，各 SINR 不降低。表格仍列保守点。

### 上端

选择正向量 $(p^+,h^+)$，让其总功率至少为 $P$，且**每一个** $F_i(p^+,h^+)>\epsilon_i$。只检验最差一人超标不够。上端用于排除其他设计，本身不作可达值。

假设某个满足约束的 $(p,h)$ 有 $h\ge h^+$。由总功率有 $\sum_i p_i\le\sum_i p_i^+$。令 $\alpha=\min_i p_i/p_i^+\le1$，下标 $j$ 达到该值。于是 $h\ge\alpha h^+$ 且所有 $p_i\ge\alpha p_i^+$。对用户 $j$，有用信号按 $\alpha$ 缩放，包含噪声的干扰至少按 $\alpha$ 缩放。因此

$$
s_j(p,h)\le s_j(p^+,h^+),\qquad
F_j(p,h)\ge F_j(p^+,h^+)>\epsilon_j.
$$

$\alpha=0$ 时用户 $j$ 的有用信号为零，结论相同。矛盾说明所有可行分配均有 $h<h^+$。这一步无需假定概率密度在门限附近严格为正，也无需假定求根点唯一。严格和非严格的风险约束都得到同一个数值夹逼，使用上确界可避免断言严格约束的一侧存在最大值。

### 速率上界与差值

对任意可行 $0<h<h^+$，若 $\min_i p_i/p_i^+\le h/h^+$，以上比较仍会推出至少一个用户违约。因此

$$
\frac{p_i}{h}>\frac{p_i^+}{h^+}\quad (i\in\mathcal A).
$$

把某一热点接收端的有效信道写作 $g$，把 $V_H$ 的第 $u$ 列写作 $w_u$。将分子和分母同除以 $h$，

$$
s_u^H(p,h)=
\frac{|g w_u|^2}
{1/h+\sum_{v\ne u}|g w_v|^2+
 \sum_{i\in\mathcal A}(p_i/h)|g v_i|^2}.
$$

逐项比较可知 $s_u^H(p,h)\le s_u^H(p^+,h^+)$。$h=0$ 时结论直接成立。对 $\log_2(1+s)$ 求和、按时长平均、在任意同一组衰落上取均值都保序。各槽功率预算单独生效，所以每槽取下端可组成一整帧可行设计，每槽的上端也能同时用于整帧和速率的上界。记两种预分配的端点均值为 $L_g,U_g$ 和 $L_t,U_t$，在这组固定样本上必有

$$
L_t-U_g\le R_t^\star-R_g^\star\le U_t-L_g.
$$

上述比较对每次信道逐点成立，因而也适用于能取期望的随机信道。表里的端点数值是 1,000 次配对试验的均值。夹逼宽度表示固定样本的优化误差，不能用来替代估计总体均值所需的抽样误差。

## 如何构造和核查端点

[求解程序](risk_power.py)从每个已入选时隙的原功率出发。下端用 $\sigma=-1$，上端用 $\sigma=+1$。通过消去热点功率，求解

$$
\begin{aligned}
h&=P+\sigma\,(2\times10^{-10}\ {\rm W})-\sum_i p_i,\\
F_i(p,h)&=\epsilon_i+\sigma\,(2.5\times10^{-10}).
\end{aligned}
$$

这里把功率超出预算的端点仅用于上界。采用[积分雅可比](../tail_design.py#L27-L67)。若原雅可比为 $J$，消元后第 $i$ 列是 $J_{:i}-J_{:h}$。最多执行 8 步牛顿更新，残差最大绝对值低于 $2\times10^{-12}$ 才进入复核。目标域最多用 1 步，灵敏度对照最多用 2 步。若越出正功率单纯形、两侧条件不成立、求解未过或独立核查失败，程序会停止并报错，不删样本。

- [Python 逐链路复核](../coverage_probability.py#L46-L88)从实际复波束计算非中心高斯二次型的特征函数，再作反演。逐人要求有向风险余量大于 $2\times10^{-10}$，逐槽重新检测实际发射功率在预算的哪一侧。积分截尾的解析界小于 $10^{-12}$，两阶求积值最大差低于 $2.92\times10^{-13}$。
- [MATLAB 复核](check_risk.m)重新读入几何坐标、方向和相位，按 [泊松计数递推](../count_cdf.m)核查原点及每组的四个新点，共 6,750 个概率。泊松截尾界最大 $4.76\times10^{-46}$ 以内。与 Python 的最大概率差约 $1.33\times10^{-12}$。MATLAB 分别确认低端和高端所有用户的风险余量均大于 $2.48\times10^{-10}$。直接从波束得到的最小预算侧余量大于 $1.99\times10^{-10}$ W。可行端最小均值功率比大于 2.3739。复算样本均值、配对差及其标准误的最大绝对差小于 $9\times10^{-15}$ bit/s/Hz。
- 上述比较定理针对精确不等式。截尾控制只覆盖公式中省去的尾项，未对特征分解、求积、系数递推或浮点舍入作区间运算。独立算法给出有明确余量的数值证据。若要求机器证明，需要另外验证每个端点的风险、功率和均值约束。这里不声称对任意波束、其他风险拆分、可变分组或未知信道分布成立。

## 复算

从本目录运行。依赖 Python、NumPy 与 SciPy。使用单线程 BLAS 可减少数值路径差异。无需调用上级目录的求解器重新选取时隙。这里复算的是给定已有方向和时隙后的功率问题，需要同一仓库中的 [信道数据](../instant-inputs.json)、[分组](../frame-plan.json)、[时隙波束](../frames/)、[同时服务波束](../common-fields/field-18.json)、[逐人](../reliability/)与[整帧](../frame-risk/)结果。

~~~sh
python -B risk_power.py --scene 12
python -B risk_power.py --all --out fresh
python -B risk_power.py --check
python -B risk_report.py
~~~

第一条只算 case 13 的六种组合。第二条在新目录中生成五张主表和汇总。第三条从固定的上游输入全量重算，再逐格核对本目录的主表和汇总。它也会测试仅一人超标、风险压线、功率侧别错误或非有限值的上端会被拒绝。数值库差异可能使非常接近零的旧残差符号或迭代步数改变，比较失败时请保留新表，检查逐链路风险差与端点余量。第四条用本目录已发布的主表、计数核查记录和原网络表核查图及显示精度表。给第四条追加 `--out graphics` 可写到新目录。比较脚本和报告不参与功率优化。

在本目录用基础 MATLAB R2022b 运行。两条命令任选其一。若要查 Python 自行重算的全部表，先按上面的第二条命令生成新目录。

~~~matlab
report = check_risk();
report = check_risk(fullfile(pwd,'fresh'));
~~~

### 表格字段

- [goal-links.csv](goal-links.csv) 和 [limit-links.csv](limit-links.csv) 各 1,350 行。`P_*`、`F_*` 和 `moment_*` 依次为保护链路发射功率、中断概率和均值功率比。`old`、`lo`、`hi` 依次表示原功率、保守可行点和上端排除证人。后两者按热点功率排序，不能把每列保护功率也解释为相应方向的界。
- [goal-slots.csv](goal-slots.csv) 和 [limit-slots.csv](limit-slots.csv) 各 498 行。`H_*` 为热点总功率，单位 W。`lo_max` 是下端最大个人风险，`hi_min` 是上端最小个人风险。`scene`、`slot`、`trial`、`source`、`user` 均从 0 起算。`trial`、`source` 对应原解文件里的候选时隙与波束来源。
- [frames.csv](frames.csv) 每个场景、方法和风险设计一行。`*_H` 是各时隙热点功率的等时平均，`*_rate` 是整帧热点和速率均值，单位 bit/s/Hz。`*_max`、`*_sum`、`*_any` 依次为最大个人风险、未截断边际概率之和、按独立模型计算的整帧风险。`*_test` 为当前策略的验收读数。`old_links_over` 逐人比较计算值与预分配上限，`old_over_goal` 比较汇总读数与 0.0999。两者均用积分结果，不作显示舍入。`gain_lb`、`gain_ub` 是上文给出的同样本增量区间。`limit_minus_goal_se` 以逐帧配对差的样本标准差除以 $\sqrt{1000}$。
- [native.json](native.json) 中旧点的计数结果按主表的场景、策略、方法顺序给出两列，第一列是验收读数，第二列是逐人的最大风险。`users` 按不同场景、策略与方法重复计数。

## English

**Scope.** These are additional power allocations for 18 scenarios, three beam methods and two original schedules per method. Each schedule, passive phase vector, protected direction and relative hotspot beam matrix stays fixed. The code reads the published upstream schedules and directions. It computes new powers for all 498 selected slots. No archived result is replaced. With 1,350 scheduled links, the independent check evaluates 6,750 probabilities across the original points and four new vectors per slot.

**Risk definitions.** Each protected terminal is scheduled once. Its outage probability is conditional on that slot and refers to an instantaneous +3 dB threshold. The original individual policy accepts a maximum below 10%. The frame policy accepts a sum below 10%. The new goal caps each marginal at $0.0999$ or $0.0999/K$, where $K$ counts protected users across the whole frame. The sensitivity test substitutes $0.10$ with the same division rule. The equal shares suffice for the frame constraint even without independence. A free allocation of risk across users is outside the upper bound. For the specified independent terminal rows, the exact model probability of at least one miss is $1-\prod_i(1-F_i)$.

**Why two endpoints suffice.** Write $p_i$ for protected powers and $h$ for total hotspot power. All lower-end marginal outages fall below their caps, the mean-power constraints pass, and transmission uses slightly less than 100 W. At the upper witness total power is slightly above 100 W and *every* protected user exceeds its own cap. If a feasible allocation achieved $h\ge h^+$, some protected-power ratio $\alpha=\min_i p_i/p_i^+$ would be at most one. At its minimizing user the desired power scales by $\alpha$ and interference plus noise scales by at least $\alpha$. That user's outage could only increase, a contradiction. For $0<h<h^+$ the same argument rules out any $\alpha\le h/h^+$. Thus every protected-to-hotspot power ratio exceeds the corresponding witness ratio. Dividing each hotspot SINR by its common power scale gives a pointwise upper bound on the SINR and the rate, including within-hotspot interference. The upper witness is never offered as a feasible design.

**Numerical evidence.** A warm Newton step or two solves the displaced equations. Each risk shift is $2.5\times10^{-10}$, with a budget shift of $2\times10^{-10}$ W in the same direction. Characteristic-function inversion and an independent Poisson recursion in MATLAB agree within $1.33\times10^{-12}$ on single-link probabilities. Each rechecked endpoint has a risk margin greater than $2.48\times10^{-10}$ per link. The probability tail bounds do not cover all floating-point or quadrature errors. The mathematical comparison is exact conditional on the signs. The reported endpoints are numerical evidence.

**Impact.** Across all policies, enforcing the original 9.99% allocation at the conservative endpoint costs less than $8.86\times10^{-8}$ bit/s/Hz of sample mean rate versus the original root. Allowing 10% with the same allocation rule increases the two feasible means by between roughly 0.000065 and 0.034700 bit/s/Hz. The largest per-slot hotspot power bracket is below $3.06\times10^{-6}$ W. The largest frame-average sum-rate bracket on the 1,000 common draws is below $1.78\times10^{-7}$ bit/s/Hz. These brackets describe optimization error on the given draws. The plot shows approximate pointwise sampling uncertainty from paired differences. The original 11-significant-digit table, full stored probabilities and independent count computation can classify tiny signed residuals differently. See [the reconciliation](resolution.csv). All original policies still pass the 10% acceptance rule.

**Reproduction.** Run the commands in the preceding section from this folder. Python with NumPy and SciPy suffices to recompute all five main CSVs, the summary and the paired checks. The 108 rows of [frames.csv](frames.csv) use the same slot weights and draws under both budgets. The two link tables retain every power and the two slot tables retain the corresponding hotspot powers. Columns with suffixes or tags old, lo and hi refer to the previous root, feasible endpoint and exclusion witness respectively. The risk report uses the stored MATLAB summary for its rounding check. To independently repeat all count probabilities, physical beam powers and rate checks, call [check_risk](check_risk.m) in base MATLAB. Its optional argument is a directory containing a freshly generated complete set of tables.
