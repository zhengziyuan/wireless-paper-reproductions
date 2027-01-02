# Rounding control for the 4b loop

**What the label `legacy` means here.** This replay evaluates $z=1+b$ in an affine matrix expression and then tests $z>1$. The recovered source tests $b>0$ before the addition. In finite precision, a positive $b$ smaller than half a unit in the last place at one can vanish in the sum. On the incumbent at draw 0, cycle 46 and draw 973, cycle 27 the directly evaluated minima are $8.792\times10^{-17}$ and $7.201\times10^{-17}$. The direct comparison accepts both. The control below rejects both. See the [separate source-order experiment](../qrcontrast/README.md). The 1.94169 difference below measures sensitivity to the replay's arithmetic and gate together. It cannot be attributed to the source predicate alone.

[Physical setting](../physical_sweep.py) · [Recovered QT and rounding](../qt_recovered.py) · [Paired solver](paired_qt.py) · [All channel scores](paired.csv) · [Diagnostics](statistics.json) · [Independent MATLAB checks](check_rounding.m)

This experiment follows the recovered active quadratic transform (QT), lifted passive semidefinite relaxation (SDR) and Gaussian phase recovery at one physical setting. The two controls change only phase selection. They use the same channels and initialization. A separate comparison uses the updated share and phase designs on those same channels.

![Mean rates, behavior of the strict selector and ordered paired differences](selector.svg)

## What changed on the 1,000 draws?

| Physical design and checkpoint | Mean sum rate (bit/s/Hz) | 95% interval for the mean |
|---|---:|---:|
| Shared initialization | 12.04493 | 11.97738 to 12.11247 |
| Affine $z>1$ control, 20 cycles | 18.11089 | 18.04091 to 18.18088 |
| Domain QT, 20 cycles | 18.14488 | 18.07325 to 18.21651 |
| Affine $z>1$ control, 100 cycles | 20.07700 | 19.94048 to 20.21351 |
| Domain QT, 100 cycles | 22.01869 | 21.90016 to 22.13721 |
| Alternating shares and phases, 20 cycles | 22.05542 | 21.97233 to 22.13851 |
| Alternating shares and phases, up to 100 cycles | 23.26052 | 23.19584 to 23.32520 |
| Joint shares and phases, up to 600 cycles | 23.42091 | 23.35806 to 23.48377 |

The domain selector gained **0.03399** after 20 cycles and **1.94169 bit/s/Hz** after 100. The paired 95% intervals were 0.02460 to 0.04337 and 1.81315 to 2.07023. At 20 cycles the domain branch won 111 pairs and tied 889. At 100 cycles it won 612, tied 388 and lost none. The comparison tolerance is $10^{-7}$ bit/s/Hz. The intervals use Student's t distribution with 999 degrees of freedom and the sample standard deviation of the channel-level differences divided by $\sqrt{1000}$. They quantify sampling variation for this fixed geometry and algorithm. They are pointwise intervals.

A further 501 channels first split after cycle 20. In 100,000 legacy branch cycles, the strict gate rejected the incumbent 41,266 times and all 2,000 challengers failed the strict gate 41,560 times. Those events can coincide. The legacy trajectory retained its phase 41,571 times. The domain trajectory did so 79 times. Neither branch exhibited a phase step decreasing the physical rate by more than $10^{-7}$. The missed phase updates concern this particular floating-point implementation of the gate.

[Draw 973](witness-0973.json) helps distinguish a local test from a full trajectory. The first split occurred on cycle 27. At cycle 100, changing only the legacy selector on its then-current beam raises the score from 17.46687 to 17.53183. The domain branch that continued independently after the split finished **7.65168** above legacy. [Draw 29](witness-0029.json) had the largest same-input legacy surrogate loss, 0.27568 over its trajectory. These two examples were selected by the stated extremes.

The domain branch still trailed the updated alternating design by 1.24183 on average and the joint design by 1.40223. It nevertheless beat them on 226 and 135 channels, respectively. The alternating solver satisfied its stopping tests on 224 of 1,000 draws, with 776 reaching the cap. Joint satisfied its tests on 981, with 19 blocked. QT uses a fixed 100-cycle budget. The two subproblem gaps do not certify stationarity of the full design.

### Numerical checks and cost

The maximum verified active and passive subproblem gaps over both branches were $7.69\times10^{-8}$ and below $10^{-7}$. The worst power mismatch was below $1.28\times10^{-10}$ W and the largest shortfall in protected SINR was below $2.32\times10^{-12}$. One warm active attempt on the domain path required a retry. The alternate passive check ran in 13,476 legacy and 30,588 domain cycles, counting common-prefix cycles on each path. Only 106 and 107 respective cycles used more than one factor column. The candidate count of 2,000 is a search budget. With a rank-one covariance many projected vectors can represent essentially the same physical phase.

Both branches together represent 200,000 cycles. Reuse of identical prefixes reduced execution to **140,880** distinct active and passive solves and **281,760,000** actual Gaussian proposals. All reported post-update means count every paired draw once. The open archive contains six complete example channels with 46 recorded branch-step states. Python's maximum initial rate discrepancy from the independent batched share initialization was $1.03\times10^{-10}$ or less across the full population.

## Extra budget for three completed designs

[Selection table](portfolio.csv) · [Selection statistics](portfolio.json) · [Calculation and scalar replay](portfolio.py) · [Reference user rates](../transferred/users-11.json)

![Matched gain and silence under an additional search budget](portfolio.svg)

The mean with the extra search was **23.61414 bit/s/Hz** (95% interval 23.56143 to 23.66686). QT was selected 84 times, Alternating 354 and Joint 562. On 100 draws two recorded maxima tied exactly. With a $10^{-7}$ tolerance, 117 draws had at least two near-best candidates. No choice within that tolerance changed the aggregate silent count.

| Comparison | Mean gain from selection | 95% paired interval | Comparison silent share | Change in percentage points |
|---|---:|---:|---:|---:|
| Domain QT, 100 cycles | 1.59546 | 1.48390 to 1.70702 | 10.43% | +5.58 |
| Alternating, cap 100 | 0.35363 | 0.31305 to 0.39420 | 21.45% | −5.43 |
| Joint, cap 600 | 0.19323 | 0.16073 to 0.22573 | 13.42% | +2.60 |
| Higher of Alternating and Joint | 0.02716 | 0.01937 to 0.03496 | 16.33% | −0.32 |

The selected designs left 961 of 6,000 user and channel pairs below the silence threshold (16.02%). There was at least one silent user on 869 draws. The higher sum rate came with more silence than using Joint alone. Against the two-way choice, adding QT improved 84 channels, reduced the silent count by 19 and changed the silent share by −0.32 percentage points (95% paired interval −0.50 to −0.14). A service policy requiring every hotspot user to receive a minimum rate would need a different optimization constraint.

This additional comparison selects the highest recorded sum from **Domain QT at 100 cycles**, **Alternating at up to 100 cycles** and **Joint at up to 600 cycles** on each draw. The three alternatives share the same operating point and admission population. The comparison is specific to a transmitter that can evaluate all three designs on its current channel. It requires the active beam and phase pair from a single design. The six user scores move together with the winning total. No independent per-user maxima or rate averaging enter this selection.

The tie priority is QT, then Alternating, then Joint. It applies only to exactly equal recorded maxima. The separate near-tie count includes every candidate within $10^{-7}$ bit/s/Hz of the largest total, including the winner. Lead measures the gap to the runner-up. The two published reference arrays and their user scores are rounded independently to nine decimals. The selection reads the reported sums. Its consistency check allows up to $3.51\times10^{-9}$ for the difference between a rounded sum and six rounded components. It checks that the user means and silent shares agree with the original summaries within the rounding uncertainty.

A user is silent when the user's stored rate is below $10^{-7}$ bit/s/Hz. The silent share divides the number of silent user and channel pairs by 6,000. Its interval is based on 1,000 per-channel fractions, preserving within-channel dependence. A second measure counts channels with at least one silent user. For each baseline the summary gives intervals for changes in total rate, silent share and the probability of any silence. The final row compares against selecting the higher of Alternating and Joint on each draw. It measures the additional value of having the corrected QT endpoint available.

The extra-budget search uses all three complete solver runs. For the 1,000 channels, the QT candidate alone requires 100,000 active updates and passive SDR solves with 200 million Gaussian proposals. Alternating used 96,166 update cycles and 231,630 function evaluations. Joint used 143,371 cycles and 202,916 evaluations. These are different computations. Their counts do not convert directly into a wall-time ratio. The comparison adds two candidate runs relative to any single-method deployment. Reconstructing it from the supplied tables requires only comparisons and checks. It does not rerun the solvers.

## Model and sample

| Input | Value |
|---|---|
| Scenario | 4b, six hotspot users and ten protected receivers, 16 feeds |
| Hotspot placement | 10 m radius around (8000, 0, −5) m, deterministic angular spacing |
| Satellite Rician ratio | 20 dB, linear ratio 100 |
| Surface | 5 by 5 controlled cells, each 200 by 140 elements at 1 cm pitch |
| Cascaded voltage coefficient | 0.28 from 2.8 square metres per cell, wavelength 0.025 m and 400 m nominal ground range |
| Power and threshold | 100 W total, protected SINR at least $10^{0.3}$ per receiver |
| Bandwidth and combined gain (applied once) | 200 MHz, linear gain $10^5$ |
| Noise | One after channel normalization |
| Population | All 1,000 draws, zero-based IDs 0 through 999 |
| Update budget | 100 full active and passive cycles per branch, 2,000 complex Gaussian draws per passive step |

[The physical parameter builder](../transfer.py) supplies the same scenario as [the matched score bank](../transferred/case-11.json). All draws pass the protected-only screen. The reference admission bounds and the recomputed ones are checked independently of optimization. The archived Cartesian feed configuration supplies the layout. The physical controls override the historical power, protection threshold, link factors and hotspot coordinates together. The separate historical branch has a different operating point.

The shared initial phases are those of the channel bank. The initial feasible beam uses equal hotspot shares in the uplink and a downlink conversion. The code checks minimum hotspot SINR 0.001 on entry. Subsequent active solves protect the ten other receivers and can choose to silence a hotspot stream. The initialization problem admits multiple beams. This explicit convention keeps comparisons paired without requiring access to the original solver's internal starting point.

## What changes at the rounding step?

Let $s_u$ be the desired complex field and $d_u$ the normalized noise plus all undesired stream powers. Hold the auxiliary scalar $a_u$ fixed while optimizing one block. The log argument and true rate are

$$
z_u=1+2\,\mathrm{Re}(\overline{a_u}s_u)-|a_u|^2d_u,\qquad
R_u=\log_2(1+|s_u|^2/d_u).
$$

Completing the square gives $1+|s_u|^2/d_u-z_u=d_u|a_u-s_u/d_u|^2$. Therefore $\log_2 z_u$ is a lower bound wherever $z_u>0$. Updating $a_u=s_u/d_u$ at the incumbent makes this bound tight. The code updates the auxiliaries before the active step and again before the surface step.

The active solve and its dual check come from the same log-QT and second-order cone implementation used elsewhere in the release. A passive step optimizes a 26 by 26 positive semidefinite correlation matrix. The search can grow the factor rank. The accepted solution must satisfy a tangent upper bound over the full cone. An alternative lifted solver is available if the first factor search fails. Both subproblems must have checked gaps no larger than $10^{-7}$. This certifies their fixed-auxiliary objectives. The joint nonconvex design retains its iteration budget and a relaxation or projection error.

### Checking the cone at 100 W

For a passive correlation matrix $V$, let $D$ denote the Hermitian gradient of the concave lifted objective $f$. Set $y=\operatorname{Re}\operatorname{diag}(DV)$ and $S=\operatorname{diag}(y)-D$. For every feasible correlation matrix $T$, a dual vector $v$ with $\operatorname{diag}(v)-D\succeq0$ implies

$$
f(T)-f(V)\le\operatorname{tr}(D(T-V))
\le\mathbf1^\top v-\operatorname{tr}(DV).
$$

The original general-purpose certificate adds $10^{-11}(1+\lVert S\rVert_F)$ to each multiplier on top of an observed factor residual. This term alone can exceed $10^{-7}$ in the sum across 26 entries at the physical operating point. A preliminary test encountered reported gaps near $1.09\times10^{-7}$ even after the search tried every factor width. The independent 100 W check keeps the primary solver and the same acceptance threshold. If needed it repeats the existing factor derivatives and line searches with a second shift, checking the same full-space tangent. The feasible line search also prevents unrestricted root probes from evaluating invalid logarithms.

Choose $\delta=\max(0,-\lambda_{\min}(S))+32n\epsilon(1+\lVert S\rVert_F)$ with $n=26$ and machine precision $\epsilon$. Compute a Cholesky factor $L$ of $S+\delta I$ and the residual $r=\lVert S+\delta I-LL^*\rVert_F$. Then $v=y+(\delta+r)\mathbf1$ is a feasible comparison vector because a Hermitian residual's operator norm is bounded by its Frobenius norm. The verifier also checks the smallest eigenvalue of the resulting dual slack explicitly. These are floating-point numerical certificates. Tightening an overly conservative padding term changes no power, angle or SINR constraint.

### Matched Gaussian projections

Each projection considers the incumbent first, followed by all 2,000 normalized complex Gaussian projections. The same base normal stream is keyed by the draw ID and cycle with NumPy seed words 316799, draw ID and one-based cycle. Different states generally have different covariance factors. The common random numbers therefore pair inputs to rounding, while the realized candidate phases can differ after the two trajectories split.

| Selector | Scoring rule | Consequence |
|---|---|---|
| Legacy | Give a score of zero whenever any $z_u\le1$. Otherwise sum the log terms. Apply this to the incumbent as well. | A legitimate negative log term can disqualify an entire vector. If every score is zero, the first vector wins the tie. |
| Domain | Give a score of negative infinity whenever any $z_u\le0$. Otherwise sum the log terms. Keep the incumbent in the comparison. | A feasible incumbent with its tight auxiliary provides a lower bound on the selected score. |

At a silent stream the tight argument equals one. A very weak stream can round to one in finite precision. This is enough to trigger the strict rule. The new selector preserves the incumbent score, and any accepted increase of its surrogate also improves or preserves the physical sum for that step. It need not give a better final local solution on every draw.

On each shared input both choices are computed once. Up to the first different winning index the two branches have identical beams, phases and warm starts. After a split each branch runs independently until it has completed 100 cycles in total. No draw stops after the active half-step or at the first tie. We retain the actual post-projection rate even if the legacy branch falls. We do not replace the final value with a maximum over cycles.

## Files and interpretation

- [Paired scores](paired.csv) give the physical post-update sums at cycles 20 and 100 in bit/s/Hz. The two delta columns subtract the legacy rate from the domain rate on the same draw. The three reference score columns are copied from the physical bank with its original nine-decimal rounding.
- [Legacy](legacy.csv) and [domain](domain.csv) retain all draw IDs. The split column gives the first cycle with different choices, or zero for a fully shared path. Minimum refers to the initial minimum hotspot SINR. Initial is the sum rate before cycle one.
- For each checkpoint, active is the rate after the beam update with the incoming phases. Rate is the post-projection sum. Alternative is a single change of selector at that branch's current state. After a split it cannot stand in for the other branch's trajectory. The six user columns sum to rate. A chosen index of zero denotes the incumbent.
- Rejected counts cycles where the strict rule gives the incumbent zero. Empty counts cycles where none of the 2,000 challengers passes that rule. Valid counts strict challengers. Outside counts challengers with at least one nonpositive log argument. The counts of rejected and empty can overlap. Different counts distinct selector winners at a fixed input. Stayed counts cycles where this branch retains its phase. Dropped counts decreases above $10^{-7}$ from the active half-step.
- Largest loss is the largest domain-minus-legacy surrogate difference on that branch's inputs. Worst drop measures a decrease in actual rate. Fallback counts switches to the second SDP solver. Retry counts unsuccessful active solver attempts. Max rank records factor columns. The gap, power, protection and factor residual fields cover all cycles.
- [Cycle statistics](trajectory.csv) retain mean rates, mean surrogate losses and event counts on the full population. The chart's lower-left panel starts at zero events before the first selection. The upper panel shows only the first 100 cycles for each method. One cycle can have very different computational cost across algorithms.
- Witness files include the common starting beam and both trajectories at steps 1, 20, 100 and the first split when present. They cover preselected draws 0, 17, 499 and 999 and the earliest draw attaining each material extreme in final signed gain, legacy physical drop and largest legacy surrogate loss. The reported extremes must exceed $10^{-7}$. A single draw can meet several criteria.
- The witness beam columns put hotspot receivers first. Channel rows in the shared generator put protected receivers first. The verifier reconciles both orders. Complex values use a final axis for real and imaginary parts. Angles are in radians. Factor times its conjugate transpose reconstructs the passive correlation matrix.

## Reproduction

Use Python with NumPy and SciPy, preferably with a single BLAS thread. Run from this folder in a complete checkout. Keep the adjacent physical case and the repository's strict validation sources in place. The offline checks load compact evidence. The single-draw test invokes the full solver on one channel.

~~~sh
python -B verify_qt.py
python -B draw_qt.py
python -B portfolio.py
python -B paired_qt.py --first 0 --last 1
~~~

To regenerate all numerical curves, choose new output names and allow enough time for all 1,000 matched solves.

~~~sh
python -B paired_qt.py --first 0 --last 1000 --output full.json
python -B rounding_tables.py full.json --folder rebuilt
python -B verify_qt.py --folder rebuilt
python -B draw_qt.py --folder rebuilt --save
python -B portfolio.py --folder rebuilt --save
~~~

Alternatively supply several non-overlapping raw JSON outputs to the table command in increasing draw order. Each interval includes its first draw and excludes the last. Export rejects incomplete, duplicate or misaligned populations. The chart uses the existing physical AO and joint reference bank. It reads no figure pixels. Last-bit changes to an eigenspace basis or an exact boundary comparison can change a winning Gaussian index and the subsequent trajectory. Statistical replication is the appropriate cross-platform target.

[The recorded check outputs](checks.json) include the metric order for each residual vector. A separate MATLAB R2022b check uses the shared geometry and independently recomputes the channels, powers, interference, physical rates, selected lower bounds, certificate residuals and the passive dual slack. It also checks the two CSV checkpoints and all three matched reference arrays on every draw. The check accepts the reference table's numerical rounding. The largest MATLAB checkpoint sum-rate discrepancy was below 1.1e−14 bit/s/Hz. Across all 46 saved branch-step states and both local phase choices, the maximum user or total rate discrepancy was below 1.5e−14. The largest MATLAB residual across all checks was 1.15e−9, from the active stationarity calculation. It does not regenerate NumPy's Gaussian candidates. The three-way selection is checked by separate Python vector and scalar implementations.

~~~matlab
report = check_rounding();
disp(report)
~~~

Python recomputes the physical alternating algorithm's equal-share start across all 1,000 channels in a single batch and matches each initial sum rate and minimum SINR. It also reconstructs the subproblem certificates for the same witnesses. It also checks a scalar example with $x=1-\mathrm{Re}(\phi)$ and terms $1-0.75x$ and $2+3x$. The first is never greater than one. Their product peaks at 2.25, above the incumbent's product of 2. The strict rule keeps the first vector. Domain selection can improve it while excluding the nonpositive arc.

## 中文说明

**额外预算对照**在每个信道上把修正 QT100、交替优化 100 轮上限和联合优化 600 轮上限全部算完，按存档和速率取高，整套保留同一算法的波束、相位与六名用户的速率。严格同分时按以上顺序选择。1,000 个信道分别选中 84、354、562 次，有 100 次存档值完全同分，按 $10^{-7}$ 容差则有 117 次近似同分。均值达到 23.61414 bit/s/Hz。相对三种单独方法的平均增益依次为 1.59546、0.35363、0.19323，配对区间见上表。

只在交替与联合两者中取高时，均值为 23.58698。加入 QT 后额外提高 0.02716，95% 配对区间为 0.01937 至 0.03496。代价是另外执行 100,000 个完整 QT 周期与两亿次高斯投影。复核已存结果只需要核对三套逐信道得分和用户分量。速率低于 $10^{-7}$ 的用户占比由两者择优的 16.33% 变为 16.02%，少了 19 个静默用户与信道组合，但仍高于只采用联合优化的 13.42%。因此不能把和速率提升解释为每个用户的服务均有改善。

这里的 `legacy` 是先合成 $z=1+b$ 再比较 $z>1$ 的重建对照。原代码先判 $b>0$。两者在浮点运算中可能分叉。下列差距含有重建时的舍入效应，不能全部归给原程序。

第 20 轮，平均和速率从 18.11089 提高到 18.14488 bit/s/Hz。到第 100 轮，均值从 20.07700 提高到 22.01869，配对增益为 1.94169，95% 区间为 1.81315 至 2.07023。按 $10^{-7}$ 容差计，1,000 对信道中 612 胜、388 平、0 负。只有 111 对在前 20 轮出现分叉，其余 501 对更晚才发生变化。旧分支有 41,571 次沿用原相位，修正分支仅有 79 次。主要观察到的是有效更新机会减少，两条路径均未发生超过容差的被动步降速。

第 973 号信道在第 27 轮分叉。如果只在旧分支第 100 轮替换一次筛选器，和速率仅从 17.46687 提高到 17.53183。沿修正路径独立更新到第 100 轮，终值比旧路径高 7.65168。该样本是按最终增益选出的极值，全部 1,000 个样本都进入了上面的配对统计。

修正后的 QT 方案平均和速率仍低于份额与相位交替优化的 23.26052 和联合优化的 23.42091，但分别在 226 和 135 个信道上取得更高值。前者有 224 个信道满足停止检验，776 个用尽预算。后者有 981 个满足停止检验，19 个更新受阻。三个算法的计算开销不同，单一固定场景的结果不证明其他布局下存在相同排序。

该对照使用图 4b 的物理参数，六名热点用户分布在半径 10 米的圆上。卫星链路莱斯因子为 20 dB，总功率 100 W，十名受保护接收端的最低信干噪比为 $10^{0.3}$，归一化噪声为 1。所有 1,000 个信道均通过准入。旧规则和修正规则共享信道、初始相位、等份功率对应的下行波束和每轮的复高斯随机输入。初始波束满足热点最低信干噪比 0.001，后续优化允许部分热点流降到零。

每轮先优化发射波束，重新计算二次变换的辅助变量，再求解 26 阶相关矩阵上的松弛问题。主动步和被动步都有独立上界，要求子问题间隙不超过 $10^{-7}$。初次试跑中，原通用证书的固定保护量在某个物理状态上单独就超过了该阈值。这里保留原始求解器，必要时用 Cholesky 分解残差与最小特征值复核完整半正定锥上的上界。备用求解只接受对数定义域内的步长。两项处理均保持了功率、接收门限和相位约束。

每次舍入考察原地方案和 2,000 个高斯候选。重建对照只要有一项 $z_u\le1$，便把整组候选计作零分，包括原地方案。某个用户的流被关闭后，紧下界恰好为 $z_u=1$。非常弱的流也可能因为浮点舍入触及这个边界。若全部零分，程序保留列表中的第一个方案，相位更新便会停滞。修正后允许 $0<z_u\le1$，只排除真正越过对数定义域的候选，并用原地方案的真实变换分数兜底。固定输入下，这样做能保护当前目标。两条路径分叉后的终点仍要逐信道比较。

两条路径各完成 100 个主动和被动更新周期，记录完整第 20、100 轮的物理速率。首次选中不同候选后，各自保留独立状态和热启动。数据中的 alternative 只在本分支的当前位置替换一次筛选规则。跨 100 轮的实际差距应当从 paired.csv 的 delta100 列读取。AO20 和 Alternating 来自另一套份额与相位交替更新算法，分别对应第 20 和 100 轮。Joint 最多执行 600 轮联合更新。三列是同一物理信道上的参照，算法开销和停止条件不同。图的上半部只显示前 100 轮。

运行前面的 Python 与 MATLAB 检查可以核对全部得分和抽检状态。保存了全部信道上的分支计数、物理速率和两处检查点的逐用户数据。完整复数波束、相位与证书只保留了预先选定的样本和若干极值样本，避免发布大量中间矩阵。
