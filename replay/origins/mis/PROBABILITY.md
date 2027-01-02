# Figure 10 control with continuous scheduling

[Communication model](LINK_MODEL.md) · [Parsed settings](source-facts.json) · [Solver](relaxed.py) · [Batch evidence](probability/) · [Audit](probability_results.py) · [MATLAB](check_probability.m)

## What is being compared?

Both phase layers and the schedule are variables in this control. Each user may select one translation of the shared moving surface. Several users may select the same translation. Nothing in the objective imposes a distinct-position rule, capacity limit, travel penalty or time ordering. For fixed phases this makes the optimal discrete schedule particularly simple.

Let $G_{ks}$ denote the raw received power of user $k$ at translation $s$. For a row of nonnegative probabilities $X_{k:}$ with unit sum, define $p_k=\sum_s X_{ks}G_{ks}$. Compare three quantities on each terminal pair of phase arrays.

| Choice | Power for this user |
|---|---|
| Continuous | $p_k$ |
| Rounded | $G_{ks}$ at the largest probability in that row |
| Exact | $\max_s G_{ks}$ |

Take the minimum across the eight users. The exact schedule attains at least the relaxed minimum because each weighted mean is bounded above by its largest term. It also dominates largest-probability rounding. Rounding can move a user to a weaker translation. A simple illustration is a row with probabilities 0.51 and 0.49 and powers 0 and 4. The continuous power is 1.96. Largest-probability rounding gives 0, and the exact choice gives 4. This example illustrates the rule independently of the experiment.

The **retained** score is a fourth, separate measurement. It permits the exact assignment from the initial phases or any accepted outer-stage phases. It can improve on the exact terminal assignment by changing the phases. This comparison tests the cost of forgetting a better physical state during smoothing. Only the three terminal scores isolate scheduling on fixed phases.

## Parameter checks

The [communication branch numbered 2](source-facts.json) uses 100 total cells, wavelength 0.025 m, half-wavelength spacing, uniform incidence and angle progression along columns for the azimuth cosine. The eight azimuths span −60° to 60° at a common polar angle of 45°. The field model and numerical orientation are specified in [LINK_MODEL.md](LINK_MODEL.md).

| First layer | Sliding layer | Legal translations |
|---|---|---:|
| 9 × 10 | 5 × 2 | 45 |
| 8 × 10 | 5 × 4 | 28 |
| 7 × 10 | 5 × 6 | 15 |
| 6 × 10 | 5 × 8 | 6 |
| 5 × 10 | 5 × 10 | 1 |

With full overlap a user has only one choice. All three terminal scores must agree. The effective phase is the elementwise product of the two layers. The separate reduced solver uses its corresponding single stationary aperture for that case.

The archived driver requests 200 starts per geometry, at most 40 outer stages, 100 inner iterations per stage and gradient tolerance $10^{-6}$. Its initial temperature of 10 halves to a floor of $10^{-6}$. The other communication scripts use different initial temperatures and sometimes different geometries. This control follows the 100-cell branch. The raw objective uses squared field magnitude. The historical arrays labeled SNR store those unscaled gains. All exported SNR comparisons multiply by 0.01 and retain **linear** units. Temperatures, the gradient tolerance and the derivative diagnostics stay in the raw optimization units.

The historical driver seeds its generator with 8. Complete initial arrays and toolbox trajectories for those 1,000 starts were unavailable. Here each zero-based index $j$ has an independent reproducible NumPy generator initialized with the sequence $[356881,h,j]$, where $h$ is the first-layer row count. Angles are uniform on $[-\pi,\pi)$ and each probability row is formed by normalizing independent unit exponentials. The sample size and continuation parameters are preserved. There is no claim to reconstruct every historical draw.

### Recover geometry from the loop bounds

The 200-start branch preallocated five mean and five maximum entries. Its write index was $28-h$. When $h$ decreases from 9 to 5, these writes land at positions 19 through 23 in one-based indexing. MATLAB grows the vector and leaves the first 18 positions at zero. The five computed powers still exist. A reader taking only the first five entries would retrieve placeholders.

The new summary records the physical height directly and writes **plot_slot** $=10-h$ alongside **legacy_slot** $=28-h$. A different 300-start branch uses the same geometry and users, initial temperatures from 2048 down to 1088, and slots 2 through 6. These files have different storage conventions. The indexing issue can be identified in the 200-start source. Which export fed the printed plot remains unknown.

The original loop also halved the temperature before printing its failure message. A rejection above the floor could therefore display the **next** temperature. The per-start table records the attempted rejection temperature separately from those of the accepted state and the retained physical design.

## Numerical method

The archived smooth cost minimizes $\mu\log\sum_k\exp(-p_k/\mu)$. Large positive $p_k/\mu$ can make every term zero. The log then ceases to be finite and the normalized user weights divide by zero. The archived outer acceptance check excludes NaN but can accept a negative infinite minimized cost if an inner solver returns one. The reconstruction maximizes the negative cost and centers every exponent at $m=\min_k p_k$.

$$
f_\mu=m-\mu\log\sum_k \exp((m-p_k)/\mu),\quad
a_k=\frac{\exp((m-p_k)/\mu)}{\sum_\ell\exp((m-p_\ell)/\mu)}.
$$

At least one exponential equals one. The gap from the true relaxed minimum is between zero and $\mu\log 8$. Underflow flags are counterfactual evaluations of the uncentered expression at reconstructed stage endpoints. They cannot identify a failure time for the historical run.

Lift each row to a radius-two sphere using $X_{ks}=y_{ks}^2/4$. On the simplex interior this recovers its Fisher metric. Either sign is valid in the lifted coordinates. The projected scheduling derivative is $\tfrac12 y_{ks}a_k(G_{ks}-p_k)$. For a phase angle, each affected cell with complex field contribution $c$ supplies $-2a_kX_{ks}\operatorname{Im}(\overline{F_{ks}}c)$. At an overlap this contributes to both layers. The code sums every placement sharing a cell. With only one translation, the scheduling tangent space has dimension zero.

The optimizer uses transported Polak–Ribière directions with a nonnegative coefficient and resets to the gradient when ascent or norm checks fail. Each trial adds phase angles and restores the radius of each lifted vector. Up to 40 step lengths are tested per line, with a sufficient-increase coefficient of $10^{-4}$. These line-search details specify the new implementation. The archived driver delegates them to a separate toolbox.

The outer rule compares smoothed values across temperatures and accepts only a strictly higher score. Lowering temperature can increase that score even with no phase or scheduling step. The records retain the first rejected attempt, the last accepted state and the physical incumbent separately. In the physical retention log, stage zero denotes the initial candidate, with the initial temperature and no inner exit. The retained witness uses its own winning stage and temperature. It is never assigned the last accepted state's temperature by default.

## Reading the evidence

- Raw score files use the interval from **first** inclusive through **last** exclusive. Start IDs begin at zero. Translation indices increase across columns first, then across rows.
- **stop** is the first rejected outer attempt. Zero means the full outer allocation was accepted. **last_stage**, **mu** and **last_exit** identify the last accepted iterate. **stage**, **retained_mu** and **retained_exit** identify the best physical iterate. An exit of −1 marks the initial point.
- **exit_trace** records each inner call. G means the gradient criterion was met, I means the iteration limit was reached without satisfying it, and L means a line search failed. Their numeric codes are 0, 1 and 2. The traces of accepted step counts, evaluations, gradient norms, exact powers and smoothed powers include the final rejected attempt if present.
- Stage summaries describe the active population at each attempt, including attempts later rejected. The count of accepted points with a lower temperature and no inner step appears separately. The retained peak includes only the initial and accepted physical candidates.
- Each batch stores the phases, lifted schedule, individual powers, soft weights and two discrete choices for the rounded, terminal exact and retained winners. The same seed can win several columns. These witnesses are selected examples. The full per-start table includes every start.

[The compact summary](probability.csv) also shows the separately optimized reduced design and the size of its screening budget. That solver has different initialization, shortlist and refinement rules. Its score cannot isolate the impact of changing only the schedule.


## Why separate smoothing from movement?

The selected temperature affects the objective even at identical phases and probabilities. For stages after the first, let $u_{j-1}$ be the accepted input, $v_j$ the attempted output and $f_\mu$ the centered smooth minimum. The difference from the preceding accepted score splits into

$$
\underbrace{f_{\mu_j}(u_{j-1})-f_{\mu_{j-1}}(u_{j-1})}_{\text{change of temperature}}
+
\underbrace{f_{\mu_j}(v_j)-f_{\mu_j}(u_{j-1})}_{\text{within-stage update}} .
$$

The derivative of the soft minimum with respect to temperature is minus the entropy of the user weights. Thus the first term is in $[0,(\mu_{j-1}-\mu_j)\log 8]$. The line search requires the second term to be nonnegative, up to reevaluation roundoff. The audit checks both facts. The summary columns **annealing_gain** and **within_stage_gain** sum the corresponding terms from the second attempted stage onward, average over all 200 starts and apply the 0.01 display multiplier. These are changes in the smoothed criterion. Physical performance is read from the three assignment scores.

The [per-start table](probability-by-start.csv) uses **final_gradient** from the solver's last accepted inner call and **rechecked_gradient** from a single-state reevaluation. Different summation orders can produce slightly different values at low temperature. The stage-specific **retained_gradient** is empty for an initial-state winner. The terminal gradient is a diagnostic for the smoothed product problem. A low temperature emphasizes users with nearly equal minimum powers. Very small function increments need not imply a small gradient there. The iteration cap, the gradient criterion and failed line searches have separate counts. The historical script's outer comparison alone cannot certify stationarity.

## Reproducibility checks

The implementation checks centered directional derivatives at three temperatures on four reserved starts, separately for both phase layers, the lifted schedules and joint changes. Complete overlap has no schedule direction. A second expression differentiates the full placement matrices directly, avoiding the factored shift gradients. At very small temperatures a tiny discrepancy in raw power can perturb the relative user weights. The check therefore verifies the individual powers, reconstructs the weights at the recorded powers and then compares the derivative at those weights.

From this directory one small solve and the full archive checks are

~~~sh
python -B relaxed.py --rows 9 --first 0 --last 4 --save fresh-four.json
python -B probability_results.py --records-only
python -B probability_results.py
~~~

The reduced design comparison in the last command also needs the fixed and split communication results. The records-only check regenerates all keyed initial states, uses explicit placement matrices to verify their physical powers and checks every stage log and witness without the comparison bank. Use a new output filename when saving a rerun. The MATLAB command below works with the released probability batches. It independently reconstructs the aperture coordinates, the overlap maps, the powers and the projected gradients at the selected states. It checks the continuation and exit traces on all starts.

~~~matlab
audit = check_probability();
disp(audit)
~~~

The tables also separate start count from iteration count. **exact_first10_best**, **exact_first50_best** and **exact_first100_best** evaluate nested prefixes of the same ordered starts. **exact_stage10_mean** and **exact_stage25_mean** average the physical assignment at fixed stage budgets. If a run stopped early, its last accepted state is carried forward. Stage 25 first reaches the temperature floor. Later stages keep that temperature fixed. The reported change beyond the floor therefore isolates the effect of extra solver calls without further annealing. The variation across starts measures optimization variability on a fixed geometry.

The MATLAB state count is three witnesses per batch. The archive stores stage statistics on every start and complete complex arrays for the witnesses. To reproduce the numerical paths, reuse the original batch boundaries and single-threaded linear algebra. Each start's random draw is keyed by its geometry and index. A change of matrix size inside a BLAS call can still perturb a near tie.

## Results of the 1,000-start control

| First-layer rows | Starts | Best rounded and best exact linear SNR | Exact wins at fixed terminal phases | Largest paired gain | Inner iteration limit | Inner line-search failure |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | 200 | 15.4573723 | 31 | 0.2356661 | 7,943 | 43 |
| 8 | 200 | 15.3248198 | 15 | 0.1019516 | 7,980 | 20 |
| 7 | 200 | 13.6942100 | 2 | 0.1160199 | 7,992 | 8 |
| 6 | 200 | 11.0445181 | 0 | < 0.00000001 | 8,000 | 0 |
| 5 | 200 | 4.1706944 | 0 | 0 | 7,215 | 439 |

A win means a gain above $10^{-8}$ in linear SNR on the same start. The best value over 200 starts is unchanged at the precision shown for all five geometries. Exact selection still recovers up to 0.2356661 on individual designs. Earlier accepted phases improve no terminal exact score above this threshold. An earlier retained stage alone does not imply a material benefit.

The uncentered expression would have lost all exponential terms on every start. Its first such stage was 4 for the first three geometries, 4 or 5 for six rows, and 6 for five rows. Of 39,640 inner calls, 39,130 reached the iteration budget and 510 stopped on a failed line search. None satisfied the gradient tolerance. Twenty-nine starts stopped after an outer rejection, one for nine rows and 28 for five rows. These numbers describe the new, centered implementation and its diagnostic evaluation of the old expression. They cannot certify historical convergence or prove optimality of either layer.

For nine rows use [0, 4) and [4, 200) as separate batches. Each other height uses [0, 200). Eighteen state entries across these six batches include repeated winners.

## 中文解读

图 10 的这组试验固定八名用户和总单元数，对每种拆分运行 200 个起点。上表第三列是最弱用户线性信噪比在 200 次中的最好值。第四、五列按同一起点、同一对最终相位比较选位规则。用户可以共享位置，所以对每名用户直接选择功率最大的平移位置，就能精确求解固定相位下的离散选位。48 个起点的最弱用户信噪比提升超过 $10^{-8}$，最大提升约 0.236。各组的最好值在表列精度内均未改变。若日后加入移动次序、互斥或行程限制，需要重新求解选位问题。

旧版 200 起点分支把五组数据写在第 19 至 23 项。复核时按几何尺寸取值，避免读入前 18 个占位零。未经平移的指数和在本次所有起点上都会下溢到零。改用减去最小功率再求指数的写法后，目标值与权重保持有限。39,640 次内层求解均未满足原始尺度下的梯度阈值，因此只把结果作为固定预算内可实现的设计。保留结果各自的温度、阶段和停止原因，防止把降温收益算作物理性能提升。

复核可先运行上面的 records-only 命令和 MATLAB 检查，再结合独立求解的几何拆分结果查看汇总表。新旧起点、优化器细节有差异，不能据此推断当时绘图采用的文件或当时发生数值问题的具体时刻。
