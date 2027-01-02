# Additional work on the non-grazing ISAC stops

[中文结果](#中文结果) · [推导](METHOD.md) · [All pairs](pairs.csv) · [Summary](summary.json) · [MATLAB](native.json) · [Local baseline](../README.md)

We test whether further optimization after a numerical stop can still improve the physical design. Each comparison begins at one of the 39,000 **local** endpoints, before the first joint selection on each channel. The physical model, power, receiver channels, pattern samples, weight and angle limits stay fixed. The additional computation is reported separately. The [first joint selection](../coordinates.csv) and its [selected-state audit](../selected/README.md) retain their common search budget. The [receiving-setting study](../receiving/README.md) subsequently includes these additional candidates.

## Which endpoints?

The [local reports](../results/) use the maximum of three residuals. The digital block removes the allowable outward radial component at full power. The unit-modulus phase block uses the root mean square of its angle gradient. The mechanical block removes outward components on the active box faces and uses the Euclidean norm. Each block must be at most 1e-5. The minimum absolute direction cosine includes all rays at every modeled aperture.

| Original physical check | Minimum cosine magnitude above 1e-7 | At or below 1e-7 |
|---|---:|---:|
| Passed numerically | 34,393 | 44 |
| Did not pass | **245** | 4,318 |

The [scope check](gather.py) joins both flags per endpoint. Subtracting all 4,362 grazing cases from the 4,563 misses would undercount by 44. A small numerical residual on a visibility boundary does not certify smooth stationarity. We leave all 4,362 grazing cases out and retain every one of the remaining misses. Their original exits were 209 no-progress returns and 36 step caps. Only one included case has exponent zero. Its gain jumps when the visibility sign changes, so all derivatives are local to the current sign pattern.

Group assignment uses only the old endpoint. The overlap is the sum of physical pattern powers at the two desired directions. The floor group has overlap above 1e-14 but at most 2e-14. Of the rest, the near group has minimum absolute cosine at most 2e-6 and the ordinary group lies farther away. These cutoffs separate numerical difficulties. They leave the sensing requirements unchanged.

## Results on the 245 local endpoints

| Initial group | Passed after extra work | Utility gain above 1e-7 | Original control kept |
|---|---:|---:|---:|
| Ordinary | 69 / 69 | 1 | 0 |
| Near visibility | 0 / 11 | 11 | 0 |
| Near overlap floor | 8 / 165 | 59 | 44 |
| **Total** | **77 / 245** | **71** | **44** |

Only **nine** pairs both passed the residual test and gained more than 1e-7 in utility. Of the 168 remaining misses, 167 still had overlap below 1e-10. In 162 misses the auxiliary upper bound on the *linearized* gain was at most 1e-8. That finding helps explain the stalls, without turning them into passes. The six remaining cases were (72, 67), (97, 54), (150, 36), (151, 36), (152, 36), and (159, 36).

![Paired maximum residuals, logarithmic axes](progress.svg)

The maximum absolute change in utility was 13.50074. The conditional mean change was +0.14753, while the median was only 1.07e-14. The design weights differ. These figures describe the marked cases only. Different settings reuse some of the same draws.

There were 130 replacements close enough to trigger a high-precision comparison. Of these, 59 had negative raw binary64 differences, the lowest being −5.40e-12. Each still showed a positive difference under normalized high-precision evaluation. They are recorded as tiny refinements only. No raw utility dropped by more than 1e-9.

A sensing caveat persists. At least one desired direction had zero transmitted power on 165 starting states and 175 returned states. The orientation and beam assignment both matter. The minimum positive total-power clearance above 1e-14 was only 1.90e-24 before the search and 1.27e-23 after it under normalized 34-digit evaluation. Meeting the numerical guard alone offers no assurance of useful illumination.

The additional calculations comprised 2,436 correction models, 127,375 batched evaluations, 249,582 scalar checks of the overlap level, and 882 additional trust-region runs, including one straight continuation. Those runs accepted 35,150 steps out of 406,827 trials. In 89 trials, small terminal angle changes increased the minimum cosine magnitude above 1e-7 while preserving every ray sign.

### What the extra computation changed

- **ID 96, draw 58.** With a 2 × 4 transmitter, three users, both rotations, exponent 2, 30 dBm and weight 10, a change of starting attitude increased the local rate from 12.81394 to 16.64087 bit/s/Hz and reduced NMSE from 1 to 0.032619. Utility increased from 2.81394 to 16.31468. The final residual was 2.28e-7. The two target powers rose from approximately 1e-14 and zero to 77.58 and 78.84.
- **ID 98, draw 82.** Without a reflecting surface, the target overlap increased from roughly 1e-14 to 0.07470. Utility rose from 3.45333 to 6.64556 and the residual fell to 1.50e-7. NMSE remained 0.999993. Passing a gradient test says little about sensing quality.
- **ID 309, draw 79.** The residual fell from 1.0101e-5 to 4.29e-11. The raw difference was about −6.4e-13. After a 34-digit reconstruction and normalization, the utility change was +3.34e-15. This is numerical refinement only.
- **ID 72, draw 67.** The only exponent-zero case moved from 12.19767 to 15.31263 in utility. The final minimum absolute cosine was 4.00e-7. The residual remained 0.159. There is a gain on the evaluated side of the visibility boundary, with no claim about continuity across it.
- **ID 151, draw 52.** Utility rose from 0.59555 to 0.98373. The residual was still 1.451, although the auxiliary linear bound fell to 8.12e-10 or less. This is precisely where the open overlap guard changes the interpretation of a local stationarity test.

## Why the extra steps can help

With nonzero pattern vector $p$ and binary target $d$, put $A=d^Tp$, $B=p^Tp$ and $D=d^Td=2$. Eliminating the scalar fit gives $E=1-A^2/(BD)$, and $U=R-\rho E$. The overlap guard is $A>10^{-14}$. If $B$ stays away from zero, the derivative of the sensing contribution to $U$ is $O(A^{3/2})$ as $A$ decreases, because $A$ is a sum of squared voltages and $\|\nabla A\|=O(\sqrt A)$ on a smooth branch. A large rate gradient can favor turning farther away from both targets. See the [derivation](METHOD.md). This observation motivates checking actual target power or adding [explicit service constraints](../service/README.md).

1. [Correct the local equation](direction.py). On the power sphere remove the radial beam component and the blocked box coordinates. Apply a truncated inverse on the negative part of the scaled Hessian. This avoids requiring an objective gain larger than a fixed absolute cutoff for a useful residual correction. Test finite trust and gradient steps as appropriate.
2. [Allow a power-level step](overlap.py). When the starting overlap is very small and the fitted reaction is positive, also form the projected Lagrangian Hessian $H_U+\lambda H_A$. Search tangentially and restore a positive overlap by a scalar angle correction. Test the unmodified physical fields for every trial.
3. [Try a different orientation](extend.py). For overlap below 1e-10 or exponent zero, compare deterministic angle proposals using existing and reinitialized beams. Among initial views with overlap at least 1e-4, keep up to five alternatives separated in angle by at least 0.32 radians. Each goes through up to 72 accepted steps of the original coupled trust-region solver. A case with overlap at least 1e-10 that used its previous budget and still misses after correction gets up to 105 additional steps from the corrected state. Each individual local correction has a limit of 38 models. The initial ranking favors visible directions. The optimization itself keeps the original objective. If a restart ends near grazing, try to move its angles by at most 0.001 radians in total while retaining every visibility sign. This uses two-dimensional half-planes for each aperture and checks all actual direction cosines. A sign within 1e-14 of zero is left unresolved.
4. [Check close calls](precision.py). A very small change in utility may be lost in binary64. Among endpoints within 1e-9 of the leading utility, try the smaller residual first. A separate 34-digit evaluation must find positive growth for any replacement within 1e-9 of the incumbent. This uses normalized controls and takes the input channel coefficients as given. It supplies additional numerical evidence without interval guarantees.

### How to read the auxiliary bound

Write $g=\nabla U$, $h=\nabla A$. Use coordinates $W/\sqrt P$, unit phase angles and Euler increments. Matrix $Q$ is identity except for weight 36 on the phase block. Columns of $V$ are the outward power and active angle normals. For $V^Ts\le0$, $A+h^Ts\ge F_0=10^{-14}$ and $\|s\|_Q\le r_0=10^{-4}$, any nonnegative $\lambda,\nu$ give

$$
g^Ts\le r_0\|Q^{-1/2}(g+\lambda h-V\nu)\|_2+\lambda(A-F_0).
$$

The paired table gives the fitted multiplier, residual norm and slack. Its linear bound takes the smaller of this estimate and the bound with $\lambda=0$. This concerns **linearized** feasibility only. The physical overlap has nonzero curvature in general. In particular, positive reaction at a strictly positive distance from the open floor does not certify a stationary point of the original problem. Every pass count uses the ordinary three-block test.

## Does a local gain improve a published point?

The 39,000 local results are only inputs to the [first joint comparison](../selection.csv). A local utility gain can disappear if a stronger design already won on that channel.

[This separate test](challenge.py) offers each changed control at every compatible destination. The rectangular shape, user count, directivity exponent, illumination model, presence of a reflecting surface and draw number must agree. The destination angle box must contain the original box. At each receiving power the complex beam is scaled by the square root of the power ratio. The phase and attitude are unchanged. The test reconstructs the field, desired and interfering powers, noise, NMSE and residuals for the receiving configuration. It also checks the guards after scaling. The incumbent comes from the **first joint selection**, irrespective of which source won there.

A supplementary control can replace that incumbent in this test only when its utility is higher by **more than 1e-7**. Among eligible controls within 1e-9 of the highest utility, prefer the smallest extra source ID. This is one finite comparison, without iterated transfers. The new candidates receive no extra optimization at this stage. The receiving residual is measured afresh. A legal replacement can still miss the stopping test. A non-grazing source may have replaced an incumbent near a visibility boundary. Its predecessor's local stopping flag is never used to infer stationarity after transfer.

- [Offers](offers.csv) counts eligible destinations tested per changed source. Repeated wins by one source across destinations are separate comparisons on the same draw.
- [Exchanges](exchanges.csv) lists only the receiving pairs for which the extra candidate wins. `old_source` names a local result in the main study. `extra_id` identifies an **after** state in this extension. In both cases the seed is unchanged. The unprefixed physical fields describe the supplementary result in the receiving problem.
- [Figure comparison](figure_comparison.csv) retains all 706 coordinates, including unchanged points. The paired standard error uses the sample standard deviation of the 100 changes divided by 10. The horizontal variable is NMSE in Figure 17 and is fixed in every other panel. Panels reuse some settings. Do not sum their counts as independent designs.
- [Independent comparison](contrast_check.py) separately recomputes each offered source from the complex controls. It rescales the signal and interference algebraically, keeps the noise fixed, checks the highest scores and reconstructs the changes and their standard errors. [MATLAB](check_extension.m) additionally rebuilds every chosen alternative at the destination and checks its physical residuals.

### Effect relative to the first joint selection

Among 13,099 source-to-destination tests from the 201 changed endpoints, 419 failed an overlap or profile check and 367 exceeded the incumbent utility by more than 1e-7. Several offers can address the same channel and setting. After selection, 27 source designs supplied **79 replacements across 67 settings**. Of the 79, 27 used their own destination setting. The remaining 52 were transfers. The original winner was near grazing in 28 cases. All 79 replacements were on numerically clear branches. Only eight passed the original receiving-domain residual test. Seventy had total target power below 1e-10 and 73 had a zero at one target.

In the [panel summary](challenge.json), 146 of 706 coordinates include at least one replacement. The plotted value itself can remain unchanged. For instance, the five affected coordinates in Figure 7 have zero change in reported mean NMSE. The following rows show some of the largest changes within each panel. Each is a paired mean over 100 channels.

| Figure and setting | Main mean | Alternative mean | Paired change ± SE |
|---|---:|---:|---:|
| 8, ID 72, utility | 9.36569 | 9.39684 | +0.03115 ± 0.03115 |
| 11, ID 96, utility | 10.33809 | 10.49096 | +0.15287 ± 0.13588 |
| 12, ID 98, rate | 13.28676 | 13.33705 | +0.05030 ± 0.03566 |
| 13, ID 96, NMSE | 0.41461 | 0.39627 | −0.01834 ± 0.01293 |
| 14, ID 158, utility | 0.19639 | 0.21800 | +0.02161 ± 0.02161 |
| 17, ID 174, rate | 11.33500 | 11.33752 | +0.00253 ± 0.00253 |

For ID 96, three of the 100 draws changed and two replacements passed the derivative check. The result on draw 58 accounts for most of the utility change. Individual draws can have a large effect on these comparisons. Keep the common-budget figures for comparisons across methods, and use this table for the effect of extra work at the particular missed stops.

## Physical checks

The Python check rebuilds the channel, the gradients of utility and target power, and the power-sphere Hessian products against centered differences in one deterministic tangent direction per endpoint. The largest normalized gradient discrepancy was 1.46e-11 or less. The corresponding Hessian-vector discrepancies were at most 3.94e-8 for utility and 4.13e-8 for total target power. This test verifies directional derivatives without excluding an untested curvature direction.

[MATLAB R2022b](native.json) independently rebuilt all 490 paired states and 79 alternative receiver states. It confirmed 77 passes among the 245 final local endpoints and eight among the alternatives. On the 490 states, the largest utility discrepancy scaled by max(1, absolute reference) was 1.20e-12 or less. The maximum residual discrepancy on this scale was 1.22e-8. On the alternatives the smallest utility gain was 1.49e-7. All were above the 1e-7 screening threshold.

For six of the 490 initial and final checks, the reported unsigned overlap error alone did not establish a positive clearance. An additional MATLAB calculation using the two target bearings directly gave positive clearances on every state, with a minimum of 1.72e-24 on the paired states. The largest absolute discrepancy for either target divided by total target power was 1.54e-9 or less. Such small margins warrant keeping the separate near-floor label.

## Reproduce

Use Python 3.12, NumPy and SciPy as in the [main run guide](../../../RUN.md). Run from this directory with the BLAS and OpenMP thread counts set to one. The high-precision comparison uses only the Python standard library. All files are relative to this checkout.

```sh
python -B review.py
python -B contrast_check.py
python -B scatter.py --out my-progress.svg
```

The first command checks the local scope and all saved states, the block residuals, gradient and curvature identities, the numerical decisions in close calls, paired statistics and the chart. The second command independently checks the candidate comparisons and all 706 chart coordinates. The third redraws the residual chart in a new file. To **solve** the complete extension again from its supplied physical input states, use a new directory.

```sh
python -B extend.py --out fresh-extension
python -B review.py --folder fresh-extension --write
```

In MATLAB R2022b, run `check_extension()` for the archive or `check_extension('fresh-extension')` for the new computation. MATLAB independently rebuilds the geometry and the derivatives in [verify_states.m](../../isac/verify_states.m) from the original real draws. One job per endpoint makes each relative residual difference an upper bound on its possible deviation from the Python result. Both before and after are checked against the same 1e-5 test.

For a **new baseline**, follow [the full reconstruction](../regeneration/README.md) through `rolling.py` with `--mat` and `regeneration.rebuild`. From this extension directory, assuming the new coupled run went to `../new-bank`, use

```sh
python -B gather.py --bank ../new-bank --out held
python -B extend.py --input held --source ../new-bank --out my-extension
python -B review.py --folder my-extension --source ../new-bank --selection ../fresh-joint --write
```

This recomputes the scope from the new run. If only the new local records are available, omit `--selection ../fresh-joint` to obtain just the paired study. Floating-point and optimizer differences may move examples across a threshold or change the chosen candidate. Fresh values should be compared using their own `(id, seed)` pairs. Existing folders and output files are not overwritten.

The [before and after packets](states/) contain the full real and imaginary parts of each complex beam and phase vector and six angles in radians. Each row identifies a zero-based setting and a one-based draw. Digital entries are in row-major order. After packets also include the correction path, finite restart scores and exits, the selected alternative, and the work counters. `pairs.csv` uses linear overlap and NMSE, rate in bit/s/Hz, and utility at the original weight. Changes mean final minus initial. The binary64 utility difference and a close comparison after renormalization are separate columns.

### Additional columns

- `target_1` and `target_2` are the beam powers in the two nonzero [pattern samples](../../isac/channels.py), at azimuth/elevation (36°, 27°) and (144°, 9°). These values use the same 34-digit projection to ideal phase magnitude and beam power. Their lesser value is `target_min`. Their sum is `decimal_overlap`. Subtracting the numerical floor gives `decimal_clearance`. These are directional transmit powers in the simulation, without any target return path or receiver noise. A positive sum places no lower bound on the weaker direction.
- `before_` and `after_` indicate the two paired states. `ordinary` and `fitted` are the two norms in the linearized diagnostic. The unmodified three-block maximum is `residual`. Stopping after an interior move, exhausting a local model cap, or failing to find a better step leaves an unresolved state unless the physical residual passes. A retained incumbent keeps its old stop label.
- `models` counts correction models. `trials` counts batched candidate evaluations in corrections and orientation screens. `screened` counts those failing a numerical guard. `level_checks` counts separate scalar evaluations along an angle normal. `restarts` includes any straight continuation. `trust_steps` counts accepted steps and `trust_trials` all trials within the baseline solver. `interior_moves` counts successful clearances of the numerical grazing band, including unselected alternatives. These are different units of work.
- MATLAB independently evaluates each initial and final state from public real draws. In `native.json`, `max_errors` uses the scale max(1, absolute reference). `ambiguous_overlap` counts cases where the unsigned error alone cannot establish the sign of the clearance. The independent two-direction MATLAB calculation reports its own minimum clearance and failures. `max_target_error` scales each error by the sum of both powers. The physical controls for discarded trials are regenerated by the search, while the saved inputs and outputs suffice for paired verification.

## 中文结果

**这里从每个设置自己的联合优化终点继续。** 390 个设置、每个设置 100 条信道，共有 4,563 个原残差未通过。按条目取交集得 4,318 个同时接近掠射，另有 44 个掠射点的数值残差通过。全部掠射点均不进入本实验。真正要复算的光滑未过项是 245 个，含 209 个“无进展”和 36 个用尽步数的点。信道、权重、硬件、功率和角度范围在每次局部比较中保持原样。

| 按原终点互斥分组 | 数量 | 追加后通过原残差 | 仍未通过 |
|---|---:|---:|---:|
| 两个目标方向功率之和大于 1e−14 且不超过 2e−14 | 165 | 8 | 157 |
| 排除上组后，最小余弦绝对值不超过 2e−6 | 11 | 0 | 11 |
| 其余 | 69 | 69 | 0 |
| 合计 | 245 | 77 | 168 |

剩余 168 项中，167 项的两方向合计功率仍小于 1e−10。另一个是指数 0 的设置 72、第 67 条信道。它重新选角后效用从 12.19767 上升至 15.31263，末端离可见性切换面很近，残差仍为 0.159。跨过该面时模型可能跳变，不能把一侧的导数推广到另一侧。

[推导与可靠性说明](METHOD.md)解释了如何在功率球面和角度盒里修正步长，如何处理重叠门限、可见性切换和浮点近似并列。仅当三个物理残差均不超过 1e−5 时计作通过。附加的线性化上界不参与通过判定。即使原始残差很小，实际感知表现仍需单独检查。例如设置 98、第 82 条信道的效用提高 3.19223，末端残差只有 1.50e−7，方向图 NMSE 却仍高达 0.999993。

[逐项表](pairs.csv)记录两次完整物理重算、两个目标方向的发射功率、误差及退出原因。设置编号从 0 开始，信道编号从 1 开始。前后状态保留在 [states](states/) 中。表中的效用、速率与 NMSE 增量是“新减旧”。浮点尾差与归一控制量下的高精度近似增量分别保留。只有超过 1e−7 的效用增量计作实质提升。重复出现的信道来自多个不同设置，上面的次数不能视作独立同分布的样本数。

追加计算共使 71 个局部结果达到实质增益，其中只有 9 个同时满足原物理残差。44 个保留原方案。59 个浮点原始差值略为负值，最小约为 −5.40e−12，以全功率和单位模重新归一、按 34 位十进制精度计算后均为微小正值。未通过的 168 项中有 162 项的线性化增益上界不超过 1e−8。功率较小的目标方向为零的次数从 165 增至 175，也说明效用和检测可用性必须分开报告。

**与首次联合选择的区别。** 本页对照取首次联合选择的同信道可行解。我们再将 201 个变动终点按原兼容规则送到可用设置，重算功率、速率、误差与接收设置的梯度。13,099 次比较中 419 次未满足数值门限，其余有 367 次超过首次联合选择的效用 1e−7 以上。不同候选可能竞争同一个设置和信道。在距最高分 1e−9 内按来源编号较小者优先，最终有 67 个设置中的 79 个状态得到更高效用，其中 8 个过接收设置的联合残差。28 个被取代的终点接近掠射。新增候选均在数值保护带之外，70 个目标总功率小于 1e−10，73 个有一个目标方向完全为零。首次联合选择保留统一预算，[分图对照表](figure_comparison.csv)单独记录额外计算的影响。这批额外候选随后参加[接收档比较](../receiving/README.md)。

例如图 11 设置 96 是发射阵列两行四列、三个用户、两面可转。100 条信道中有 3 条可替换，其中 2 条满足严格残差。第 58 条的和速率由 12.81394 增至 16.64087 bit/s/Hz，方向图 NMSE 由 1 降至 0.032619，两个目标方向的发射功率分别为 77.5774 和 78.8442。全组平均效用增加 0.15287，配对标准误 0.13588。图 13 对应的平均 NMSE 下降 0.01834。上述变化受到少数样本影响，不能据此断定总体规律。图 17 的横轴为 NMSE，纵轴为和速率。

**复核。** 在本目录执行 `python -B review.py` 同时查验初始范围、前后物理状态、梯度和曲率方向差分、候选比较与 706 个图点。执行 `python -B contrast_check.py` 可仅用独立的信号和干扰缩放路径复查换方案的比较。MATLAB 在本目录执行 `check_extension()` 重算。完整重新优化命令见上文 [Reproduce](#reproduce)。

MATLAB R2022b 对 490 个成对状态和 79 个替换候选逐个重建，确认通过数分别为 77 和 8。前后状态中的 6 项仅靠无符号误差不能判明重叠门限余量的正负。另按两个目标的具体方位和仰角重算，余量均为正，最小约为 1.72e−24。这只是双精度重算所得的观测值，不宜把如此小的余量解释成硬件安全裕度。
