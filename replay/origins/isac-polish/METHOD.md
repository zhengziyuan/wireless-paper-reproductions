# Transfer and refine on the destination channel

[Study guide](README.md) · [Numerical results](RESULTS.md) · [Primary equations and corrections](../isac/METHOD.md)

## What a feasible transfer changes

Write $s$ for a source setting, $t$ for the requested setting and $j$ for one channel draw. The primary study starts with independently optimized $W,\theta,r$ at each setting. Its [candidate comparison](../isac/records.py) maximizes the destination utility over **existing** feasible designs on draw $j$. We test exactly the 16,210 cases where the selected source differs from the target. The other 22,790 cases keep their own design.

The user count, array shape, gain exponent, visibility convention, reflector presence and channel draw must coincide. The source's entire permitted angle box must lie inside the target's box. Two fixed arrays still have digital beam variables. A fixed RIS retains its 36 controllable phases. The absent-RIS case removes its communication and sensing paths. The additional 60 historical gain settings are excluded.

Let $a=P_t/P_s$. Set $W_0=\sqrt a W_s$, $\theta_0=\theta_s$ and $r_0=r_s$. This preserves the power limit, phase moduli and angle bounds. The thermal noise stays at 0.001. Using wanted and interference powers $S_k,J_k$ at the source gives

$$
R_t=\sum_k\log_2\left(1+\frac{aS_k}{0.001+aJ_k}\right).
$$

The 66 sensing powers scale by $a$. For desired mask $d$ and power vector $p$, the optimal inverse scale is $v=d^Tp/(p^Tp)$. Under rescaling it becomes $v/a$. The error $E=\|vp-d\|^2/\|d\|^2$ therefore stays fixed while the target utility is $U_t=R_t-\rho_t E$. We check $d^Tp>10^{-14}$ **at the destination**. Recalculate all three values directly from the physical arrays before running the next step.

A change of power or sensing weight generally changes the gradient. A wider angle box can release a bound that previously blocked a useful rotation. Even a source which stopped under its original objective may admit substantial ascent. These conditions motivate the new experiment. They do not establish a defect in a physical transfer.

## The extra optimization budget

1. [Rebuild](improve.py) the primary selection and check every source ID. Read the selected complex matrices from full-precision state exchanges. Keep the channel, surface and user ordering fixed. Start each transferred design once. No random perturbation or new pose screening is used.
2. Run the primary [joint solver](../isac/polish.py) on the target utility. Normalize $W$ on its full-power sphere. Parameterize phase by real angles and project the six Euler rotations onto the legal box in radians. The phase and rotation coordinate scales are 6 and 0.18. Begin with empty secant memory and keep up to nine pairs. A poorly aligned direction falls back to projected ascent.
3. Use at most 360 attempted steps with at most 23 line trials each. Require positive predicted ascent, an Armijo coefficient of $10^{-5}$, a legal visibility margin and positive overlap. After ten unsuccessful trials with free rotation, the remaining search may hold orientation fixed. The released records count these restrictions.
4. After at least eight steps, four consecutive successful or stationary updates with $(U_{k+1}-U_k)/(1+|U_k|)<10^{-6}$ satisfy the objective criterion. Three consecutive failed searches trigger a separate stall. A miss at the step limit is counted as a cap. The final step count and the total number of unsuccessful searches are both retained.
5. Recompute the physical endpoint and compare its score with that of the actual inherited state. A material decrease beyond $10^{-8}$ fails the trial. If rounding produces any smaller reported objective, restore the initial arrays. The primary overlap safeguard also remains active. Endpoints must be finite and feasible regardless of stop status.

The extra pass starts **only** on changed designs. The 100-channel paired mean gain includes zeros on all unchanged designs. It is the expected benefit of that rule on these channel samples. Alternatives with different numbers of transferred starts consume different total work. A comparison conditional on transfer alone answers a different question.

## What the residuals measure

The primary [implementation](../isac/model.py) uses real Euclidean gradients on complex variables. With $g_W$ the physical gradient, $P_t=\|W\|_F^2$ and $\lambda=\max(0,\mathrm{Re}\langle W,g_W\rangle/P_t)$, the beam diagnostic is $\sqrt{P_t}\|g_W-\lambda W\|_F$. The phase diagnostic is the RMS derivative over the 36 phase angles. The rotation diagnostic is the norm of the feasible projected gradient in radians, with outward components removed at active bounds. Disabled variables contribute zero.

The three scales differ. The largest component and the number of trials that pass three simultaneous diagnostic cutoffs are descriptive. A small change in utility can occur with a large derivative, especially near a visibility boundary or after restricting rotation. The $b=0$ front-facing mask has jumps. These checks certify neither global optimality nor smooth stationarity across a jump.

## A separate comparison after the extra pass

A narrow angle box can improve more than a wide one when searched separately. A sequence of independent finite searches can also reverse the expected rate and error ordering as the weight changes. We retain every such result. [Rescan](rescan.py) tests whether the extra solutions offer better feasible candidates elsewhere. It does no additional gradient work.

For each destination take the best primary candidate and compare the new designs on the same channel from **every** compatible source, including the destination itself. The original primary set is represented by its checked maximum. A winning new design keeps its source identity. Only the 2 × 2, two-user family sweeps transmit power, so [new user powers](signals/) are needed there. Score changes at equal power directly from stored rate and NMSE. Apply the same overlap test and update only for a strictly higher utility. The new comparison ends here. There is no second round of optimization on newly transferred designs. To quantify the resulting limitation, [rebuild the physical fields](rescan_fields.py) for every new solution used at a different destination. The [MATLAB check](review_rescan.m) independently rescales those beams and evaluates all three residuals. A stop at the source cannot be claimed at a new destination.

A common candidate set gives two useful checks.

- At a fixed weight, extending the angle box preserves every earlier design. Increasing power lifts the wanted and interfering powers together while keeping thermal noise fixed. Utility should be nondecreasing on nested limits, including when both power and angle limits increase.
- At two weights $\rho_1<\rho_2$ with otherwise identical settings, let $(R_1,E_1)$ and $(R_2,E_2)$ be the selected rate and error pairs. The two maximization inequalities imply $(\rho_2-\rho_1)(E_1-E_2)\ge0$ and $R_1-R_2\ge\rho_1(E_1-E_2)\ge0$. Both rate and NMSE should be nonincreasing in the weight.

These are finite-candidate properties. They are checked per channel with tolerance $10^{-8}$. Pair counts overlap. The paired standard errors in the data tables come from the 100 channel differences at each fixed configuration. Repeating a configuration in another plot does not add data.

## 中文方法摘要

把同一个信道下找到的可行方案放到新的功率、转角上限或权重下，得分可能高于目标设置独立运行的得分。波束按功率比的平方根整体缩放，相位和机械姿态直接沿用。该操作保持归一化方向图误差，通信端的热噪声保持不变。目标函数权重、功率或可转范围改变后，沿用解通常仍有改进空间。

本次对 16,210 个真实替换逐一追加相同规则的联合搜索。每次最多 360 步，独立计算线搜索和停止条件，保留前后的效用、和速率、方向图误差和三类残差。若舍入后得分更低就恢复接收时的完整物理解。上限、连续失败和目标变化停止分开统计，全部信道保留。比较平均收益时，其余 22,790 项贡献零。各方案替换次数不同，额外开销也不同。

逐个再优化可以改善每一项，却仍可能使不同约束下的结果发生交叉。第二次候选比较把新得到的解也放回相容范围内一起计分，不再做额外迭代。它检验扩大可行域时效用应保持不降，以及权重增大时和速率和 NMSE 都应保持不升。原有主图、追加求解和第二次候选比较分别保留。候选集合的单调性可以独立检查，不能用来证明达到了全局最优。
