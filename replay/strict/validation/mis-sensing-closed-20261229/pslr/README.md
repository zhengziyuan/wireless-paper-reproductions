# Figure 4 · Placement scores at the original starting phases

[All smoothing levels](summary.json) · [Gradient checks](derivatives.json) · [Python](sidelobes.py) · [MATLAB](start_sidelobes.m) · [Closed-form control](../README.md)

**这里固定每个起点的两层相位，求第三个变量，也就是每个目标应该选哪个位置。** Python 和 MATLAB 分别生成了 6,000 组初始相位，逐一比较 25 个位置。下列结果可以检查位置调度、方向网格和梯度。它们没有经过 RALM 相位优化，不能作为图 4 的最优方向图。

![Placement checks across all original initializations](schedule.svg)

At the last scheduled value, rounding the largest entry in each row gives a nonnegative score at only **287 of 6,000** starts. Choosing the best position for each target gives 6,000. The initial continuous weights give 5,999. The best regularized hard minimum at the initial phases is 0.5730573 at start 1670. All indices are zero-based.

Each implementation checks 18,900,000 smoothed placement scores. The largest difference between the saved profiles is below 1.14 × 10⁻¹³. Central differences on the 70 gradient controls disagree by less than 2.31 × 10⁻⁸. Reusing archived SINR phases gives different hard minima. Starts 851, 3072 and 5455 give 3.361772, 2.835715 and 3.705609 respectively when the best position is selected separately for each target. Those phase vectors have already been updated for SINR. Their scores do not bound what the PSLR algorithm can achieve.

## Experiment

The first layer has 20 × 20 elements. A 16 × 16 second layer has 25 integer offsets. Each of the nine target directions has eight other targets and all admissible clutter directions from a 60 × 60 grid as opponents. The guard removes a clutter point only when **both** differences are within the half-widths of 22.5° azimuth and 10° elevation. The number of opponents ranges from 2,708 to 3,383. No target enters its own denominator.

The response is $S=\beta^2|q|^4$ with $\beta^2=10^{-7.388}$ under the single-PRI convention. Each ratio is $S_\mathrm{target}/(S_\mathrm{opponent}+10^{-12})$. Even the hard minimum retains this regularizer. The [earlier closed-form check](../verification.json) additionally reports an unregularized peak ratio. These conventions matter for very small echoes.

For a set of $m$ ratios with minimum $r$, the smoothed minimum used in the solver satisfies

$$
r-\mu\log m\ \le\ -\mu\log\sum_i\exp(-r_i/\mu)\ \le\ r.
$$

Both implementations subtract $r$ inside the exponential and add it outside the log. Successive halvings let us square the shifted weights, because $\exp(-2x)=\exp(-x)^2$. The original loop starts at 10 and executes while $\mu\ge 0.001$. The last of its fourteen values is $10/8192=0.001220703125$. The [earlier endpoint](../README.md) at exactly 0.001 is a distinct diagnostic. There is no extra optimization stage at that value.

## Placement optimality with fixed phases

Let $G_{ku}$ be the score at target $k$ and position $u$. Each row of $X$ is a probability vector. A weighted average cannot exceed its largest entry, so

$$
\max_X \min_k \sum_u X_{ku}G_{ku} = \min_k \max_u G_{ku}.
$$

One-hot rows attaining their respective maxima reach the upper bound together. The equality uses the model’s independent row constraints. It would need a different proof with a column-capacity constraint. This result holds pointwise in the phases, for every smoothing level as well as the hard minimum.

The initial simplex, its largest-entry rounding and the best placement are all evaluated on the same phases. A negative score can result from the smooth minimum even though each ratio is nonnegative. Counts in the graphic use zero as the threshold. The separate `within_initial_slack` field permits the stated $10^{-6}$ feasibility tolerance at the initial fairness value zero.

## Checks and replay

There are 881 Park–Miller draws per initialization. Python jumps to initialization `i` by modular exponentiation. MATLAB advances the recurrence sequentially. Both preserve the row-major schedule order, both phase vectors and the final RNG state. Files named `py-xxxx.json` or `mt-xxxx.json` contain 200 successive starts. Each row gives the zero-based start, the final RNG state, the three 14-value profiles in the chart’s row order, then the three hard minima.

The [gradient control](gradient.py) checks five complete inputs against the original augmented objective. It uses an independent directional derivative of the field, including both layers, and central differences on the torus and simplex. Both zero and unit multipliers are tested at unit penalty. The four maxima in `summary.json` cover the central-difference error, scaled objective directional error, smoothed score discrepancy and scaled objective discrepancy. The [selected SINR phases](../../mis-sensing-fig3-20261229/selections.json) are a separate cross-check with a different design objective.

From this directory, the published numerical checks need NumPy.

```sh
python -B test_sidelobes.py
python -B plot_schedule.py
```

With the complete repository, `python -B gradient.py` repeats the five full-grid checks against the original implementation. The MATLAB command `start_sidelobes(0,200)` returns the first 200 rows. It uses a zero-based start and an exclusive end.
