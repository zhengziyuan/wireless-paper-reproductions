# Continuous restart experiment

[English](README.md) · [中文](GUIDE.zh.md) · [Full-grid equations and precision](../fullgrid/METHOD.md)

## Fixed model

The physical model, folded directions, power normalization and statistical criteria are identical to those of the complete grid searches in Figures 19 and 20. Use the first 50 [recovered simulated layouts](../inputs/geometry.json). The transmitter has $N=4$ or $6$ antennas and serves $N-1$ users. Total transmit power is 1 W and the Rician factor is 100 in linear units. Array coordinates are in wavelengths. Both setups require Euclidean separation of at least 0.5. Bounds are $[-1.6,1.6]^2$ for four antennas and $[-1.6,1.6]\times[-1.6,2.4]$ for six.

The statistical objective is a proxy for the achieved rate. In particular, the ZF score need not match the absolute rate level. The [line-of-sight limit](../fullgrid/METHOD.md) illustrates the difference. All placement decisions use statistical information only. The design code never needs the fast-channel files.

## Candidate generation

1. The two lattice starts have pitches 0.5 and 1.6, with row and column order inherited from [channels.py](../channels.py). Optimize in the centered box, then translate by 0.4 in the second coordinate for six antennas. Retain the better terminal by the statistical objective, keeping the compact lattice first on an exact tie. [The previous two-start run](../grids.py) supplies a check on this result during scoring.
2. For independent proposals, seed NumPy PCG64 with `[241005912, 1919, N, g]` for zero-based layout $g$. Generate 4,096 arrays of $N$ independent uniform positions in the box. Retain the first 256 meeting the spacing constraint. An insufficient bank is an error. Store the length of the shortest prefix containing 256 valid arrays. Both beam rules receive the same bank. The blind control uses its first four arrays. The screened control uses the leading one or four by the statistical criterion.
3. The $4\times4$ coarse grid includes the boundary. Directly evaluate every unordered set. All 1,820 four-antenna or 8,008 six-antenna sets are feasible. To prevent equivalent restarts, after each selection remove all translations and central inversions of its shape. Four antennas have 510 distinct shapes and six have 3,172. Keep the top one or four. The first choice must match the complete grid search at $D=4$.
4. The expensive control uses the finest-grid winner from [the complete study](../fullgrid/README.md). The grids have $D=18$ or $12$ points per axis. Pass the selected array directly into one continuous solve. It competes only with its own start. The expensive grid does not enter any of the cheaper restart families.

For each screening step the earliest candidate within $10^{-11}$ bit/s/Hz of the maximum is preferred. For arrays drawn from the bank, earliest means lowest proposal index. For the grid, it means the lexicographically earliest increasing tuple of site indices. After solving, keep the existing two-start winner unless another retained terminal improves its score by more than $10^{-11}$. The combined family considers the four screened continuous starts followed by the four coarse starts. Screening adds computation even with a single restart. Report both the number of screened arrangements and the optimization budgets. Identical proposals shared across policies are solved only once within the same geometry and beam type.

## Solver and terminal checks

Each continuous solve uses SciPy SLSQP with the [analytical objective and geometry](../accelerate.py), `ftol=1e-12` and a cap of 320 iterations. For initial value $f_0$ and returned value $f_1$, retain the returned point if it is feasible to the specified tolerance and $f_1\ge f_0$. Otherwise use the start. For a rejected return store both positions. Feasibility, solver status and stationarity are separate fields.

Write the constraints as $c(x)\ge0$ in the following order.

1. All squared pair distances minus $0.25$ with row indices $i<j$, ordered first by $i$ and then by $j$.
2. Coordinate upper bounds minus centered positions in antenna-major order.
3. Centered positions minus coordinate lower bounds.

The minimum slack must exceed or equal $-2\times10^{-9}$ in the corresponding units. For direct verification we also check distances and box margins in wavelengths. An active row has slack at most $10^{-7}$. Find nonnegative multipliers on these rows by least squares. The residuals are

$$
r_s=\|\nabla f+J_c^T\mu\|_\infty,\qquad
r_c=\|\mu\odot c\|_\infty .
$$

A `passed` terminal has solver status zero, has used fewer than 320 iterations, has passed retention and multiplier recovery, and has $r_s,r_c\le10^{-4}$. This is a numerical first-order test. It cannot exclude another basin or a saddle point. The dense grid row uses no SLSQP iterations and has no solver pass status. MATLAB recomputes the objective, differentiates each scalar coordinate through the Gram matrix and checks these residuals against the released sparse multipliers. A central difference along a unit direction gives an additional check on every gradient.

SLSQP callbacks can include infeasible trial points and objective decreases. We count these events separately, also counting drops larger than $10^{-9}$ between successive feasible callback points. The start is the first reference. Callback points need not be accepted line-search iterates. The retained endpoint rule protects the statistical score at the end of a solve. It gives no monotonicity guarantee for the physical rate.

## Locked scoring

The solver order assigns labels to the positions returned by each start. A second evaluation sorts coordinates first by horizontal bin and then by vertical bin using $\lfloor 10^9 x+0.5\rfloor$. Positions themselves are unchanged. The same scatter entry stays with each antenna label. The sorted order is a diagnostic and never selects a solution. In this model independent diffuse channels have the same distribution under row permutations, but a fixed sample can depend on label order.

Every placement sees the same ten archived scatter draws and the same 1,000 independent draws as [the full-grid study](../fullgrid/METHOD.md). The matrix used to generate the fast beams includes each realization. MRT normalizes the entire channel by its Frobenius norm. ZF gives each normalized column equal power. Python uses a thin QR decomposition. MATLAB solves normal equations and checks leakage. All positions remain fixed while the beams vary across draws.

Average over draws inside a layout before aggregating across the 50 layouts. Differences are formed inside a layout before computing a standard error. The standard error of a paired mean divides the sample standard deviation of the layout differences by $\sqrt{50}$. The conditional sampling error for differences between orders uses only within-layout variation of paired differences, holding the layouts fixed.

## Ranking diagnostic

The two lattice endpoints and eight screened endpoints yield 45 pairs per layout. Use all ten named starts, including those that reach the same statistical score. Exclude pairs whose absolute score difference is at most $10^{-8}$ from concordance calculations. For remaining pairs an achieved advantage greater than $10^{-8}$ in the predicted direction counts as agreement. Also report a descriptive subset where the absolute difference in the 1,000-draw means exceeds this tolerance and two standard errors from paired draw differences. This is a diagnostic filter on noisy outcomes. It is not part of the placement algorithm and has no multiple-comparison guarantee.

For agreement counts $a_g$ and eligible counts $b_g$, report $\hat p=\sum_g a_g/\sum_g b_g$. The standard error divides the sample standard deviation of $a_g-\hat p b_g$ by $\sqrt{50}$ times the average eligible count. This respects correlation among pairs on a layout. The graphic uses the raw antenna order. [The table](ranking.csv) includes both orders.

As a secondary diagnostic, split the fresh bank into two halves of 500. On each half choose the endpoint with the highest empirical mean, using the first in a tie. Compare its achieved rate with that of the frozen statistical choice on the same half and then on the other half. Average the two directions before aggregating across layouts. The former is susceptible to selection bias. The latter estimates transfer to new scatter on those same layouts. Neither measure gives the globally best expected rate, and no such empirical choice is deployed on the primary curves.
