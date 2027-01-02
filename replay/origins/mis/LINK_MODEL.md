# Communication design on the translated aperture

[Figures 7–11](LINKS.md) · [Shared phase model](MODEL.md) · [Script conventions](source-facts.json) · [Previous solver](../../strict/validation/mis-communications-20261229/README.md)

**同一个矩形阵面换了轴，物理问题也会变。** 原程序建立网格时，列坐标乘方位角余弦，行坐标乘正弦。早期独立复现把这两项对调。我们把两种约定都算出来。完整几何同时转置时复用同一份数值解。将两个方向的曲线择优拼在一起会掩盖差别，所以每个方向单独列全套结果。

## Angular convention

Let $(r,c)$ start at zero. With normal incidence and half-wavelength spacing, the archived phase progression at polar angle 45 degrees and azimuth $\varphi_k$ is

$$
A_{k,(r,c)}=\exp\left(\mathrm{i}\pi\sin(45^\circ)
[c\cos\varphi_k+r\sin\varphi_k]\right).
$$

The $K$ azimuths are equally spaced from −60° through +60°. A second calculation assigns cosine to the row index. Transposing both layers **and their placement indices** maps this second law to the first. Array flattening and spatial orientation are separate choices. The historical matrices use MATLAB ordering. The public implementation numbers cells row by row. [The beam check](comm_report.py) transposes the phases and explicitly reconstructs all placements for the original panel dimensions.

Figure 7 uses **two rows and one column** with column cosine, so the row displacement produces four distinct directions. With row cosine the same physical pattern requires one row and two columns. The early verification index already made that swap. Reversing it once when restoring column cosine gives the original dimensions. The [axis control](figures/comm-07-axis.csv) keeps one row under column cosine, giving only two distinct directions. The [phase-circle calculation](LINKS.md) checks the mobile and stationary scores independently of any plot samples.

This distinction is visible at $1\times64$. Under column cosine the two endpoint azimuths have identical steering vectors. A single matched beam already reaches $0.01\times64^2=40.96$ for both users. With four equally spaced users there are two distinct vectors. Under row cosine the same two endpoints have different steering vectors. For a square array with a square second surface a transposition can also leave the peak unchanged and permute the beam labels.

## Payoff and stable smoothing

The plot uses linear SNR $0.01|F_{ks}|^2$. The communication script stores the raw squared magnitude before that multiplier. We optimize $K|F_{ks}|^2/M^2$ to keep step scales comparable, and recompute the SNR in plot units before export.

For powers $p_k$ and temperature $\mu$, the minimum is approximated from below by

$$
m-\mu\log\sum_k \exp((m-p_k)/\mu),\qquad m=\min_k p_k.
$$

It is within $\mu\log K$ of the minimum. At least one exponential is exactly one. The normalized gradient weights are the shifted exponentials divided by their sum. The local unshifted form can yield zeros in every term. For example, $p=(1,2)$ and $\mu=10^{-6}$ force both unshifted exponentials to zero in double precision. The shifted formula remains finite.

[The arithmetic test](soft_min.py) fixes each returned **raw** power vector and runs through 40 temperatures, beginning at 1,000 and halving down to $10^{-6}$. It records the first subnormal or zero maximum, the first all-zero step and agreement with the centered expression in the normal range. The test diagnoses sensitivity of an expression at those vectors. It cannot identify the iteration at which an original run failed.

Comparing raw minimized costs across two different temperatures can also confuse the effect of moving the phases with the change in the smoothing approximation. We track the physical minimum at the accepted schedule after each stage. A phase update that merely improves a smoother objective never displaces a better retained feasible endpoint.

## Start budgets and comparison rules

The [source-derived constants](source-facts.json) distinguish versions. One driver sets an initial temperature of 1,000, a floor of $10^{-6}$, 200 starts, 40 outer steps and up to 100 inner iterations. It traverses a $12\times12$ first layer with second-layer rows 7–12, columns 1–12 and eight users. A separate user-count driver uses 300 starts, a 300-step outer cap, initial temperatures 2,048 to 1,088 in decrements of 64 and a floor of $10^{-16}$. The older [independent reconstruction](../../strict/validation/mis-communications-20261229/README.md) retains its own five-temperature schedule, complete small examples and an interrupted large sweep. We leave those records unchanged.

The [new experiment](comm_grid.py) uses the following plan.

| Group | Distinct physical settings | Starts per setting | What is shared |
|---|---:|---:|---|
| Fixed | 127 | 6,000 | Stationary patterns, including the same-area and total-element controls |
| Users | 75 | 6,000 | Small examples and both orientations of the 48 user-count settings |
| Splits | 72 | 6,000 | Nontrivial splits for Figure 10 |
| Map | 585 | 6,000 | Nontrivial rectangular shifts in the 600 Figure 9 entries |
| Extra | 71 | 200 | Additional 12 × 12 sweep. The full-overlap endpoint reuses the corresponding fixed design. |

This makes 859 distinct main inputs and 71 additional ones. Each of the two angle conventions maps to 758 journal labels, including two pattern panels with several curves. The setting count is smaller than twice the number of labels. Exhaustive rectangles reappear under transposition, and one-position controls recur in several figures.

* [Screening](communication.py) uses 64-start blocks. The key includes both shapes, the number of users and the block start. Every fourth start uses a phase projection of a combination of steering vectors, the first starts aligned with one user, and the remaining starts are uniform. The selector keeps each start's best physical minimum over the initial state and 32 adaptive gradient updates. It records the mean path, nested prefix best and 90th percentile, and initial and final medians. Prefix comparisons measure sensitivity to a fixed ordering of starts.
* Refine the best six candidates with a five-stage warm start, then apply [the tangent method](MODEL.md). Each smooth stage allows 45 L-BFGS iterations. Temperatures in normalized units are 0.16, 0.032, 0.0064, 0.00128 and 0.000256. The tangent step allows 500 iterations. A dynamic setting also includes the fixed first-layer solution with unit second-layer coefficients. This establishes an attainable performance floor for the same aperture.
* For the normalized heatmap compare with the stationary first layer alone. For the fixed-total panels also compare with a square surface containing the **total** number of cells. The latter can outperform a sliding pair. We give both denominators and the number of users in each CSV row.

The 6,000-start stage is a screening experiment. Only the stated shortlist receives full refinement. The earlier experiment's per-start outer and inner tests cannot be inferred from screening or from the shortlist. A favorable start never changes a failed entry in that experiment.

## Independent upper bounds

[Small apertures](small.py) provide a test beyond gradient norms. Fix the common phase on the first cell. At most four independent angles remain. Write each power as the cell count plus twice the sum of pairwise cosines. A box supplies upper bounds from the individual phase intervals and from a first-order expansion with $|\cos''|\le1$. The linear terms use the same angle vector for every target. Convex mixtures of the user majorants can tighten the bound on the minimum. Positions already too weak to reach the incumbent are excluded only in that comparison. The code reports the number of boxes, an attainable phase vector and a numerical upper bound only after exhausting the search under the stated tolerance. A floating-point guard of $10^{-9}$ in raw power is included.

For two different steering vectors we reuse the [two-position envelope](../../strict/validation/mis-communications-20261229/preprint/README.md). The one-row four-user special case reduces to two distinct responses under column cosine. We enumerate ordered offset pairs, transpose the returned phase matrices back to the physical geometry and verify every resulting response. This includes the 29th placement of a 36-cell layer inside a 64-cell line.

### A test against the entire fixed class

Both solver returns are evaluated in [one physical comparison](both_links.py). We import the independently generated [stationary multipliers](independent/fixed-bounds.json). Let $w_k\ge0$ sum to one. Let $t_m>0$ be arbitrary weights on the elements. Then every unit-modulus fixed vector $p$ satisfies

$$
\begin{aligned}
\min_k\,0.01 |A_kp|^2
&\le 0.01\|\operatorname{diag}(\sqrt w)Ap\|^2\\
&\le 0.01\left(\sum_m t_m\right)
\sigma_{\max}^2\!\left(\operatorname{diag}(\sqrt w)A\operatorname{diag}(1/\sqrt t)\right).
\end{aligned}
$$

We recompute the singular value directly. A feasible sliding design above this bound demonstrates a gain over every stationary phase choice under the same channel model. The strongest label requires the smaller of the two independent solver scores to exceed the upper bound by more than $10^{-6}$ linear SNR. We also count how many such cases pass both selected-state first-order checks. The latter tests address optimization quality. Physical achievability follows from the phases, legal translations and powers.

The [panel comparison](joint-axes.csv) includes a second bound for the square surface with the full cell budget in Figure 10. The [ranking table](joint-ranks.csv) asks each optimizer to score the other optimizer’s preferred geometry, retaining its own phases for that geometry. Equal preferred shapes and small losses on nearby alternatives are different observations. Two local optimizer runs do not determine a sampling distribution for the global optimum.

## Keep the schedule in the optimization

A separate [100-cell experiment](relaxed.py) implements the joint phase and probability formulation before eliminating the schedule. It follows the settings of source variant 2 in [the parsed parameters](source-facts.json). There are eight users, $h\times10$ fixed cells and $5\times 2(10-h)$ sliding cells for $h=9,\dots,5$. Complete overlap has one position and is a useful control. This experiment uses column cosine throughout.

Let $G_{ks}$ be raw power at user $k$ from translation $s$. The relaxed payoff is $p_k=\sum_s X_{ks}G_{ks}$ with a unit-mass nonnegative row for each user. Use $X_{ks}=y_{ks}^2/4$ on a sphere of radius two. This uses the Fisher metric on the simplex interior and permits either sign in the lifted coordinates. If $a_k$ is the soft-minimum weight of user $k$, the projected gradient in the scheduling block is

$$
g_{ks}=\tfrac12 y_{ks}a_k(G_{ks}-p_k).
$$

The phase gradient uses the same weights $a_kX_{ks}$ on the power derivatives. We use Riemannian conjugate gradients, a nonnegative Polak–Ribière coefficient, projected vector transport and backtracking. Normalize each schedule vector after a step. Restart in the gradient direction if the search direction loses sufficient ascent or grows too large. This is an independent implementation. The original toolbox trajectory and random stream are unavailable.

We initialize angles uniformly, and scheduling rows by normalizing independent exponentials. Each geometry gets 200 starts, 40 temperature stages and a limit of 100 inner steps per stage. Temperature halves from 10 to a floor of $10^{-6}$. Gradient norm tolerance is $10^{-6}$. At the end of a stage retain the last accepted point when the smoothed objective fails to improve. We separately preserve the best exact assignment from the initial point and all accepted stages. A stage at which all original exponentials would have vanished is recorded while the shifted expression continues to be used.

Compare three choices at **the same terminal phases**.

* **Continuous** uses the relaxed rows.
* **Rounded** assigns each user its largest probability, as in the historical routine.
* **Exact** chooses the strongest position for each user. With no load or ordering constraint this is at least as good as either of the preceding choices. The advantage follows from the row-wise maximum, regardless of how well the phase search converged.

The [per-start table](probability-by-start.csv) and [five-setting summary](probability.csv) use linear SNR. The additional retained score allows earlier phase iterates. The last columns describe the separate 6,000-start experiment with binary assignments. Its budget and search algorithm differ. Only the first three measurements isolate the schedule choice. A larger best-of-many score by itself does not establish that one method is superior.

Run `python -B relaxed.py --rows 9 --last 200` for a full geometry. Other heights are 8, 7, 6 and 5. The seed includes the start number. Partitioning into batches can change floating-point ties. `python -B probability_results.py` verifies all recorded stage totals and selected states. `check_probability()` in MATLAB independently builds the translated phase matrices and both schedules for each batch's three winners.

