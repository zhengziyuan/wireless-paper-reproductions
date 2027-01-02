# Independent MATLAB sensing optimizer

[中文说明](GUIDE.zh.md) · [Shared sensing model](../ECHO_MODEL.md) · [Solver](echo_design.m) · [Independent replay](echo_replay.m)

The independent MATLAB code uses a limited-memory sequential quadratic programming method on the two sets of phase angles. Every accepted update passes a test on physical target ratios. In the principal solve the target positions are chosen afresh at each trial point. A separate initialization addresses designs in which several targets favor a common position. Both the original four candidates and the additional candidates keep their stopping records.

## Reproduce

Use base MATLAB R2022b from this directory in a full checkout. No external solver, saved MATLAB workspace, source figures or author scripts are needed. The short test exercises one direction, one position, a nine-target array and a 21-target array with competing assignments.

```matlab
test_echo_design
echo_replay
main = echo_design(0);
main{1}.designs.single_PRI.solution
main{1}.designs.archive.solution
allCases = echo_design(0:149);
```

The short test uses 17 starts and at most 26 updates per solve. The replay reads the published records, evaluates the effective phases by direct elementwise placement, derives the rates and derivatives independently, and checks the first and top three screened candidates. To run just one full design, replace zero with its catalogue index. The optional arguments in `echo_design(ids, root, count, cap)` allow another catalogue root or a smaller experiment. Public records use the defaults of 6,000 and 1,350. The returned cell array is in the supplied order. A case is always identified by its zero-based `index` field.

## Physical interpretation

- A target direction is specified by azimuth from 0° to 90° and polar angle from 30° to 70° measured from the positive normal. In each interval the endpoints are included when the count exceeds one. A singleton uses the midpoint by convention. The indexed catalogue lists azimuth count as `Kphi` and polar count as `Ktheta`. Azimuth varies fastest. Index 0 has nine directions. Targets 1, 2 and 3 share a 30° polar angle with respective azimuths 0°, 45° and 90°. Targets 4 to 6 lie at 50° and 7 to 9 at 70°.
- In arXiv 2509.15627v1, Eq. (2) and the numerical angular ranges identify the azimuth by the first angle and the polar angle by the second. Some subsequent wording reverses the association. Positions in the earlier angular sweeps and the revised catalogue therefore use explicit counts in both dimensions. The comparable cases are identified by the full tuple of geometry, power and both direction counts.
- The first cell coordinate multiplies the horizontal direction cosine along the first axis. Columns vary fastest in both layers and in the list of positions. The element interval is one third of a wavelength at 12 GHz. The simulated fields are far-field plane waves. All uncovered first-layer cells contribute. The first-layer coefficients are effective coefficients including illumination. This accounts for the normally incident reference and the archived incidence ramp by a phase reparameterization for continuous phases.
- One transmit element and a power conversion of $10^{(P_{\rm dBm}-30)/10}$ watts set the input level. The two coefficients per watt are $10^{-73.88/10}$ and $4.096\times10^{-6}$. The first is the provisional single-PRI interpretation and the second follows the recovered $0.04$, $0.0016$ and $0.001$ link parameters. The coefficients represent two different simulations. Nothing assumes a fixed additive dB shift in output SINR.
- The implementation uses the revised 92 distinct cases in [the main catalogue](../../../strict/validation/mis-sensing-closed-20261229/settings.json), followed in file order by [58 supplementary cases](../../../strict/validation/mis-sensing-closed-20261229/preprint/additional.json). This fixes all 150 design inputs without importing any historical performance value.

## Objective and derivative

Let $p,t$ be the unit coefficients on the first and second layers. For each legal placement $s$ we insert $t$ into an all-ones mask $b_s$. With $A$ the steering matrix and $v_s=p\odot b_s$, the simultaneous echoes are

$$
F_s=A v_s,\quad E_{js}=\eta |F_{js}|^4,\quad
I_{js}=\sum_{h\ne j}E_{hs},\quad
\gamma_{js}=\frac{E_{js}}{1+I_{js}}.
$$

Here $\eta$ already includes power in watts. The actual criterion is $\min_j \log \max_s\gamma_{js}$. All interfering directions use the **same physical offset** as the target. Independent per-target slot choices need no continuous relaxation because choosing a maximum for each direction maximizes every term. Ties select the first position.

For the fixed selected slot $s=s_k$ of direction $k$, write $w_j=\mathbf 1_{j=k}/|F_{ks}|^2-\mathbf 1_{j\ne k}\eta |F_{js}|^2/(1+I_{ks})$. The angular derivative of the log ratio is

$$
J_{ik}=-4\operatorname{Im}\left[v_{is}\sum_j A_{ji}w_j\overline{F_{js}}\right].
$$

For a second-layer cell, take the same derivative as its current overlapped first-layer cell. The solver checks three directional differences at a common initial state and three at the returned state. Slot assignments remain frozen for these finite differences. In the independent replay, each elementary echo is differentiated before forming the log ratio.

## Search and stopping rules

Write $f$ for the per-target log ratios, $J$ for the matrix with target gradients as columns and $B$ for a positive definite inverse metric. A local model maximizes the smallest linearized log ratio with the quadratic cost $d^TB^{-1}d/2$. Its solution uses a small simplex problem,

$$
w\in\arg\min_{w\ge 0,\mathbf 1^T w=1}\left\{ \tfrac12 w^T J^TBJw + (f-\min(f)\mathbf 1)^T w\right\},\qquad d=BJw.
$$

The solver augments or reduces an active set and checks the gap of the original quadratic. The inverse metric starts at $M/(4K)$ times the identity for $M$ first-layer cells and $K$ directions. It uses eight limited-memory BFGS pairs from the negative Lagrangian curvature, evaluated at common weights. A slot change discards the stored pairs. A failed step gets one attempt with the initial metric.

Each line search caps the largest angle change at $\pi$, halves the step up to 24 times and asks for $10^{-4}$ times the predicted linear gain at that step. When different second-order errors break the equality of active values, a least-norm correction on gradient differences tries to restore agreement. It must have norm below half the proposed step and pass the same physical acceptance test. This correction uses no new penalty parameter in the objective.

For a fixed winning schedule the reported criterion is

$$
\|Jw\|_2 \le 10^{-5},\qquad w^T(f-\min(f)\mathbf1)\le 10^{-6}.
$$

It is a first-order test for the selected branch. It does not certify other schedules or global optimality. If the highest achieved value misses this test, a new local correction from that endpoint uses 16 memory pairs and up to $\min(5000,4\,\mathrm{cap})$ additional steps. All first stops remain available. Very short experiments with a cap below 200 skip this extension.


## Why a separate assignment can matter

If two targets share a position, the weaker desired echo is no larger than one of its interfering echoes, so that target must be below 0 dB with positive noise. More generally, if $K$ targets share $S$ positions, at least $\lceil K/S\rceil$ targets share one. The unit-modulus bound on $|F|$ gives the ceiling

$$
\min_k\gamma_k\;\le\;\left(\lceil K/S\rceil-1+\frac{1}{\eta M^4}\right)^{-1}.
$$

This is a bound on a physical outcome, without a claim about which point a local search will reach. The terminal schedule may change at a finite phase step. A local method can nevertheless spend many updates balancing two directions in the same slot.

Every run takes the three best common random starts and the analytic chirp, or a single-pattern steering sum when the two aperture sizes coincide. The latter has no defined chirp shift law. When the greedy chirp repeats a position and $S\ge K$, a rectangular assignment gives additional initial states. Its two candidate costs are negative log SINR at the chirp and squared distance from the unrounded geometric displacement. The assignment implementation checks dual feasibility and the primal to dual gap. Identical schedules count once. Each distinct schedule remains fixed for at most 230 local steps. The subsequent phase solve can select any position per direction, including repeats.

Final selection uses physical worst-target SINR. It never uses a maximum of earlier epigraph estimates or a match to a published ordinate. The extra starts consume additional computation. Their effect can be isolated using the four original trial endpoints, the matched trial endpoints and the separately identified correction at the winner.

## Data interface

Thirty files named `cases-000.json` through `cases-145.json` hold five cases each. A file suffix is its first zero-based index. The saved JSON keeps lists even for a singleton. The in-memory MATLAB result can use a scalar instead. Empty optional fields are empty arrays.

| Field | Meaning |
|---|---|
| `index`, `scene`, `directions` | Catalogue index, full setting, horizontal direction cosines in target order |
| `cursor` | Generator seed, skipped schedule entries per start, first phase integer, last integer of start zero, last integer of the final start |
| `n_starts`, `max_steps` | Number screened per gain and main step cap for one candidate |
| `designs.single_PRI`, `designs.archive` | Independent optimizations at the two coefficients on the same random bank |
| `level`, `initial_db`, `initial_ids` | Coefficient including power, five linear-interpolation quantiles of the initial dB minima, top three zero-based start numbers |
| `controls` | Analytic chirp at the rounded assignment and at independent best positions. Empty for equal apertures |
| `warmups`, `trials` | Fixed-assignment starts and all main searches. Each trial retains the physical per-target endpoint, feasibility, stop, steps, calls and derivative residuals |
| `selected`, `refinement`, `trace` | Selected trial name, optional local extension and progress rows with completed steps, minimum dB, gradient norm and weighted slack |
| `phi`, `theta` | Real and imaginary columns of the two selected effective phase vectors, row-major cell order |
| `solution` | Zero-based schedule and shift pairs, actual normalized linear echoes and interference, SNR, per-target SINR, minimum and upper bound in dB |
| `certificate` | Final simplex multipliers, selected schedule, gradient norm, weighted slack, status and natural-log minimum |
| `other` | Minimum dB after using the other coefficient with phases **and** slots frozen |

The stream starts at 241219071 with multiplier 16807 modulo 2147483647. It skips $KS$ placement entries per start before producing the first-layer and second-layer angles. Shared starts support paired comparisons of normalization. They follow the release's portable generator and cannot identify an earlier MATLAB optimizer's unknown random initialization.

The files store local solutions. They support replay of the physical state across platforms. Floating-point changes during new nonconvex optimizations may alter the path, chosen assignment or best start.

## Four-branch sensitivity check

Adding candidates to an incumbent set can only help the selected score. The [replay](echo_replay.m) also compares two sets of exactly four phase searches retrospectively. Where one matched branch exists, it replaces the third-ranked random branch. With two, both the second and third random branches are replaced. Both sets keep the top random start and the analytic chirp. The comparison uses main endpoints before any extra winner-specific correction. It covers every setting and normalization with a matching branch, including losses.

The optional work for a matched branch includes the fixed-slot warm-up. Each arm reports actual calls to the score evaluator inside its local searches. The count includes the extra all-slot score matrix for matching. It excludes the common 6,000-start screen, diagnostic checks and assignment arithmetic. A call with derivatives may cost more than a score-only call. Equal numbers of candidates do not imply equal runtime.

In [the replay record](replay.json) each row under `replay.matched_budget.rows` contains the catalogue index, coefficient index (1 for single PRI, 2 for archive), best original dB, best replacement dB, original call count and replacement call count. A difference within $10^{-7}$ dB is a numerical tie. The main result in each case retains the stronger design across all evaluated branches.

## Results of the native run

The [recorded replay](replay.json) covers 300 designs and 1,764 scheduled echoes. There were 900,000 paired phase initializations and 1,800,000 gain-specific scores in the initial screens. Of 1,389 main phase searches, 1,321 met the two stopping tests and 68 reached the step limit. Of 189 optional fixed-position warm-ups, 77 reached their limit. Five preliminary winners required the longer correction. **All 300 selected endpoints passed** after this correction, with maximum angular gradient norm $9.997\times10^{-6}$ or less and weighted slack below $1.81\times10^{-8}$. The replay derived every scheduled SINR again within $7\times10^{-14}$ dB. The maximum discrepancy over the checks including the initial candidates and chirp controls was below $4.5\times10^{-13}$.

| Index and gain | Directions, azimuth × polar | Best of the first four (dB) | Final (dB) | Final distinct positions |
|---|---:|---:|---:|---:|
| [0, single PRI](cases-000.json) | 3 × 3 | 21.78174 | 21.78174 | 9 |
| [0, archive](cases-000.json) | 3 × 3 | 40.36445 | 40.36445 | 9 |
| [41, single PRI](cases-040.json) | 2 × 2 | −8.25503 | −8.25503 | 1 |
| [41, archive](cases-040.json) | 2 × 2 | −4.82428 | −4.82428 | 1 |
| [85, single PRI](cases-085.json) | 7 × 3 | −0.05067 | 14.97451 | 21 |
| [85, archive](cases-085.json) | 7 × 3 | −0.00044 | 27.11696 | 21 |
| [149, single PRI](cases-145.json) | 3 × 7 | −0.31111 | 3.14515 | 21 |
| [149, archive](cases-145.json) | 3 × 7 | −0.00197 | 7.97741 | 21 |

At index 0 the rounded chirp gives 0.80501 and 13.31208 dB before optimization. Freezing the final single-PRI design and switching the gain yields 30.51751 dB. The corresponding reverse test on the archive design gives 20.45977 dB. These differ from the two independently optimized answers.

The fixed four-branch replacement improved 79 of the 95 eligible design states, tied on 13 and lost on 3. The median difference was +2.01147 dB. The losses occurred under the archive gain at indices 25, 33 and 129. Keeping all four original candidates avoids discarding these solutions. Of 79 improvements, 58 required no more counted evaluator calls than the original four-branch set. The replacement used 808,183 calls in total compared with 1,181,017. Thirty improvements moved a colliding best original design above 0 dB with a distinct position per target. These are comparisons of local algorithms on this finite catalogue, with repeated geometries at several powers. They provide no independent-sample significance test.
