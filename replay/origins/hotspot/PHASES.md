# Which channel does each surface cell see?

[Saved records](HISTORY.md) · [Statistical receiver model](METHOD.md) · [Active solver](diagonal_qt.py) · [Phase update](paired_ao.py) · [Two-stage design](two_stage_history.py)

**图 10 的相位更新。** 卫星至地面的公共链路由 16 个馈源照射 25 个单元。每位热点用户对应一整列 25 个传播相位。存档中交替优化的有源步骤使用了这一列，无源步骤的索引则只取了一个标量。同一组相位在两步里对应两个不同的信道。新实验让两个版本使用同一起点、同一功率约束和同一接受规则，单独观察改用整列的影响。

**两阶段方法还有一个独立问题。** 原程序的系数表按五位用户列举用户对，目标函数又只使用表的前 $U-1$ 项。六用户时，遇到第六位用户会沿用上一次的表下标。这里保留实际使用的配对，另给出遍历所有无序用户对的算法。论文的两阶段思路依然可以直接检验，历史输出和新方案分别保存。

## A controlled comparison of the alternating update

In the later archived model the $j$th hotspot uses a complex channel column $r_j$ from the reflecting surface. The active update and the acceptance test both form a coherent term with $G\,\mathrm{diag}(\bar p)r_j$. The field reaching the receiver from beam $w$ contains

$$
r_j^H\,\mathrm{diag}(p)G^Hw.
$$

In the historical phase step, linear indexing of the rectangular matrix yields its entry in **row $j$ of column one**. Taking a diagonal of that scalar leaves a scalar. All 25 rows then use the same tap. This still produces dimensionally valid matrix products, which makes the indexing issue difficult to spot. The column variant uses all 25 taps. Its phase criterion can be checked directly against the second moment used for the active beam.

Both arms preserve the archival signal-to-interference ratio (SIR) acceptance test. We record a value immediately after the active step and a separate one after the accept/reject decision. We also record both scores with receiver noise. In particular, an accepted SIR increase can reduce SINR. The [main physical study](README.md) uses receiver noise throughout.

The initial phase components use uniform integer samples from 0 to 10,000 inclusive multiplied by $2\pi/10000$. Each outer step starts its phase optimizer at a fresh common random point. The source specified a feasibility problem with a constant objective for the initial transmit matrix. We take a deterministic feasible point by aligning with each direct path, selecting the midpoint between the minimum aligned power and 25 W and distributing the excess uniformly. These are new starts. The historical pseudorandom generator state and the numerical choice of the old feasibility solver are unavailable.

One iteration is one active quadratic-transform solve followed by one surface solve. The respective budgets are 30, 30, 40, 40, 50 and 50 iterations for one through six hotspots. The phase optimizer works in angle coordinates with L-BFGS. A returned phase passes a local diagnostic when the norm of its angular gradient is at most $10^{-5}$. A fixed iteration budget does not establish stationarity of the whole algorithm.

## The active solve with the historical diagonal condition

Let $R_i$ be the full hotspot second moment. Given the preceding beam matrix $V$, define

$$
d_i=1+\sum_{j\ne i} v_j^H R_i v_j,\qquad
a_i=R_i v_i/d_i,\qquad s_i=v_i^H R_i v_i/d_i^2.
$$

The new active beams maximize the sum of natural logarithms of

$$
z_i=1+2\operatorname{Re}(a_i^Hw_i)-s_i\left(1+\sum_{j\ne i}w_j^HR_iw_j\right).
$$

The base of the logarithm only changes the reporting scale. At a fixed total-power allowance $T$, every protected beam obeys $w_j^H Q_jw_j\ge c_j+2\beta T$, with

$$
Q_j=(1+\beta/\gamma)h_jh_j^H-(1+1/\gamma)I,\qquad
c_j=(1+\beta)/\mu_j,\qquad \gamma=0.5 .
$$

The desired field is real and nonnegative, giving a second-order cone. The full problem maximizes over $0\le T\le 25$ with $\lVert W\rVert_F^2\le T$. Choosing $T$ larger than the power used can only tighten these diagonal conditions.

The identity $\ln z=\min_{t>0}(t z-\ln t-1)$ gives a weight for each hotspot. Write $B=\nu I+\sum_i t_i s_i R_i$ with a nonnegative price $\nu$ on the power budget. Then

* A hotspot solves $(B-t_i s_i R_i)w_i=t_i a_i$. The code sums the other terms directly to avoid subtracting two large matrices.
* A protected terminal minimizes $w_j^H B w_j$ at a fixed positive threshold. The direction follows the largest generalized eigenvalue of $(Q_j,B)$. Denote the reciprocal by $\lambda_j$. [The one-dimensional secular solve](single_beam.py) exploits the single positive eigenvalue.
* The dual gradient in the original variables is $z_i-1/t_i$ and $T-\lVert W\rVert_F^2$. A Newton step uses relative coordinates for the positive weights and an explicit lower bound for the power price. At an inactive budget, $\nu$ can be exactly zero.
* The concave fixed-$T$ value has a supporting slope $\nu-2\beta\sum_j\lambda_j$. A negative slope at 25 W calls for a lower $T$. The solver brackets the maximum and checks a primal-dual objective gap for each logarithmic subproblem.

These certificates concern the convex active subproblems only. For an independent formulation, [the optional conic check](diagonal_check.py) uses exponential and second-order cones. It accepts no results from the Newton optimizer as solver inputs.

## Which pairs enter the two-stage method?

The active array and the reflecting surface act at different stages. The surface first uses a geometric proxy intended to suppress protected directions and penalize overlap among hotspot channels. If $P_k$ is the projector on one protected direction, the original proxy uses $A=I-\sum P_k$ and weights energy by $A^2$. Unless the directions are mutually orthogonal, $A$ need not be a projector. For an eigenvalue $\lambda>2$ of $\sum P_k$, the weight $(1-\lambda)^2$ exceeds the weight of one in an orthogonal direction. Three parallel protected channels already give a counterexample. Actual leakage and service still have to be checked with the final beams. Transmit powers then respond to the fixed surface. This experiment isolates the first decision. [The phase polynomial](phase_polynomial.py) collects the terms into a Hermitian form, linear and symmetric quadratic forms, mixed cubic terms and a weighted product of two real quadratic forms. Its variable is $x=\bar p$, in the column convention of the numerical histories. [The beam step](two_stage_history.py) keeps the diagonal and noise conventions fixed.

| Hotspots | Pairs used by the indexed objective | All distinct pairs | Weight in first script set | Weight in two related copies |
|---:|---|---:|---:|---:|
| 1 | None | 0 | 1 | 1 |
| 2 | 12 | 1 | 30 | 30 |
| 3 | 12, 13 | 3 | 30 | 30 |
| 4 | 12, 13, 14 | 6 | 10 | 10 |
| 5 | 12, 13, 14, 15 | 10 | 20 | 30 |
| 6 | 12, 13, 14, 16, 23 | 15 | 30 | 30 |

Here 12 means users 1 and 2. In the six-user listing, after processing pair 15, the pair counter retains index 4 when processing 16. The next row starts with 23 and stores it at index 5. This explains why a five-entry list can miss a pair with user one even though the coefficient builder visits all fifteen pairs.

For the first term the scripts form a matrix $I-\sum_j\bar P_j$ and square it, with $\bar P_j$ given by the direct second moment divided by its trace. A separate experiment averages the random projection itself, including its second moment. Expanding the square of a random symmetric matrix and then averaging generally gives a different result from squaring the average. The shared satellite-to-surface fluctuation also correlates the two hotspot powers. [The conditional expansion](../../strict/validation/hotspot-fig10-grid-20261229/grid_math.py) accounts for this correlation.

* **Indexed** uses the first script set and the historical pair lookup.
* **All pairs** keeps the same coefficient laws and weight but enumerates all unordered pairs. With one or two users this would duplicate the first run.
* **Conditional** uses all pairs, the exact projector average and the conditional expansion, retaining the same energy weight.
* **Alternative** changes the weight for five users to 30. Other user counts already share that weight setting across the two versions.

The weight multiplies the energy term relative to the cross-user penalty. This sensitivity analysis holds the diagonal constraint fixed. The main corrected results in [the receiver study](METHOD.md) also change that constraint and use their own first-stage normalization.

### Iteration accounting

For direct comparison we retain the same terminal column as the corresponding saved numerical series, which can differ from the loop cap found in a nearby script. The full trajectories have 30, 30, 40, 40, 50 and 50 active updates, respectively. The six corresponding script limits in the first set are 30, 30, 30, 40, 50 and 40, with the last two changing to 30 and 30 in the other copies. The archived mixed-factor rows select the full column count. The separate single-factor rows for two, three and five users stop at column 30. For six users they stop at columns 30 and 40 for 10 and 20 dB.

All phase variants share 50 initial vectors. The first stage allows 20,000 iterations. We report the norm of the angular derivative divided by the larger of one, the magnitude of the starting objective and the starting gradient norm. We also keep the absolute derivative and the solver exit code. The selected start maximizes the actual recorded SIR sum at the designated step, including any local diagnostic failures. The rate with noise is evaluated at that same state. The paired tables summarize the change over all starts, independent of winner selection.

## The sixth term in the six-user objective

The three six-user copies contain a separate mismatch in the expanded objective. The last denominator takes its reflected quadratic matrix from user 4, its linear and constant terms from user 6, and its analytical gradient from user 6 throughout. The first five terms have matching matrix indices. To isolate the scalar-versus-column question above, **both arms use consistent indices**, including the sixth term.

Let $D_6$ be the consistent interference plus noise for the sixth user. Write $Q_i$ for the purely reflected quadratic part of the corresponding denominator. The objective minimizes negative sum rate. Replacing just this matrix changes that objective by

$$
\log_2\left(\frac{D_6+Q_4-Q_6}{D_6}\right).
$$

Its derivative is generally nonzero. The [directional check](sixth_term.py) computes both formulas after one active step for each of 50 matched starts at 0, 10 and 20 dB. It evaluates the incoming and proposed starting phases, then checks each directional derivative with symmetric perturbations of $2\times 10^{-5}$ radians. [All 300 checks](sixth-term.json) preserve the original disagreement, the consistent derivative, and a separate comparison of full-column phase scores with the quadratic moment. They establish a discrepancy at those inputs. They do not assign a particular numerical shift in the published curve to this issue alone.


## Isolating the scalar channel index

![Alternating updates with only the cell indexing changed](diagonal.svg)

[36 selected states and summary statistics](diagonal-states.csv) · [Paired differences](diagonal-effects.csv) · [Counts across settings](diagonal-summary.json) · [MATLAB receiver calculation](check_diagonal.m)

Across 18 settings, 50 starts and two variants, the calculation retained 1,800 trials and 72,000 complete cycles. The largest absolute discrepancy between a proposed surface score and the full-channel rate at that proposal was 6.084 bit/s/Hz with a single tap. With the full column the largest discrepancy was below $4.0\times10^{-13}$. The old SIR test accepted 1,892 of 36,000 proposals from the single-tap version and 21,868 of 36,000 from the full column. Nine and four accepted moves respectively reduced the rate including noise.

At matched starts, changing to a column raised the final sum of rates computed with noise in 885 pairs and lowered it in 15. The mean increase across the 900 pairs was **1.07691 bit/s/Hz**. For the one-user case at 20 dB, the mean change was only 0.00211. With six users at 20 dB it was 1.54576. These differences describe the two implementations at the same budget. Each interval in the chart measures variation over random starts with a fixed statistical geometry.

Retaining the best pre-update SIR put the scalar version within the old reading band in 12 of 18 settings and the column version in 9 of 18. The numerical improvement and fidelity to old readings rank these implementations differently. More importantly, **none of the 1,800 final states passed the full protected-link SINR test at the historical target 0.5**. The separate receiver study replaces the diagonal test and solves the full interference problem. Historical hotspot gains cannot be counted as achievable service rates under that constraint.

To repeat one comparison from this directory run `python -B diagnose_ao.py --case 12 --count 50`, followed by `python -B diagonal_report.py` to check the published tables from their stored trials. MATLAB `check_diagonal()` re-evaluates the 36 selected states and checks the trial counts, independently of the Python moment expansion.


## How much does the index change the search?

[Paired starts](sixth-paired.csv) · [Totals](sixth-summary.json) · [Mixed expression](sixth_term.py)

The mixed denominator can be nonpositive because the cross terms and the reflected quadratic can refer to different users.

The following experiment changes **only** the denominator index, retaining the scalar tap, initialization, active rule and SIR acceptance decision. For the mixed expression, reject proposals outside the real logarithm domain. If a phase subproblem has no valid first value, keep the previous phase. The original optimizer's precise response there is unknown. Each row has 50 starts, each with 50 phase subproblems. The rate difference uses the final full channel and receiver noise.

| Satellite factor | Starts with an invalid first value at least once | Invalid first values out of 2,500 | Abnormal line searches | Mean corrected minus mixed, bit/s/Hz | Improved / reduced |
|---|---:|---:|---:|---:|---:|
| 0 dB | 12 | 96 | 406 | −0.0090 | 22 / 26 |
| 10 dB | 11 | 101 | 292 | +0.0490 | 20 / 21 |
| 20 dB | 9 | 64 | 184 | −0.1336 | 23 / 18 |

A change under $10^{-6}$ in magnitude is counted as tied. Improving consistency need not improve the outcome of a nonconvex search at fixed budget. In particular, the negative mean at 20 dB is retained. The matched comparison with the full column above already uses the consistent sixth term on both sides. The [mixed optimizer](sixth_history.py) is confined to this test.


## Which user pairs enter the two-stage phase cost?

[Implementation](two_stage_history.py) · [Extracted coefficients](phase-history.json) · [Saved-state tests](phase-precision.json) · [Scores](staged-rates.csv) · [Paired differences](staged-pairs.csv) · [Winning states](staged)

The first stage rewards useful projected energy and penalizes mutual coupling. The number and ordering of pair terms matter. At six users, a five-user coefficient table does not assign a new index when the second user is 6. In the loop over all combinations, a coefficient written for (1, 5) is then overwritten by (1, 6). The cost reads just five slots. They contain (1, 2), (1, 3), (1, 4), (1, 6) and (2, 3), using one-based numbers. The comment on the fifth slot suggests (1, 6). Even for three to five users the first $U-1$ slots involve only user 1. A star-shaped penalty is possible as a deliberate heuristic. Its value differs from a symmetric sum over all unordered pairs.

We checked 18 programs across three families and 12 distinct saved phase records. Reapplying the stored matrices to their saved arguments accounts for ten logged costs to close numerical accuracy with the corresponding coefficient, including a five-user case at 10 dB using weight 30. Two records at 20 dB, one with five users and one with six, are internally inconsistent under the tested table lengths and weights. This may reflect a workspace saved during a different iteration. We do not assign those records to a final solution. See the [compact polynomial comparison](staged-snapshots.csv) for a separate steering-reconstruction diagnostic.

![Two-stage historical phase and full pair choices](staged.svg)

Each comparison uses the same 50 initial phase vectors per setting. For a fixed first stage the active solver, effect of receiver noise and terminal column are identical across comparisons. The winner is selected by the historical SIR-based score. Its rate with unit noise and the weakest protected-terminal SINR are separate columns. The 25 W diagonal constraint remains in this diagnostic. It can be satisfied while physical protection fails.

| Phase cost | Settings | Starts | Historical intervals containing selected score | Paired rate change with noise, bit/s/Hz | Better / worse starts |
|---|---:|---:|---:|---:|---:|
| Actual index pattern | 18 | 900 | 16 | Reference | — |
| All pairs, same coefficient | 12 | 600 | 1 | −2.74748 | 26 / 574 |
| Conditional Gaussian moment, all pairs | 18 | 900 | 6 | −1.94276 | 134 / 616 |
| Five-user coefficient 30 instead of 20 | 3 | 150 | 3 | +0.02434 | 150 / 0 |

The comparison tolerance for a paired tie is $10^{-7}$. The 2,550 starts meet the phase test $\|\nabla f\|_2 / \max(1, |f_0|, \|\nabla f_0\|_2) \le 10^{-6}$. The [MATLAB check](check_staged.m) checks the recorded 106,500 active updates for score history and indexing and independently computes the 51 winning beam scores. Its largest difference was $1.71\times10^{-13}$. At one hotspot and 20 dB, the indexed and conditional variants both give 7.546246 before noise, 7.209172 with noise and 0.200447 minimum protected SINR. All 51 winners have minimum protected SINR below 0.5.

The indexed version misses the historical intervals at three users and 0 dB, and at six users and 20 dB. In the latter case the first-stage choices lead to rates **with noise** of 11.55764, 7.62828 and 7.59060 respectively for the indexed, complete and conditional costs. This is evidence that changing a surrogate can lower the actual performance, even with accurate minimization. The second stage does not maximize this surrogate. The main revised experiments use the full receiver SINR and explicit feasibility tests.


### Hold the relative pair weight fixed

Including every pair increases the number of penalty terms from $U-1$ to $U(U-1)/2$. We therefore also multiply the useful-energy coefficient by $U/2$. This preserves the relative weight of the *average* pair while correcting the index set. The [control table](balanced.csv) uses the same 12 settings with three to six hotspots, 50 paired starts and the same second-stage budgets. Compare `scheme` with `base` in each row. `unit` includes unit noise.

| Energy reweighting within each full-pair variant | Mean change over 600 starts | Mean change of the 12 selected designs | Selected settings improved |
|---|---:|---:|---:|
| All pairs | +0.17358 | +0.17263 | 12 |
| Conditional Gaussian moment | +0.16123 | +0.15997 | 12 |

All 1,200 phase solves met the normalized gradient test. [MATLAB](check_staged.m) recomputed the 24 winning beam states and checked the 54,000 active updates. The maximum discrepancy was $1.25\times10^{-14}$.

The comparison against the indexed design is different. Only one of 12 selected designs for each corrected variant beat that earlier control. At six hotspots and 20 dB the rates with noise move from 7.62828 to 8.10855 and from 7.59060 to 8.09045 after reweighting. The indexed design gave 11.55764. These experiments still use the restricted second stage. The physical study instead scores the fully constrained downlink and includes an [instantaneous nullspace study](nullspace/README.md) and a [statistical control](orthogonal/README.md).
