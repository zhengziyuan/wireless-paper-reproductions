# Fixed-position phase search for Figure 4

## Quantities on the same schedule

The first layer has 20 by 20 elements. A 16 by 16 second layer moves across it. All phase factors have unit magnitude. The schedule records nine offsets $s_k$, with zero-based row and column given by quotient and remainder on division by five. The original indexing order is polar angle $30,50,70$ degrees and then azimuth $0,45,90$ degrees inside each group. One pair of phase arrays serves all nine targets.

Write $w_{k,mn}$ for the complex product at cell $(m,n)$ with displacement $s_k$. Outside the overlap this equals the first-layer factor. At azimuth $a$ and polar angle $p$ the response and normalized echo power are

$$
F_k(a,p)=\sum_{m,n=0}^{19} w_{k,mn}
  \exp\!\left\{\frac{2\pi i}{3}\sin p\,(m\cos a+n\sin a)\right\},
\qquad P_k(a,p)=10^{-7.388}|F_k(a,p)|^4 .
$$

This is the round-trip echo model and unit-noise convention in [the model notes](../ECHO_MODEL.md). A change of phase origin in the aperture leaves every modulus unchanged. For target $q_k=(a_k,p_k)$ define

$$
R_k=\frac{P_k(q_k)}{\epsilon+\sup_{q\in D_k}P_k(q)},\qquad
\operatorname{SINR}_k=\frac{P_k(q_k)}{1+\sum_{\ell\ne k}P_k(q_\ell)},\qquad
\epsilon=10^{-12}.
$$

The SINR sum uses the same displacement $s_k$ for all interfering echoes. The two metrics depend on different denominators. Reducing a peak faster than the desired signal can raise the ratio while lowering the signal below noise. We report the weakest ratio and the weakest SINR separately. Their limiting targets can differ. The SINR is a diagnostic under this noise model. It does not give a detection probability.

The primary SINR assumes 30 dBm and the provisional single-PRI link coefficient. For sensitivity, the archived wide-sector coefficient $(0.04\cdot0.0016)^2/0.001=4.096\times10^{-6}$ is applied separately to the same physical fields, scaling both signal and interference before adding unit noise. Those SINR values are separate columns. All phase optimization, echo thresholds and peak ratios here use the primary coefficient.

Three domains use the same offsets.

- The design scan contains $60\times60$ angles with endpoints included in $[0,90]\times[30,70]$ degrees. Keep a direction when $|a-a_k|>22.5$ **or** $|p-p_k|>10$. The other eight targets also compete explicitly.
- The second scan has $121\times121$ points and the same exclusion and target rules. The two uniform meshes are generally non-nested.
- For the continuous result take the supremum over the allowed sector. Its closure includes the guard edges by one-sided limits. All other targets lie in this sector. Bounded angular subdivision yields a witness with amplitude $L$ and an upper bound $U$. The interval in dB is
  $[10\log_{10}(P_k(q_k)/(\epsilon+\eta U^4)),\,10\log_{10}(P_k(q_k)/(\epsilon+\eta L^4))]$ with $\eta=10^{-7.388}$. Minimize each endpoint across targets.

Subdivision in [off_grid.py](../off_grid.py) uses the complex affine field over a rectangle, an analytical second-order remainder and a $10^{-8}$ voltage allowance. It caps the number of boxes at two million per target. This gives a numerical enclosure of the response of the saved phase vectors. There is no global bound on the best possible phase design. The enclosure uses floating-point arithmetic with a numerical allowance, without directed rounding.

## Phase algorithm

Let $x$ contain the 400 and 256 phases, in radians. Every rival direction $q$ gives one log-ratio function,

$$
f_{kq}(x)=\log P_k(q_k)-\log(P_k(q)+\epsilon).
$$

The logarithm preserves the ordering of positive ratios. The objective is to maximize the minimum of these functions. A separate experiment constrains each $h_k(x)=\log[P_k(q_k)/P_k^0(q_k)]\ge0$, where $P^0$ is the physical signal of that schedule's starting design. This is a deliberate additional engineering constraint. It does not impose a lower bound on SINR itself.

For one ray write $z_j$ for the field term at cell $j$ and $r_j=z_j/\sum z_j$. The angle derivative of the log echo is $-4\operatorname{Im}r_j$. Its phase Hessian is $4\operatorname{Re}(rr^T-\operatorname{diag}r)$. Each derivative at an overlapped cell acts on both associated phases. For a rival with regularized power $P+\epsilon$ the log derivative has factor $\rho=P/(P+\epsilon)$. Its Hessian adds the term $\rho(1-\rho)gg^T$ to $\rho H$, using the unregularized derivatives $g,H$.

[The pilot](peak_solver.py) smooths the minimum after subtracting the smallest log ratio. The negative Hessian includes a weighted covariance divided by the temperature. We solve a trust-region quadratic in the 656 real angles after removing the first layer's common phase freedom. This produces starting phases and a finite-difference test of gradient and Hessian action.

For moving rivals, [the local solver](moving_peaks.py) searches the rectangular pieces outside the guard separately. Its step model eliminates the free angular coordinates of a strict local maximum by the Schur complement. [The edge search](robust_angles.py) uses a finer probe, supplements the two-dimensional starts with line searches on all edges, tests the incident admissible rectangles, and compares the result with the sampled strongest voltage. A missed sample triggers a feasible sampled witness. Screening and local search can still miss an unsampled rival. The final angular enclosure is mandatory. A solver's internal score alone cannot establish a continuous result.

## Working set and power preservation

The unsmoothed update in [exchange_step.py](exchange_step.py) keeps rivals within 0.312 natural log units of the sampled minimum $m$. Let $G$ contain the retained ratio derivatives, $T$ the optional power derivatives, $J=[G^T,T^T]^T$, $c=(f-m,h)$ and $e$ have ones on the ratio rows and zeros on the power rows. A positive metric $M$ and step scale $\alpha$ give the model

$$
\max_{d,t}\ t-\frac{d^T M^{-1}d}{2\alpha}
\quad\text{subject to}\quad c+Jd\ge et .
$$

The dual minimizes $w^Tc+\alpha w^T JMJ^T w/2$ for $w\ge0$ and $e^Tw=1$. A pivot adds a violated row or removes a multiplier at zero. A small diagonal term stabilizes the internal solve. The primal direction is $\alpha MJ^Tw$. Diagnostics always use the physical, unregularized derivative combination. Backtracking tests the new nonsmoothed minimum on the full grid or a fresh moving-peak search and requires at least 5% of the predicted improvement. The inverse BFGS update uses matched active rivals and accepted curvature. A failed step can reset the metric. Step retries, pivots, accepted steps, search counts and stopping reasons remain in the records.

Two small regression problems exposed cancellation in an early multiplier update. For $\max\{\min(x,0.4-x,1+y)-(x^2+y^2)/2\}$ the optimal weights are $(0.6,0.4,0)$. The separate inverse solves gave approximately $(0.600098,0.399902,0)$. Adding an inequality $x\le0.12$ to a second problem with $\min(x,y)$ gave a multiplier error of $1.16\times10^{-4}$. Both involve opposing gradient rows. The implementation now checks mass and equality residuals after the inverse solves. Above a scaled $10^{-8}$ discrepancy it solves the bordered system with the mass equality included. Both exact problems are in [the unit tests](test_peaks.py). Earlier pilot and accepted phases remain available as recorded. Their final scores and derivative evidence are recomputed directly, independently of the step solver.

[The protected search](floor_steps.py) restores small nonlinear power violations with normal corrections before checking any proposed improvement. If the floors remain violated the proposal is rejected. Original powers and nonnegative power multipliers are archived separately for each of the nine targets.

## Curvature and normal corrections

[The second pass](tangent_step.py) transports weights to matched rivals and forms the negative weighted Hessian of the log-ratio and log-power functions. Replacing eigenvalues below a positive threshold by the threshold gives the inverse metric used in the next step. Damping and a phase trust radius adapt to measured progress.

A step $d$ can split nearly tied peaks because its linear prediction omits curvature. For matched rows with positive predicted multipliers, form the actual change minus $Jd$, denoted $r$. The correction approximates

$$
\min_z\;\|z\|^2 \quad\text{subject to}\quad Jz+r=\tau e.
$$

The scalar $\tau$ permits a common change in the tied log ratios. The zero entries of $e$ enforce separate corrections for the floor rows. We solve in row space with a small diagonal regularizer and cap the correction length at $0.55\|d\|$. Floors receive an additional feasibility check and recovery. A new moving-peak search or complete design scan must show improvement.

When the gradient norm is below $5\times10^{-4}$ and weighted slack is below $10^{-6}$, [the optional polish](equalize.py) solves the local saddle equations of the active log ratios and echo floors with the first-layer phase origin fixed. A negative multiplier can remove a row. A newly violated constraint can enter the set. The local solve has its own iteration cap and must retain the feasible warm score. We preserve the preceding phases, including when a polishing attempt is declined. A reduced Hessian on the null space of the active gradients and the common phase direction is a local numerical diagnostic. It does not search competing schedules.

## Resolving adjacent maxima

A separate continuous enclosure can expose missed rivals even if derivatives of every *found* rival are accurate. On the SINR 851 schedule, the second stage's model estimated 31.952828 dB. Subdivision bounded the physical worst ratio by 31.951182 dB from above. The extra peak was near $(42.753^\circ,68.779^\circ)$ for the fifth target. The next search added one-dimensional interpolated starts and used one independent witness per target as an extra seed. Another pair of nearby maxima then appeared on the edge near $(88.97^\circ,70^\circ)$. These are documented limitations of the additional local solver. The effect on a table entry can be read directly in the **miss_lower_db** column, which subtracts the physical upper endpoint from the local estimate and clips negative differences to zero.

[The projected step](ridge_refine.py) first finds ratio and floor weights with a unit-metric working set. Let $Q$ span the normals to equal changes of active ratios and zero changes of the binding powers. With $\Pi=I-QQ^T$, the curvature for the second subproblem is $\Pi H\Pi+QQ^T$. Projection leaves $H$ unchanged on the common tangent and separates it from large curvature in the normal space. Eigenvalue clipping then supplies a positive metric. The active set for the second subproblem can change. We check the physical minimum after backtracking and normal recovery, and re-evaluate the final gradient using unit-metric weights. The initial and final continuous intervals are independent of the step model.

[The finer angular search](fine_peaks.py) interpolates **complex voltage** on the centered aperture. Twelve local nodes in each coordinate map the coarse probes to a $481\times241$ mesh. Each boundary receives 1,921 points along the corresponding full angular axis, restricted to its segment. Independent angular witnesses remain available as starts. The finer mesh and [one-coordinate starts](ridge_search.py) propose candidates only. The exact array field is used to relocate and rank them. Only the separate subdivision bounds the resulting continuous ratio.

[The tracking pass](tracking.py) retains moving witnesses between successive phase steps. It compares interpolated crests in neighboring slices to expose tilted peaks. It also tests a trial step's limiting direction back at the unchanged phases. If that direction reveals a larger rival, the pass adds it permanently, keeps the current feasible phases and solves the expanded local problem. The archived **adjustments** report any resulting decrease in the estimated score. In this procedure monotonic improvement of a local working set does not imply monotonic improvement of the whole continuous sector. Selection uses the independently bounded endpoints.

## Independent first-order evidence

For active weights $\lambda$ on ratios with $\sum\lambda=1$ and multipliers $\beta$ on power floors, define

$$
r=\left\|G^T\lambda+T^T\beta\right\|_2,\qquad
s=\lambda^T(f-m_*)+\beta^Th .
$$

On the grid $m_*$ is the exact scanned minimum. For the moving experiment it is the continuous lower endpoint converted to natural log units. The latter choice charges the angular uncertainty to the complementarity test. We report a first-order pass for $r<10^{-5}$ and $s<10^{-6}$ with $s\ge-10^{-8}$ and feasible powers. These are numerical stationarity diagnostics for fixed offsets. They do not certify a maximum or a globally optimal schedule.

For the linear-ratio formulation set $b=(\sum_j\lambda_j\exp(-f_j))^{-1}$. The ratio weights become $b\lambda_j\exp(-f_j)$ and the log-power multipliers become $b\beta$. The residual norm scales by $b$. The linear slack uses the transformed weights on $\exp(f_j)-\exp(m_*)$ and adds $b\beta^Th$. We retain both unit systems under the same absolute test levels. Large ratios can magnify small phase or angular errors. **slack_lower** and **linear_slack_lower** give the values at the upper endpoint of the log-ratio or linear-ratio interval, respectively. The ordinary slack columns use the conservative lower endpoint of the objective. The difference reflects angular enclosure uncertainty.

[The independent checker](peak_check.py) reconstructs the field from the two complex layers, evaluates both complete meshes, rebuilds active derivatives and checks each layer with central finite differences. The [MATLAB audit](check_peaks.m) rebuilds both scans, the same-slot interference, all archived active gradients and the enclosure witnesses. Python performs the angular subdivision. The MATLAB audit checks the sampled voltage, reported upper voltage and interval conversion. It does not repeat the angular subdivision.

## From a moving set of rivals to a stationary candidate

[Local sequential quadratic programming](active_polish.py) continues the current stationary angular branches between full searches. The search metric uses the projected negative Hessian described above. A common spectral shift makes its smallest eigenvalue at least $2\times10^{-7}$. The shift is increased by scalar bisection when the resulting unconstrained step exceeds the current radius. A second inequality-constrained quadratic solve can change the active set. Its direction is clipped at that radius. A full prediction combines the least linearized log ratio with the weighted second-order term.

For each proposed displacement, the code restores the echo floors, recomputes the local peaks and allows up to three further corrections. Each correction solves a proximal subproblem at the displaced point using **all** nearby rivals and the nine floors. A correction larger than 65% of the proposed step triggers backtracking. An accepted local gain must reach at least 4% of the predicted gain. A fresh angular search is required periodically, on large movement, after a failed step and before a residual stop. The saved endpoint is the best broadly searched checkpoint. The index and the trace remain available. In particular, the last attempted phase update need not be the retained design.

A lesson from the analytic start is that even frequent full searches can expose a drop **after** an accepted local step. In [the first local run](flooranalytic-local.json), all 1,000 proposals were accepted by the local model. The run retained iteration 14. There were 505 downward revisions, including changes on broad checks. The retained point failed the phase-stationarity test. This is a failure mode of our continuation algorithm. It is separate from any issue in the author's implementation.

[The safeguarded variant](safeguarded_sqp.py) requires a broad angular search on every proposed update before changing the phases. A newly found dominant direction is checked at the previous phases too. If the previous working set missed it, the direction is promoted, the phases stay unchanged and the model is rebuilt. A gain below 4% of the local estimate rejects the proposal. The next local search starts from the competing directions as well. The counters distinguish accepted moves, exchanges, model resets and rejected proposals. A broad search is still a candidate finder. The independently subdivided angular intervals decide how much improvement is supported by the final phases.

[Active-equation polishing](equalize.py) begins when a protected candidate already has a small gradient and slack on its working set. It solves the coupled first-order equations for phases, the common active level and positive multipliers. A competing inequality can enter the set. A candidate multiplier violating nonnegativity can leave. The method removes the first-layer common phase degree of freedom and limits a Newton move to 0.08 radians in joint norm. It retains the previous record even if the polish succeeds. A final pass requires independent power, angle and derivative checks.

The **critical** block describes the projected negative Hessian for the selected angular branches. Its subspace annihilates the gradients with positive multipliers and removes the common phase. Positive eigenvalues there are supporting curvature evidence only. Additional or coalescent angular extrema can change this working model. The [separate upper bounds](LOCAL_BOUND.md) use fixed admissible rivals and control actual feasible improvements throughout a phase ball, allowing the true worst directions to move arbitrarily.

## Reading the primary protected design

The primary comparison fixes offsets $(18,0,1,20,4,8,23,9,10)$ from the [SINR 851 start](../contrast/path-sinr-851-70-2.json). The [final shared phase pair](floor851-fixed.json) has 181 positive ratio multipliers and eight positive echo-floor multipliers. Its active equations needed one Newton update from [the local endpoint](floor851-local.json). The reduced space has dimension 467 and the smallest eigenvalue of the projected negative Hessian is approximately 0.000256. The values in [the summary](summary.csv) use independently reconstructed gradients.

The first target at azimuth $0^\circ$, polar angle $30^\circ$ has power 11.17158 against its initial 8.59596, a gain of about 30%. The other eight powers match their individual floors within numerical precision. Target 8, at azimuth $45^\circ$, polar angle $70^\circ$ and zero-based slot 9, has both the minimum desired power of 4.025007 and the minimum SINR of 6.003158 dB over **all nine** displacements. These minima are evaluated separately. Power is in units of noise power. The SINR includes noise and eight same-slot interfering echoes. The same target has index 7 in [the numerical table](targets.csv).

The broader angular calculation and the [tighter numerical check](TIGHT_BOUND.md) apply to this same phase pair. The coarser result's linear-ratio slack upper endpoint, about 0.001183, is retained as **standard_linear_slack**. That number alone cannot decide whether the actual linear slack meets a $10^{-6}$ test. The angular uncertainty is much larger than the requested tolerance in that unit system. The narrower calculation supplies a separate conservative estimate. Both remain upper estimates derived from enclosures of the fixed design.

## Controlled test of the angular grid

[The finite-scan control](mesh_control.py) starts at exactly the protected 851 phase pair. It keeps all nine positions, the unit circle for each coefficient, the main-lobe exclusions, and the **nine original** signal thresholds from the starting SINR 851 design. In particular, the extra power gained at the first target is free to change. Only the objective used for the additional search is restricted to the 60 × 60 grid and the other target directions.

The algorithm uses the same inequality subproblem and nonlinear floor recovery as the protected continuous search. It takes the Hessian at fixed grid directions. A failed curvature proposal gets a unit-metric fallback. The finite minimum is recomputed on **every** scan direction at each attempted displacement. Any active-equation polish uses these same discrete inequalities. Neither the 121 × 121 scan nor continuous subdivision informs a phase update.

[The paired table](mesh-contrast.csv) compares the starting and returned phases. The first row compares minima over the nine targets, so the limiting target can change. Each following row compares one unchanged target and offset. A change in the continuous score belongs to $[L_1-U_0,U_1-L_0]$ for the two fixed-design intervals $[L_i,U_i]$. [The chart](mesh-change.svg) displays the lower estimate and the two directly evaluated scan changes.

The control receives an extra tuning budget. It is excluded from the main design selection because its optimization domain differs. A small discrete KKT residual concerns that domain alone. Even a strict pointwise grid improvement does not establish improved performance between the sampled rays. In a 121-point polar or azimuth scan, the guard boundary may be represented exactly and excluded by the strict exterior test. Its one-sided limiting value remains relevant for continuous performance.

## Selecting and auditing the endpoints

For each continuous protected schedule the selected endpoint maximizes its certified lower score among recorded stages. When multiple endpoints pass the log first-order check and lie within $10^{-8}$ dB of the best lower score, the smaller independently measured gradient resolves the tie. The unprotected finite design is ranked by its finite objective. The additional 851 grid-only control is kept separate. Its table uses the highest 60 × 60 result, breaking $10^{-8}$ dB ties by the smaller gradient.

The two input controls, the earlier exchange solution and the unprotected analytic moving-peak pilot have their own rows. The flag **selected** identifies the representative of a method and schedule. It does not imply stationarity or equal computation budgets. [The read-only verifier](verify_peaks.py) checks which phase pair the main comparison uses and that the extra finite-grid experiment cannot replace it.
