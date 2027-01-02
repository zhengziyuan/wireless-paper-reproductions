# Instantaneous CSI on recovered layouts

[中文结果与图表](INSTANT.md) · [Channel generator](channel.py) · [Power and SINR](instant_solver.py) · [Tests](test_instant.py) · [Archived trajectories](HISTORY.md)

**先区分三类问题。** 历史记录回答旧图怎样得到。这里的配对实验用相同信道和随机初相位比较策略，并保留每个终点。另一个实验把天线和接收机布局与正文的物理量组合，单独分析功率、带宽、阵面大小、用户分布等假设。历史文件没有保留一个可直接重放所有图的统一随机流。

## Coordinates and units

[The numerical input](instant-inputs.json) contains 20 layouts. The array has 16 feeds, spaced 0.2 m apart in a square at altitude 550 km. The nominal boresight is straight down. The surface centre is at $(8400,0,0)$ m. The total number of receivers remains 16. The first $K$ are protected. The remaining $U=16-K$ form the hotspot. A different $U$ can change both sets of coordinates. The archive contains a relatively wide hotspot as well as a compact cluster.

For a receiver or surface cell at distance $d$ and off-axis angle $\alpha$ from the feed, set $z=\pi D\sin(\alpha)/\lambda$. We use the recovered voltage convention

$$
\ell=\frac{\lambda}{4\pi d}\sqrt{\frac{G_R}{k_B B T}}
\left(\frac{J_1(z)}{2z}+\frac{36J_3(z)}{z^3}\right).
$$

Here $D=0.5$ m, $\lambda=0.025$ m, $k_B=1.380649\times10^{-23}$ J/K and $T=235.3$ K. $G_R=10^6$ is linear, $B=500$ MHz, $P=25$ W and the receiver noise after normalization equals one. The protected SINR target is exactly 2 in linear units, about 3.0103 dB. With $X$ a circular complex normal of mean power one, each direct or feed-to-surface channel is

$$
\ell\left(\sqrt{\frac{\kappa}{1+\kappa}}e^{-2\pi\mathrm{i}d/\lambda}
+\sqrt{\frac{1}{1+\kappa}}X\right).
$$

The surface-to-user row uses its own distances for propagation phase, a common amplitude $a$ instead of $\ell$ and $\kappa=1$. For direct rows $H$, surface rows $G$ and user rows $B_s$, the effective hotspot rows are $H_{\rm hot}+B_s\,{\rm diag}(e^{\mathrm{i}\theta})G$. There is no surface path to the protected receivers in this model.

| Axis | Input to the recovered-layout experiment |
|---|---|
| 4a | One to six users, $\kappa=15$ linear, or 11.761 dB, and $a=0.2$. |
| 4b | One to six users, $\kappa=99$ linear, or 19.956 dB, and $a=0.2$. |
| 7 | Same compact six-user layout at exactly 10 and 20 dB to test the two labels. |
| 8a | Compact six-user layout with $\kappa=2^i$, $i=0,\ldots,8$. |
| 8b | Single-user layout with $\kappa=2^i$, $i=0,\ldots,7$. No archived instance at $i=3,5$. These are new simulations. |
| 9 | Six users, $\kappa=15$, **20 cells**. Each has $15\times 2i$ elements. The seven settings use $a=i/28$, $i=1,\ldots,7$. |

The two powers of two in each 6 dB interval differ slightly from the decimal dB scale. Figure 9 requires special care. A total of $600i$ elements across all 20 cells differs from $4000i$ elements **per cell**. The seven archive layouts in increasing gain order are 19, 13, 14, 15, 16, 17 and 18. The code checks the recovered centres and the unique gain of each. Comparing these seven values against the paper by ordinal position only identifies sensitivity. On the other axes the archive uses 25 cells.

### What can be recovered from the script parameters?

The [structured parameter record](script-settings.json) comes from 102 selected files, with 72 distinct byte sequences. The 72 simulation entries include 39 settings with 100 alternating cycles and 33 with 20 cycles. All use 2,000 Gaussian candidates for a surface update. None of the scanned entry points explicitly referenced the solver status or reset the random seed. The calling environment could still have set the initial stream. Sampling budgets varied from one to 300 requested channels. These are script settings, not counts of independent realizations actually saved.

The [aperture audit](plate-labels.csv) places the file label, array dimensions, voltage coefficient, matching saved geometry and printed elements per cell in separate columns. At label 3,000, three of the four entries imply 25 × 14 × 12 = 4,200 elements. The fourth gives 20 × 15 × 10 = 3,000 and agrees with the saved matrices. All three distinct saved matrices at this label use the latter geometry. The main 100 W panel counts 20,000 elements **per cell** at the corresponding fifth setting. A separate count sweep instead varies the number of cells.

## Pair each simulation before averaging

Generate 1,000 potential trials at each setting. For each of the direct, feed-to-surface and surface-to-user blocks, start MT19937 at $3309957+100b$ for $b=1,2,3$. Draw two full banks of uniforms in a fixed order and use $\sqrt{-\log u}\exp(2\pi\mathrm{i}v)$. Seed 3310357 supplies the initial uniform angles. We reserve complete arrays for 16 links, 25 cells and six surface users and slice them only after drawing. The independent MATLAB routine [channel_bank.m](channel_bank.m) reproduces this ordering. A random number stream used for channel scattering is never advanced by a solver decision. Keeping a particular index across settings specifies a coupling of the simulation noise. It need not correspond to the same user location.

The 2,000 samples in an archived passive update are Gaussian **rounding candidates within a channel**. Their number is unrelated to the number of independent channels. In the archive the initial phase index is drawn from 0 through 1,000 inclusive, which places extra mass at angle zero. The revised continuous control removes that duplication. A different initial phase therefore does not constitute a pointwise replay of an old run.

[Screening](screen.py) provides a feasible beam and a dual lower bound for the protected-only power. Set the hotspot powers to zero, solve the uplink equalities and reduce the resulting prices by one part per million. The dual constraints are rank-one removals from a positive matrix. The test verifies each scalar slack, then checks every SINR after mapping the full-price solution to the downlink.

Two samples at 8b, $i=7$, require more than 25 W even with the surface off and no power assigned to the hotspot. The smaller dual lower bound exceeds 25.0228 W. We record their zero-based IDs 76 and 526, exclude both for **every** method and keep the denominator 998. The other 37 settings each retain 1,000 trials. The reported average describes admitted channels. To assign zero throughput to a rejected channel, multiply the 8b endpoint by 0.998 and retain the two QoS failures separately.

## Reduce the active beam dimension

Let $h_i$ denote an effective row. If $p_i$ are uplink powers, form

$$
S=I+\sum_i p_i h_i^Hh_i,\quad v_i=S^{-1}h_i^H,\quad
R_{ij}=h_i v_j,\quad f_i=p_i R_{ii}.
$$

Then $f_i=\mathrm{SINR}_i/(1+\mathrm{SINR}_i)$. For any fixed feasible target vector, uplink and downlink minimum sum powers agree. The downlink calculation below checks that correspondence on the returned points. There is no need to exceed a protected target at an optimum of the hotspot sum rate. Excess protected power can be removed while preserving its own constraint. For fixed nonnegative hotspot shares $s$ summing to one, solve for $p_{1:K}$ and $t$ from

$$
f_i=\gamma/(1+\gamma),\quad i\le K,\qquad
p_{K+j}=t s_j,\qquad \sum_{i\le K} p_i+t=P.
$$

Python fixes $v_i$ for one linear power solve, updates the directions and repeats. The code requests an absolute error below $5\times10^{-12}$ on the protected fractions. A cold fallback uses protected-only directions if a warm receiver assignment fails. MATLAB uses [Newton's method](price_channels.m) on the implicit equalities. The two implementations can reach different local solutions.

For the hotspot objective $-\sum_{i>K}\log_2(1-f_i)$, the price Jacobian of the fractions is

$$
\frac{\partial f_i}{\partial p_j}=\delta_{ij}R_{ii}-p_i|R_{ij}|^2.
$$

One transposed linear solve for the equality constraints gives both the reduced share gradient and weights for the angle derivative. At fixed prices,

$$
dR_{ii}=2\,\mathrm{Re}\sum_j(\delta_{ij}-p_jR_{ij})\,dh_j\,v_i.
$$

The derivatives include the movement of the protected prices. The [unit tests](test_instant.py) use independent directional differences and also check the derivative at a fixed downlink.

Normalize $v_i$ to $u_i$, set $F_{ij}=|h_i u_j|^2$ off the diagonal and $F_{ii}=0$. Downlink powers $q$ solve

$$
[\mathrm{diag}(1+F^T p)-\mathrm{diag}(p)F]q=p.
$$

The beam columns are $u_i\sqrt{q_i}$. Summing these equations cancels both cross terms. This provides a power identity and remains well defined at zero shares. All returned designs are evaluated again with their downlink beams, all interference and unit noise. We require an absolute total power error below $10^{-7}$ W, protected SINR shortfall below $10^{-8}$ and sum-rate disagreement below $10^{-7}$ bit/s/Hz.

## What the curves optimize

For a current share vector $s$ and angle vector $\theta$, let $g$ and $d$ denote their respective derivatives. The full-simplex gap is $\max_i g_i-g^Ts$. We require a gap at most $10^{-5}$ and, where angles are free in the rate objective, $\|d\|_2\le 10^{-5}$. These are local first-order checks. Saturating the power and QoS constraints alone is insufficient.

| Name | Algorithm and budget |
|---|---|
| Direct | Remove the surface and optimize shares by projected ascent with spectral step lengths and Armijo backtracking. Cap 600. |
| Random | Fix the shared random angles and apply the same active solver. Cap 600. |
| TwoStage | Optimize the channel geometry criterion below by angular BFGS for at most 500 steps, then optimize shares for at most 600. |
| Trust | Same objective as TwoStage. Optimize the phase problem by a trust region using exact first and second derivatives, then solve for shares. Caps 240 and 600. |
| AO20 and Alternating | Perform one share step and one angle step per cycle, each with its own line search and implicit price solve. Save the 20th and 100th endpoints of this trajectory. |
| Joint | Update angles and shares together by damped step lengths and inverse BFGS with up to 600 steps. Also save steps 20 and 100. |
| Polished | Start Joint from the final Alternating solution on the same channel. Cap 600 additional steps. Keep both results. |

The [joint solver](joint.py) parameterizes $s_i=z_i^2/\|z\|^2$. A small gradient in $z_i$ can be misleading at $z_i=0$. If the transformed gradient is small and the original share gap is excessive, a projected step in $s$ can reactivate that stream. We report the original gap at the return. A two-block method may lag behind the joint method in iteration count and still supply a useful starting point. After a solver stops, later entries in a fixed-width path repeat its last score.

For [TwoStage](phase_design.py), write $A=I-\sum_{i\le K} h_i^H h_i/\|h_i\|^2$ and $C$ for the effective hotspot rows. The phase criterion is

$$
F(\theta)=\|CA\|_F^2-\sum_{u<v}|C_u C_v^H|^2.
$$

$A$ is Hermitian. It need not project onto the exact null space of the protected channels. TwoStage fixes the scale of the gradient test once per start by dividing by the larger of one and the sum of the two nonnegative terms at initialization. Its relative tolerance is $10^{-7}$. The [trust-region comparison](trust_phase.py) requires both the absolute gradient norm and the largest Hessian eigenvalue at most $10^{-6}$. An extra step along a leading eigenvector handles a boundary maximum even when the gradient is orthogonal to that eigenvector. The active stage is checked separately. The two-stage status requires both stages to pass.

### Precision and continuation

The [early native trial](pilot.json) preserves a numerical failure on 25 compact six-user samples. Subtracting $f_i$ from one can lose precision on strong links. The revised MATLAB evaluation obtains the complement from positive noise and interference terms, corrects the inverse solve by its residual and requests at least two Newton iterations. The initial and revised results are retained separately. Native and Python optimizers receive common inputs. The numerical paths of their line searches are independent.

For Direct, Random, Trust, Joint and Polished, [a separate correction](channel_finish.py) takes flagged endpoints on the same draw. It tests a local quadratic step on the current simplex face with angular coordinates when applicable, then a projected alternative. A step without a positive, sufficient rate gain is permitted only if the physical rate decreases by at most $10^{-10}$ and the residual falls by at least 20%. The correction is capped at 40 steps. A physical rate, an iteration budget and a test of stationarity are independent observations. The original population means and status flags remain available.

## Independent 25 W optimization in MATLAB

[All setting and method pairs](native-comparison.csv) · [Aggregate diagnostics](native-summary.json) · [Public MATLAB evaluator](check_channels.m) · [Optimizer](native_study.m)

An independent field reconstruction rechecks all 38,000 input rows including the two infeasible protected-user screens. For 532 representative precoders the largest reported physical check error is below $10^{-11}$. A separate optimization on the 37,998 admitted draws per method produces the following comparisons. Counts in the final two columns use the absolute difference of the two **individual** sum rates, measured in bit/s/Hz.

| Method | Python stops | MATLAB stops | Largest difference of means | At most $10^{-5}$ | Above 0.1 |
|---|---:|---:|---:|---:|---:|
| Direct | 37,998 | 37,998 | < 0.000000001 | 37,998 | 0 |
| Random | 37,998 | 37,998 | < 0.000000001 | 37,998 | 0 |
| Trust | 37,993 | 37,995 | < 0.000000001 | 37,998 | 0 |
| Alternating | 31,181 | 31,181 | 0.0011380 | 36,527 | 4 |
| Joint | 37,991 | 37,998 | 0.0000286 | 37,996 | 0 |
| Polished | 37,995 | 37,998 | 0.0011641 | 37,994 | 3 |

The counts precede the separate corrections. Convergence of two local runs need not imply an identical result. In the Figure 7, 20 dB group, both implementations passed the tests for all 1,000 Polished solutions. A single paired discrepancy reached 1.16412. Reporting only the means would hide it. The MATLAB checks of identical states have a different purpose from this independent optimization. The released numerical comparisons are rebuilt by `python -B native_tables.py`.

## Change the physical assumptions one at a time

The [unit checks](transfer.py) identify an important cancellation. Both $25\times10^6/(500\times10^6)$ and $100\times10^5/(200\times10^6)$ equal 0.05. At common geometry and Rician factor the normalized direct channel in the second convention is half the first one, while the beam amplitudes can double. The resulting received powers agree. This identity does not resolve the ground link or the hotspot locations.

The second experiment uses 100 W, $G_R=10^5$, $B=200$ MHz and $\gamma=10^{0.3}$. Here $G_R$ denotes one combined gain in the normalised link. Historical names differ about its endpoint. Applying an additional 50 dB to the other endpoint would double-count it. This setting retains the recovered protected receivers, feed array and surface centre. A single hotspot user is at $(8000,0,-5)$ m. For two to six users a circle of radius 10 m around that point yields pairwise distances of 10–20 m. The angular origin of the evenly spaced users, the exact panel centres and the common ground-link distance are reconstruction choices. A tilted $5\times5$ array has $200\times20i$ elements per cell at 1 cm pitch. The trial amplitude for cell area $A_s$ is $A_s/(400\lambda)=0.04i$. Its gain uses a common 400 m range. Its phases use the actual distances to the subpanel centres. This is an ideal coherent aperture model. It assumes internal phase compensation within each subpanel and omits finite-aperture angular loss, as well as the phase spread of element paths within that subpanel. A single shared element phase on a real extended plate can produce a different response. Increasing cell area also changes the centre spacing. Panels 4 and 8 use the largest area, with exact 10 and 20 dB for Figure 4 and 3 dB increments for Figure 8. Figure 9 uses 12 dB throughout.

* **Wide** swaps in the recovered dispersed six-user scene for the aperture sweep. It retains the new cell model and its changing centres.
* **Scale** fixes the dispersed coordinates, archived 25-cell centres, Rician factor 15 and archived power convention. Only the amplitude changes as $0.2i/7$.
* **Normalized** compensates the phase-only metric for the voltage convention. On the 100 W layout it doubles $H$ and $G$ before optimizing $F$, then uses the unmodified channels for active beams and rates. Scaling $C$ by two multiplies energy by four and the overlap penalty by sixteen. A positive common scaling of $F$ cannot undo this relative change.

The last Figure 9 point coincides with 8a at 12 dB. The last Scale point coincides with archived-layout 4a at six users. Their generated channels and initial angles are tested for equality. The complete [sweep](physical_sweep.py) uses 35 distinct main configurations, seven Wide inputs and six additional Scale inputs. Each of the 48 configurations admits all 1,000 draws. Effects across scenarios are dependent because the random streams are shared.

## Reimplementing the quadratic transform and the randomization rule

The [preserved algorithm](qt_recovered.py) alternates a constrained downlink beam calculation with a semidefinite relaxation of the unit-modulus phase problem. Each phase update draws 2,000 complex Gaussian vectors with the fitted covariance. Divide by the last coordinate and normalize each coefficient. The incoming phase vector is always included. The [38 individual paths](qt-examples.csv) use draw zero of each recovered setting, a feasible equal-share initialization and 100 full cycles. These traces are a controlled test of the solver. They do not estimate a channel mean.

For auxiliary receiver $a_i$, desired field $y_i$, other received fields $y_{ij}$ and unit noise, the logarithm in the phase step takes the argument

$$
z_i=1+2\operatorname{Re}(\bar a_i y_i)-|a_i|^2(1+\sum_{j\ne i}|y_{ij}|^2).
$$

Writing $z_i=1+b_i$, the original script first computed the difference $b_i$ and required every $b_i>0$. Otherwise it assigned zero to the candidate. The 38 paths here use the mathematically equivalent $z_i>1$ comparison after forming $z_i$. In floating point this can reject a tiny positive difference. The [source-order comparison](qrcontrast/README.md) isolates that effect. A single zero-power user can then make every candidate tie. The actual domain is $z_i>0$. With $0<z_i<1$, the term is a valid negative contribution to the surrogate. The **physical** rate stays nonnegative. Retain all valid candidates, sum their signed logarithms, and compare against the incumbent. Invalid real logarithms are excluded. The incumbent with the optimal scalar receivers attains the actual sum rate. Any improvement in the surrogate lower bound is therefore safe, subject to a final physical receiver check.

* In 3,800 cycles on these reconstructed paths, 91 covariance solutions had more than one retained factor column. Going from 1,000 to 2,000 draws changed the old best score by more than $10^{-7}$ on 18 cycles. The largest gain was 0.00343 bit/s/Hz.
* Keeping the same 2,000 candidates and changing only the domain test improved 273 updates. The maximum immediate gain after recomputing physical rates was 0.4320 bit/s/Hz. This one-step comparison uses the original reconstructed path again at the next cycle. It is different from propagating the new choices forward.
* A failed numerical step triggered another solve of the same subproblem. A bounded least-squares search supplied multipliers after 70 stalls. In 580 passive steps the first two numerical routes did not supply a certificate, so a factor search with a feasible logarithm and a full-cone test was used. The largest reported primal-dual differences were below $6.0\times10^{-8}$ for active steps and $10^{-7}$ for the lifted steps. The latter bound applies before randomization. The largest difference between the relaxed objective and its rounded surrogate was 0.41618 bit/s/Hz.

[The 1,000-channel study](rounding/README.md) propagates the two reconstructed tests ($z_i>1$ and $z_i>0$) on the 100 W, six-hotspot, 20 dB case. It measures the total change across later updates, including the changed beams and subsequent candidate distributions.

Run `python -B qt_check.py` for the retained trajectories and `python -B qt_recovered.py --setting 11 --draw 0` for one fresh solve on the 25 W archive layout.


## Did a stopping flag alter the answer?

[All 123 exceptional states](transfer-refit.csv) · [234 comparisons](transfer-shifts.csv) · [Original channels](transfer-admission.json) · [Three small corrections](phase-corrections.json)

For the 100 W family and its layout and power controls, MATLAB reproduced the admission of all 48,000 input–sample pairs and checked 564 representative beam matrices. The largest discrepancy across those state checks was below $5.0\times10^{-10}$. This is a comparison of identical states. Running both optimizers independently can produce different states.

Of 234 method–setting combinations with explicit tolerance tests, 123 individual returns missed at least one test. We revisited every flagged draw, keeping all original outcomes in the main means. [The first extension](transfer_finish.py) reproduced the starting rates within $10^{-6}$ and brought 120 returns within all applicable tolerances. It changed no method mean by more than 0.00173 bit/s/Hz. The fixed-length alternating trajectories have their own budget and are outside these counts.

For the three remaining phase solves (settings 12 and 31, zero-based), the Hessians of the phase objective were negative definite. An improving Newton step could be too small to detect by subtracting two objective values. To see this, use $C$ for the hotspot channel, $A$ for the fixed coupling penalty and $O$ for the off-diagonal part of $CC^H$. The phase surrogate is

$$
F(C)=\mathrm{tr}(CAC^H)-\tfrac12\|O\|_F^2 .
$$

For angular increment $d$, compute the channel increment $D$ using $\exp(id)-1=-2\sin^2(d/2)+i\sin d$. With $E=\mathrm{off}(CD^H+DC^H+DD^H)$, the exact difference is

$$
2\,\mathrm{Re}\langle CA-OC,D\rangle+\mathrm{Re}\langle DA-OD,D\rangle
-\tfrac12\|E\|_F^2 .
$$

[One further step](phase_finish.py) per case raised this surrogate by $2.7\times10^{-15}$ to $1.37\times10^{-13}$. The angular norms fell from $1.21$–$4.40$ times $10^{-6}$ to below $4.7\times10^{-11}$, with the original $10^{-6}$ test unchanged. Physical sum rates **decreased** by at most $1.03\times10^{-8}$ bit/s/Hz. The phase surrogate and the physical sum rate have different optima. These corrections are available separately from the 120 prior successes and the main measurements.

~~~sh
python -B transfer_audit.py
python -B phase_finish.py
python -B phase_finish.py --solve
~~~


## Distinguishing the positivity rule from arithmetic order

The [direct comparison](qrcontrast/README.md) forms the difference $b$ first as in the earlier program. `qt_recovered.py` and the earlier lifted reconstruction call the shortcut $1+b>1$ `legacy`. These tests agree in real arithmetic. On draw 0 at step 46 a positive difference of about $8.792\times 10^{-17}$ is too small to survive addition to 1 in double precision.

With 1,000 paired draws at 100 W, 20 dB and six hotspot users, the 100-step strict implementation in the original order scores 22.001659 bit/s/Hz. A change of scale for vanishing products gives 22.002771. Admitting the full logarithm domain gives 22.018686. The paired advantage over direct strict selection is 0.017026, with a 95% interval [0.008736, 0.025317]. The much larger 1.941690 improvement in the earlier [affine control](rounding/README.md) includes the change of arithmetic order. It cannot be assigned to the source's positivity rule alone.

The [budget study](continuation/README.md) also separates the role of the first 100 block steps from the subsequent rate of progress. [Smaller residuals](refinement/README.md) explain almost none of the remaining mean gap to a fresh joint solve.
