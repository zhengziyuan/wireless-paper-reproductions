# What the experiments establish

The [combined figure set](../isac-kkt/receiving/final/README.md) and [corresponding table](../isac-kkt/receiving/final/coordinates.csv) include the later search at the receiving settings. The [first reuse](REVISED.md) isolates the earlier same-channel candidate comparison described below. The principal **algorithm comparisons** here use independent optimizations, before candidate sharing. The performance sweeps average all 100 channels. A saved numerical result, a new optimization on matched dimensions and an exact solution to a subproblem are different levels of evidence.

## Rotation changes both communication and sensing

At the directional 30 dBm setting the two rotatable arrays give a mean utility advantage of **2.160** over a rotating BS with a fixed-pose RIS. The paired standard error is 0.335. Of the 100 individual channel comparisons, 59 favor the joint solution, 12 favor the BS-only rotation solution, and 29 agree within 10⁻⁸. Keeping the inferior independent returns prevents the finite-budget solver from inheriting an ordering by construction. The [paired table](paired.csv) gives the same comparison on every ordinary axis.

| Baseline | Mean utility gain | Paired SE | Higher / lower, out of 100 | Rate difference | NMSE difference |
|---|---:|---:|---:|---:|---:|
| Rotating BS, fixed RIS | 2.160 | 0.335 | 59 / 12 | 1.071 | −0.109 |
| Rotating BS, no surface | 3.810 | 0.381 | 62 / 3 | 0.949 | −0.286 |
| Fixed BS, rotating RIS | 4.192 | 0.456 | 86 / 14 | 3.799 | −0.039 |
| Both fixed | 6.939 | 0.440 | 95 / 5 | 4.704 | −0.223 |
| Fixed BS, no surface | 8.381 | 0.417 | 99 / 1 | 4.708 | −0.367 |

The signs describe the jointly rotatable design minus the baseline. Lower pattern error is better. These errors quantify variation across paired draws in one configuration. They do not cover model uncertainty or selection over the many axes.

A physical mechanism is visible in the [bridge checks](controls/control-000.json). At b = 2, 30 dBm, only 47 of the 100 initial poses have a nonzero BS–RIS channel. Jointly rotating both arrays opens the bridge for 26 previously blocked channels and closes it for nine previously unblocked ones, ending with 64. With only the RIS free the bridge opens on 26 additional channels and ends with 73. The latter has a lower mean utility despite more nonzero bridges. Direct-channel strength, interference and the pattern matter even when a bridge exists.

## Which trends are retained?

| Sweep and panels | Selected endpoints of the jointly rotatable family | Interpretation |
|---|---|---|
| 26 → 34 dBm, b = 0, Figs. 2, 4, 6 | Utility 2.011 → 6.580. Rate 6.583 → 11.435. NMSE 0.457 → 0.486 | Extra power raises the communication contribution. Pattern error can rise under a weighted objective |
| 26 → 34 dBm, b = 2, Figs. 3, 5, 7 | Utility 1.739 → 6.593. Rate 7.646 → 12.587. NMSE 0.591 → 0.599 | The utility trend survives a change in gain exponent |
| 4 → 8 antennas, Figs. 8–10 | Utility 5.056 → 9.108. Rate 11.027 → 13.972. NMSE 0.597 → 0.486 | Larger apertures help this example. The [matched control](charts/matched.svg) addresses stream alignment |
| 2 → 6 users, Figs. 11–13 | Utility 5.853 → 13.979. Rate 11.291 → 19.859. NMSE 0.544 → 0.588 | The sum-rate objective does not enforce a positive rate for every user |
| BS 0° → 45° → 90° with RIS ±90°, Figs. 14–16 | Utility −0.212 → 3.036 → 3.979 | The first 45 degrees contribute more to this path than the next 45 |
| ρ = 0.1 → 1,000, Fig. 17 | Rate 10.883 → 3.392. NMSE 0.964 → 0.291 | More weight on sensing trades communication for improved pattern fidelity |

All rate entries are in bit/s/Hz. The [gallery](GALLERY.md) shows every interior point, including local reversals. In the RIS-only rotation scan, for example, the mean utility changes from −0.193 at 81° to −0.212 at 90°. A larger feasible set need not improve every finite-budget local search.

## Distinguishing an archived match from a new solve

The first 100 rows of a saved 200-row study match **15 of 15** reading bands for the fixed-array line in Figs. 8–10. These are numerical archive checks. The recalculated independent solver matches **0 of 558** scalar ordinates to the very narrow plot-reading band across Figs. 2–16. That comparison tests literal graphical agreement. It is not a test of whether average performance changes are statistically significant.

| Figures | Utility MAE | Rate MAE | NMSE MAE |
|---|---:|---:|---:|
| 2, 4, 6 | 4.204 | 2.225 | 0.239 |
| 3, 5, 7 | 1.138 | 1.032 | 0.099 |
| 8–10 | 5.083 | 2.940 | 0.244 |
| 11–13 | 1.090 | 1.171 | 0.099 |
| 14–16 | 0.968 | 0.988 | 0.075 |

MAE is mean absolute error against the v2 coordinates across all plotted schemes and settings of the respective panel, including where a baseline convention changes. The [complete band tests](agreement.json) also cover the alternating-only and shared-candidate scores.

The largest differences occur in the two b = 0 families. For example, the fixed four-antenna aperture has archived mean utility 5.586. Using the corrected solver but keeping the two-sided gain gives 6.096. Enforcing the explicit front-side condition gives 1.877. This separates the large effect of the visibility convention from the solver change on this input. It does not identify the exact settings of every historical panel.

![Comparison of historical and new aperture means](charts/archive.svg)

## Optimization budgets

The 390 primary settings represent 39,000 input–design pairs. Another 60 two-sided settings bring the main score tables to 45,000. The two stopping rules have separate counts.

| Returns | All | Alternating objective stop | Joint objective stop | Joint cap without stop | Earlier joint stall |
|---|---:|---:|---:|---:|---:|
| Explicit visible side | 39,000 | 8,421 | 36,851 | 1,660 | 489 |
| Two-sided b = 0 | 6,000 | 274 | 5,567 | 433 | 0 |
| Together | 45,000 | 8,695 | 42,418 | 2,093 | 489 |

The reported 12-pass alternating profile is a computational budget, followed by joint improvement. The alternating objective did not settle within 12 cycles on most inputs. The joint objective test is more often satisfied. The median scaled beam, phase and projected rotation residuals over the primary family were 0.01137, 0 and 0.01013. The maximum rotation residual was approximately 969. A small objective change is insufficient evidence of joint stationarity, especially at tight visibility constraints, high sensing weights or restricted steps.

Four entries in these main score tables have a recorded coordinate safeguard. The solver retained the exact alternating solution after three rejected searches at setting IDs 264–266, seed 36, and ID 318, seed 52. The [regression notes](METHOD.md) explain why the original physical state, even after no move, needs an explicit check.

## Link, angle and random-stream controls

**The meaning of a missing surface matters.** At b = 2 and 30 dBm, allowing both existing poses to rotate and setting only the RIS–user taps to zero gives utility 2.513. Removing the surface altogether gives 0.169. The paired difference is 2.344 with standard error 0.324. The user-side operation still lets reflected energy help shape sensing. The full two-way model gives 3.979. With both poses fixed, the three utilities in the same order are −2.612, −4.402 and −2.959. Keeping the full reflected link does not guarantee a better independent return on every configuration.

At b = 0 the difference is also large. The rotating tap-only baseline gives 3.176 under the paper's half-space rule, compared with −0.202 when the surface is absent. The two-sided variant with only user taps off gives 8.852. The [complete control](gates.json) preserves all three interpretations without silently exchanging baseline labels.

![Full, user-off and physically absent surfaces](charts/user-taps.svg)

**When both limits equal r**, the recovered 30 dBm setup gives utilities −2.959, 2.215 and 3.979 at 0°, 45° and 90°. At 45° the six-path legend also contains a different experiment with the BS at ±45° and RIS at ±90°. That point gives 3.036. The [common-limit table](equal.json) uses the existing terminal record whenever it describes exactly the same mechanical box.

**Channel matching affects the absolute means.** Under the original draw order an M × K matrix is drawn before the channel. Matching the existing paths to those of the largest array changes the joint utility at M = 4 from 5.056 to 5.929. The M = 8 endpoint is 9.108 under either definition. Similarly the matched user experiment starts at 6.455 for two users and ends at 13.979 for six. The increasing average trend of the joint design remains present.

With matched user prefixes, assigning zero power to each additional data stream preserves every existing user's received signal and all sensing powers. This is feasible because the model has no minimum-rate constraints. At six users, 47 of the 100 joint designs are outperformed by at least one such extended lower-user design. Including these feasible witnesses raises the sample mean from 13.979 to 15.102. This check identifies remaining local-search headroom. A system requiring per-user service guarantees would need a different comparison.

## Sharing designs across compatible settings

Each of the 45,000 independent returns remains available. The [source table](selection/) records 17,165 transfers to other settings, including 4,169 power rescalings. All use compatible geometry, dimensions, visibility and surface presence within a channel. The procedure can compare a design optimized under a different weight or tighter angle range. The additional search effort needs to be considered when comparing with a single local run.

| ρ at 30 dBm, both arrays rotate | Independent rate | Independent NMSE | Shared rate | Shared NMSE |
|---:|---:|---:|---:|---:|
| 0.1 | 10.883 | 0.964 | 11.167 | 0.910 |
| 1 | 10.832 | 0.858 | 11.064 | 0.744 |
| 10 | 10.025 | 0.605 | 9.076 | 0.238 |
| 100 | 5.560 | 0.351 | 6.421 | 0.118 |
| 1,000 | 3.392 | 0.291 | 5.250 | 0.114 |

At ρ = 10 the shared candidate raises utility from 3.979 to 6.697 while lowering rate. The selection rule maximizes the weighted objective. The ordering of the shared rate–NMSE frontier follows from the finite candidate comparison. It does not certify a globally optimal frontier.

![Independent and shared designs at all 37 weights](charts/reuse-17.svg)

## What an extra budget buys

The [fixed-scale control](frozen.py) preserves the paper's block order, uses a conservative curvature and holds ι fixed for an entire cycle. Both alternating runs allow 12 cycles. The main implementation also screens geometric starting points, updates ι more often and checks a local beam majorizer. The comparison below measures their combined effect. The two subsequent columns show the return after the standard joint stage and an additional, stricter restart on **all** 100 inputs.

| 30 dBm scheme | Initial | Fixed-scale AO | Revised AO | Joint | Stricter restart |
|---|---:|---:|---:|---:|---:|
| Both rotate, b = 0 | −9.155 | −0.390 | 3.964 | 4.293 | 4.343 |
| Both rotate, b = 2 | −9.634 | −0.443 | 3.151 | 3.979 | 4.088 |
| Rotating BS, fixed RIS, b = 2 | −9.634 | −1.115 | 1.229 | 1.820 | 1.878 |
| Rotating BS, absent RIS, b = 2 | −9.639 | −2.004 | −0.194 | 0.169 | 0.171 |
| Fixed BS, rotating RIS, b = 2 | −9.634 | −3.073 | −0.631 | −0.212 | −0.176 |
| Both fixed, b = 2 | −9.634 | −3.845 | −3.197 | −2.959 | −2.892 |
| Fixed BS, absent RIS, b = 2 | −9.639 | −4.542 | −4.410 | −4.402 | −4.402 |

![Alternating and joint utility histories for the same channels](charts/progress.svg)

At the b = 2 joint-rotation point, 76 of 100 met the original objective stop. After restarting all 100 with the stricter rule, 94 met that rule. The mean utility gain was 0.109 with paired SE 0.078. Fourteen gains exceeded 0.01 and the largest was 7.357. The 76 that had originally passed still gained 0.099 on average, versus 0.138 for the earlier 24 misses. Small changes at the end of a local search can conceal a larger gain available with a fresh search direction.

The [18-setting control](budgets/) uses a fixed extra allowance of 720 steps with six relative changes below 10⁻⁸. With six users, joint-rotation utility rose from 13.979 to 14.150 and 33 channels gained over 0.01. At ρ = 1,000, mean utility rose from −287.936 to −283.319. The largest single increase was 446.256. A unit change in NMSE carries 1,000 utility units there. Comparing raw objective gains across different weights can therefore mislead.

## Separating the effects of starting points and coefficients

**Ordinary versus screened starts.** Holding the subsequent block and joint procedures fixed, enabling the geometric candidate screen raises the directional joint-rotation mean from 2.768 to 3.979. The paired gain is 1.211 with SE 0.437. Of the 100 independent returns, 61 improve and 39 decline. At b = 0 the corresponding gain is 2.283 with SE 0.428. These comparisons isolate the extra candidate screen, including its extra cost. Neither experiment discards a channel when a bridge is initially blocked.

The screen maximizes the starting score. It cannot guarantee which design has the best local endpoint. For the fixed BS and fixed RIS at b = 2, the ordinary start gives −2.632 while the screened start gives −2.959. The change is −0.327 with SE 0.140. The [individual trials](checks/) include all 100 returns under each of the 17 ordinary-start controls.

**Historical W terms compared at equal budgets.** The table shows mean utility on the five **fixed** BS and RIS cases. The first column after M is the archived numerical mean. The next two are separate trials with the same initialization, 32-cycle limit, 50 beam updates per pass and 16 phase steps. Both use the two-sided gain. The last two are the revised solver, first with historical visibility and then with the front-only physical convention.

| M | Archived | Old terms | Corrected terms | Revised, two sides | Revised, one side |
|---:|---:|---:|---:|---:|---:|
| 4 | 5.586 | 5.923 | 5.856 | 6.096 | 1.877 |
| 5 | 6.774 | 6.722 | 6.697 | 7.009 | 3.387 |
| 6 | 8.089 | 7.658 | 7.729 | 7.927 | 4.044 |
| 7 | 9.069 | 9.140 | 9.176 | 9.302 | 4.428 |
| 8 | 9.701 | 9.949 | 9.937 | 10.076 | 4.855 |

![Controlled comparisons at the five recovered apertures](charts/legacy.svg)

Changing both W terms moves these five finite-budget averages by at most 0.072 in absolute value, with gains at two sizes. The derivative and first-block checks support the corrections. They do not imply that the corrected trajectory wins every comparison in a nonconvex experiment with block rejection. Under the revised solver the choice of angular support and gain law has a much larger effect here. Complete tool-specific search paths, per-channel final matrices and stopping histories for the archive are unavailable. Only the archived means themselves establish the 15 matching readings.

## What happened on every earlier missed stop?

The original 39,000 primary returns included 2,149 that missed the four-change target. Repeating the joint stage **once** on precisely those inputs, with a fresh search history, 36 line-search trials and a 720-step limit, produced **1,881 additional objective stops**. The original success fraction was 36,851/39,000 (94.49%). Counting a successful extension brings that to 38,732/39,000 (99.31%). The remaining 268 still have finite physical designs. The archive preserves both the original state classification and the outcome of each additional pass.

![Bounded extensions and the effect on the six directional means](charts/extension.svg)

The [four coordinate safeguards](restart/guard-260.json) reappeared in the additional pass. These cases again used the original admissible physical state with no new accepted step. The guard does not convert such a return into a successful objective stop. A larger search allowance alone cannot resolve every near-zero-overlap endpoint.

| Initial outcome | Retried | Additional stops | Reached 720 steps | Stalled | Gain over 0.01 |
|---|---:|---:|---:|---:|---:|
| Cap at 360 | 1,660 | 1,631 | 29 | 0 | 794 |
| Earlier stall | 489 | 250 | 0 | 239 | 13 |
| Total | 2,149 | 1,881 | 29 | 239 | 807 |

The median gain over all 2,149 extensions was 0.00303. At 30 dBm and b = 2, the jointly rotatable design moved from 3.979 to 4.010 when only the 24 missed stops were extended. Twenty-three met the criterion. The mean over all 100 channels was 4.088 under the separate, stricter continuation offered to **every** initial outcome. The approaches ask different questions about the original budget.

## Why do the 558 fresh values differ from the old readings?

There is no unique decomposition from the figures alone. The [per-point comparisons](interventions.csv) keep a common reference and change one specified feature or combination at a time. In the table below, “Earlier gain” reoptimizes for two-sided b = 0. “User off” reoptimizes the no-surface baseline while retaining the sensing bridge. “Both” applies those two conventions together. The b = 2 gain law stays the same. “Extended” uses only the additional passes above. Each entry is a mean **absolute** ordinate error over a full panel, so differences among columns need not add.

| Fig. | Quantity | Primary | Earlier gain | User off | Both | Extended |
|---|---|---:|---:|---:|---:|---:|
| 2 | Utility | 4.204 | 1.583 | 3.169 | 0.668 | 4.204 |
| 3 | Utility | 1.138 | 1.138 | 1.177 | 1.177 | 1.142 |
| 4 | Rate | 2.225 | 0.244 | 2.225 | 0.227 | 2.225 |
| 5 | Rate | 1.032 | 1.032 | 0.997 | 0.997 | 1.033 |
| 6 | NMSE | 0.239 | 0.160 | 0.172 | 0.057 | 0.239 |
| 7 | NMSE | 0.099 | 0.099 | 0.041 | 0.041 | 0.099 |
| 8 | Utility | 5.083 | 1.764 | 4.038 | 1.272 | 5.083 |
| 9 | Rate | 2.940 | 0.730 | 2.916 | 0.723 | 2.940 |
| 10 | NMSE | 0.244 | 0.162 | 0.173 | 0.063 | 0.244 |
| 11 | Utility | 1.090 | 1.090 | 1.261 | 1.261 | 1.107 |
| 12 | Rate | 1.171 | 1.171 | 1.167 | 1.167 | 1.175 |
| 13 | NMSE | 0.099 | 0.099 | 0.049 | 0.049 | 0.099 |
| 14 | Utility | 0.968 | 0.968 | 1.010 | 1.010 | 0.970 |
| 15 | Rate | 0.988 | 0.988 | 0.974 | 0.974 | 0.989 |
| 16 | NMSE | 0.075 | 0.075 | 0.043 | 0.043 | 0.075 |

The two conventions matter most in the b = 0 sweeps. Retaining sensing reflection in the nominal no-RIS baseline also reduces the mean NMSE discrepancy in the directional panels. Some utility discrepancies increase. Extending every missed stop barely changes these comparisons. These patterns constrain the interpretation of the historical labels. They cannot establish which unarchived run produced a particular line.

**Support versus total gain.** At 30 dBm and b = 0, joint rotation gives 4.293. Keeping the same physical beams, phases and poses, redistributing the power gain over both sides at the same spherical mean gives −2.220. Doubling that isotropic gain to its historical value gives −0.111. Reoptimizing from scratch with this latter response gives 9.291. A new response affects the utility both directly and through the design it favors. Reusing the front-only optimizer's solution for the altered model would miss that distinction.

**Channel scaling.** Replacing the recovered per-tap powers with unit variances, at fixed designs and receiver noise 0.001, changes the directional 30 dBm joint-rotation mean rate from 10.025 to 16.910. NMSE changes from 0.605 to 0.648. The Fig. 5 rate MAE rises from 1.032 to 9.724. In Fig. 2, the utility MAE instead falls from 4.204 to 3.485, while the corresponding Fig. 4 rate MAE increases from 2.225 to 5.540. A smaller utility discrepancy alone would be a poor reason to choose a channel normalization.

**Weights and target scaling.** The archived 1,000 tuples obey U = R − 10 NMSE. So do the new rate, error and utility values with the stated weight at each setting, to within 1.14 × 10⁻¹³. The earlier [figure consistency test](../../strict/validation/rotatable-isac-20261229/curves/README.md) found that 16 of the 66 displayed triplets for the rotation sweep could not simultaneously meet this identity at the stated weight and reading precision. All 120 other triplets passed. A denominator guard in the old scale update would need the preceding scale on 742 of the 39,000 new endpoints. On another 81 the finite optimum would be clipped. These counts identify when the two scale definitions may differ. Reconstructing the unavailable preceding scales or changing the weight to hit a plotted ordinate would conflate the issues.

**Old W updates.** The controlled fixed-aperture comparison rejected 125 whole beam blocks with the archived terms and zero after both corrections. All ten control groups kept full terminal power in the mean, and the scale guard did not activate in these groups. With 32 cycles available, 161 of the 500 old-term controls and 158 of the corrected controls reached their outer objective stop. The [matching archive](historical.json) does not contain comparable inner or outer convergence counters.

## How the implementation was checked

The [MATLAB review](matlab.json) reconstructed 61,000 returned physical designs. A [second review](matlab-extension.json) covered 4,849 supplementary returns. The largest difference over the eight score and feasibility fields was below 1.82 × 10⁻¹² after scaling by the larger of one and the absolute Python value. The largest difference over the three gradient diagnostics was below 5.21 × 10⁻⁹. The two implementations calculate rates, pattern errors and gradients independently.

For the communication and sensing update ablation, a separate [MATLAB solve](beam-matlab.json) reproduced the decreasing-step counts with a maximum absolute difference below 2.38 × 10⁻⁷ in the reported summaries.

**The power subproblem.** The [timing experiment](timing.json) compares 56-step bisection with a Newton iteration on the reciprocal beam norm. Both operated on the same 500 systems after the same eigendecompositions. Over 21 rounds, alternating execution order, median times were 4.743 and 1.274 ms per batch. The largest Frobenius difference between the solutions was below 6.48 × 10⁻¹⁵. The 3.72-fold speed ratio describes this benchmark only. The archived code used different bisection limits and an early exit. Preparing the curvature, diagonalizing, taking phase and rotation steps and evaluating whole experiments are outside the timed interval.

## Do the designs illuminate directions between grid points?

The main objective is defined on 66 directions, two of which are in the target. The [dense-grid check](angular_grid.json) uses one preassigned input and evaluates the physical designs on the continuous azimuth and elevation domain. The integration uses solid angle and the original target rectangles. The same designs are used at both quadrature orders. No beam, phase or rotation is reoptimized for this additional criterion.

| Directional case, first channel | Discrete NMSE | Solid-angle NMSE |
|---|---:|---:|
| Both rotate, ρ = 0.1 | 0.9426 | 0.9774 |
| Both rotate, ρ = 10 | 0.8433 | 0.9340 |
| Rotating BS, fixed RIS, ρ = 10 | 0.8433 | 0.9340 |
| Rotating BS, absent RIS, ρ = 10 | 0.8433 | 0.9340 |
| Fixed BS, rotating RIS, ρ = 10 | 0.5649 | 0.8433 |
| Both fixed, ρ = 10 | 0.9661 | 0.9670 |
| Fixed BS, absent RIS, ρ = 10 | 0.9661 | 0.9670 |
| Both rotate, ρ = 1,000 | 0.3636 | 0.7408 |

The largest absolute change between the two quadratures was below 1.72 × 10⁻⁹. That is evidence of numerical agreement for these cases. The much larger difference from the discrete error includes a change in both the sample grid and its weighting. Improved response at the two discrete target samples alone need not imply a similarly sized improvement throughout the rectangles. The single-input diagnostic does not establish an average across the other 99 inputs.

## A direct-only consistency check

The [planar projection](coplanar.py) provides a second way to distinguish surface absence from muted user taps. Its unconstrained harmonic coefficients already give a lower bound of 0.83563 on NMSE for the fixed 2 × 2 BS at b = 2, assuming no sensing bridge. With b = 0, this simpler bound is 0.55896 for the visible front side and 0.77948 for the two-sided model.

Eight of 21 archived graphical readings for a fixed BS with the no-RIS label lie below the front-only projection bound. The count becomes 16 of 21 with the earlier b = 0 gain convention, including the unchanged b = 2 cases. When the surface remains a sensing reflector, no reading falls below the corresponding weaker bound in either convention. The [tighter covariance test](../../strict/validation/rotatable-isac-20261229/curves/README.md) used a stronger physical constraint on the front-only model and found 18 direct-only exclusions. These different counts reflect the strengths of the bounds. Neither computation measures what actually happened on a missing trajectory.

## Verification of the corrected exports

The [corrected gallery](REVISED.md) contains 16 stand-alone figures. The offline check rebuilt all 706 coordinates and their SVG files from a directory containing only the two numerical simulation summaries. Each file agreed byte for byte with its released counterpart. MATLAB R2022b independently recomputed the candidate comparison for all 45,000 primary and two-sided rows. The largest per-channel utility gap from the best eligible candidate was zero. The largest difference between the two implementations' selected means was 2.28 × 10⁻¹³ or less.

The compact native check also reproduced the 1,000 generator rows and verified the first design at each of 450 configurations. Testing four link and gain conventions on the first channel at 390 primary configurations gave a maximum scaled difference below 4.79 × 10⁻¹³. A new two-channel solve passed the independent MATLAB exchange test.
