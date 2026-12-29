# MIS sensing · Figures 3, 5 and 6

[Paper](https://doi.org/10.1109/JSTSP.2026.3681476) · [Start census](summary.json) · [Disjoint categories](classes.json) · [MATLAB cross-check](matlab.json) · [Model and solver history](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/mis-sensing)

**核对结果**　每种语言都保留了 6,000 个起点和每点 30 次外层停止记录。按原始综合判据，Python 有 749 个未通过或未证实，MATLAB 有 720 个。内层达到迭代上限、内层残差未达标和最终 KKT 未通过是不同事件。本次逐项重查发现，Python 有 708 个起点最终 KKT 通过而综合判据未过，其中 671 个有触顶记录，另 37 个只有其他内层失败。将 708 个全部归为触顶会多计 37 个。

**What was checked.** This release reads previously completed optimizations. It classifies 12,000 final residual sets, checks stored stopping and feasibility data and reconstructs three actual terminal states. A second implementation in MATLAB evaluates the same states, including all directions for the two selected designs. The experiment retains the declared interpretation of the reference echo and the corrected solver branch. Agreement with the paper remains open.

## Outcomes over all starts

| Original test or observation | Python | MATLAB |
|---|---:|---:|
| Attempted starts | 6,000 | 6,000 |
| Final projected KKT test passed | 5,959 | 5,956 |
| Combined test passed | 5,251 | 5,280 |
| Failed or unverified | 749 | 720 |
| Final KKT passed, combined test did not | 708 | 676 |
| Cap recorded among nonpasses | 711 | 688 |
| Binary η inequality missed | 32 | 34 |

The next breakdown partitions the nonpasses only. Within the first three rows, the cap and failure counts describe exit types recorded anywhere in a start. They do not identify which iteration caused a particular residual.

| Mutually exclusive classification | Python | MATLAB |
|---|---:|---:|
| At least one inner tolerance missed, cap exits only | 701 | 680 |
| At least one missed, other failure exits only | 37 | 30 |
| At least one missed, both kinds of exit | 10 | 8 |
| All inner tests passed, final KKT missed | 1 | 1 |
| Convergence passed, binary feasibility missed | 0 | 1 |
| Total | **749** | **720** |

**Four instructive records**

- At start 1621 both implementations meet all inner tolerances. Final primal residuals of 3.6338 × 10⁻⁶ and 2.8051 × 10⁻⁶ both exceed 10⁻⁶.
- MATLAB 4736 passes relaxed convergence. The loss after choosing the binary schedule is 1.45284 × 10⁻⁶ relative to η, over the 10⁻⁶ absolute tolerance.
- MATLAB 3072 reaches 4,000 inner entries at outer step 1. Its stored terminal residual there is 0.0072804393 against 0.001. All later inner tests and the final KKT test pass. The combined flag stays false.
- MATLAB 5455 also reaches 4,000 at step 1. Its residual there is 0.0009585782 against 0.001. It passes the combined test. Treating a cap label alone as a failure would misclassify this start.

The last two step numbers and residuals come from the original saved histories, reproduced in [selections.json](selections.json). Earlier [summary-only evidence](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/mis-sensing-fig3-5-6-saved6000-20261019-v1) could only identify the cap count. We still lack the inner vectors needed to reconstruct every trajectory or test every line-search decision.

## Selections and trajectories

The reconstruction selects the largest final η among relaxed-primal-feasible starts. Ties go to the earliest original ID. Python selects 851, MATLAB selects 3072. Their minimum linear binary SINRs are 64.97723 and 65.17457. The maximum over the passing MATLAB subset would be at 2850. It is a diagnostic only. All figures keep 3072.

![Mean and selected values for the 30 outer iterations](curves.svg)

The two left panels use all starts at each step. The two right panels use the actual selected trajectories. The violation statistic is `max(0, max(q))` in each start before averaging. The step-30 means recomputed from individual rows are 45.121821 and 45.250534 for η, and 4.81263 × 10⁻⁶ and 2.94615 × 10⁻⁵ for violation. Earlier mean slots are the archived aggregates. The archive does not establish the authors' exact violation statistic.

![Full-azimuth cuts at the nine target elevations](cuts.svg)

## Physical and numerical definitions

The first surface is 20 × 20 and the second 16 × 16, with 25 one-cell translations and unit padding outside the overlap. Spacing is λ/3, incidence is normal and transmit power is 30 dBm. Targets form a Cartesian product of azimuths 0°, 45°, 90° and elevations 30°, 50°, 70°. For each placement, the echo power is `10^(−73.88/10) |field|⁴`. The denominator contains unit noise and the other eight target echoes. The inverse-watt, single-PRI, gain-one convention is provisional. A processing gain, a new unit conversion or a fitted 20 dB shift has not been inserted.

The relaxed constraints use `q[k] = η − Σᵤ X[k,u] SINR[k,u]`. Binary selection takes the first largest entry of each schedule row. The constrained Lagrangian is `−η + λᵀq`. Python differentiates the individual aperture angles and then the SINR quotient. MATLAB takes a complex adjoint and projects it onto the phase tangent spaces. Both use the simplex projection residual for the schedule. Stationarity uses a strict comparison with the saved final tolerance. Primal, dual and complementarity residuals use ≤ 10⁻⁶. Phase and simplex storage errors use 32 machine epsilons. The stored inner stop instead uses ≤ with the tolerance of each outer step. A local projected KKT test offers no global optimality guarantee.

The independently calculated maps cover 9 × 91 × 361 samples for each selection. Two fields per direction give 1,182,636 comparisons, with maximum absolute differences below 3.7 × 10⁻¹⁵ for normalized gain and 3.0 × 10⁻¹³ for linear SINR. These are same-state comparisons. The two optimizations can end at different local solutions. Matching start IDs gives 4,819 combined passes in both languages, 432 Python-only passes, 461 MATLAB-only passes and 288 nonpasses in both.

## Replay

Use Python 3.12 with the [pinned dependencies](../../../requirements.txt). Run from this directory. The final command requires a new output directory.

```sh
python -B census.py
python -B subgates.py
python -B measure.py
python -B test_sensing.py
python -B profiles.py --arrays --output comparison
```

In MATLAB R2022b, use the same directory. The field routine can also be called without arguments for a stand-alone reconstruction.

```matlab
[report,maps] = mis_sensing_fields('selections.json','comparison');
assert(report.compared == 1182636)
imagesc(-180:180,0:90,squeeze(maps.x3072(1,:,:,2)))
axis xy
xlabel('Azimuth (deg)')
ylabel('Elevation (deg)')
title('Target 1, linear echo SINR')
colorbar
```

The CSV files retain the 12,000 independent final residual records. [The stop details](subgates.json) contain every original nonpass, plus the passing cap exception. [Source counts](source-counts.json) cover 6,000 earlier [Python residual reports](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/MIS-sensing-all6000-saved-state-audit-20261017), 6,000 [native reports](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/mis-sensing-native6000-closed-saved-audit-20261019-v1) and 6,000 matching native execution receipts. Native 377 is a reused earlier computation. The check reads windows of 100 IDs, without a population-wide atomic snapshot. Source digests bind the recorded observations. They cannot recover the private inputs or validate unrecorded gradients.
