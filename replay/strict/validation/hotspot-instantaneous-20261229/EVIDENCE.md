# What the records preserve

## Experimental inputs

All six hotspot users and ten protected users share a 16-feed, 100 W downlink. The 25 unit-modulus coefficients represent 200 by 140 elements each at the 20 dB satellite setting. The ground factor is 0 dB and each protected user requires +3 dB. These are instantaneous channels in the author's chapter. The separate [journal Figure 10 experiment](../hotspot-fig10-grid-20261229/README.md) uses statistical CSI.

[configuration.json](configuration.json) records the numerical model. The source gives user separation limits. The reconstruction places six users around a 10 m radius ring at the origin and uses 50 km feed-center spacing. These coordinates and the 0 dBi ground receive gain are assumptions. The common 400 m path loss is separate from the position-dependent propagation phase. The original reference files determine the comparisons only.

The two implementations use independent streams.

- [Python PCG64 channel model](../hotspot-fig9-20261229/scenario_geometry.py) with [the starting cursor of every realization](pcg64.json). All 1,000 end-state hashes agree with the earlier 12 dB aperture sequence. A shared position in the stream does not make the 12 dB and 20 dB channel gains equal.
- [MATLAB Twister channel model](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/fe8d3b698efec32fbf962f1a4f540d402db2b1c0/strict/hotspot-satcom/strict_hotspot_geometry.m) with [boundary cursors](twister.json). The stream is seeded once. Each realization consumes its channel samples, initial phase and two real Gaussian arrays of shape 26 by 1,000 per allowed AO step, including all unused suffixes up to 200.

Within one language, all methods share the same channel at a given index. The two languages use seed 3309957 in different random number generators. Their stream comparison concerns distributions. Same-state checks always transfer the actual inputs.

## Solver decisions

1. A minimum-power second-order cone problem sets the initial beams. Hotspot SINRs of 0.001 apply to initialization only. The ten protected SINR constraints remain active throughout.
2. AO alternates active beam updates by the quadratic transform (QT) with a phase semidefinite relaxation (SDR). The rounded phase is selected from all 1,000 Gaussian proposals and the incumbent. A proposed solution needs independent physical and numerical checks. See [the derivation](SOLVERS.md).
3. The two-stage method maximizes the phase criterion, equivalently minimizing its negative. Riemannian gradient descent (RGD) uses the original Armijo condition with up to fifty trials. The scalar control evaluates the full matrix factor. The protected-user directions are generally nonorthogonal, so replacing the squared factor by a projector would change the derivative. The resulting phase is fixed during the QT beam loop.
4. The remaining beam loops use the direct channel and the unoptimized random phase respectively. For AO and all three beam-only methods, stop on the first signed improvement divided by the absolute previous objective (floor $10^{-12}$) below $10^{-4}$. Preserve the 200-step limit and the separate $10^{-5}$ monotonicity control. The phase-only threshold is a gradient norm at most $10^{-6}$ with a 5,000-step primary limit.
5. AO20 and AO100 evaluate the actual iterate at the stated budget or the earlier stopped iterate. A budget value makes no claim of stationarity. Figure 2 holds a terminal value horizontally after a real stop, and records the number of trajectories reaching each plotted index. No extra solver steps are counted.

## Old checkpoints and new results

**Python.** The original 353 indices contain 330 returned records, of which five reached the phase limit. Another 23 were interrupted at the phase subproblem. Their failed blocks and retained objective prefixes remain in the evidence. Reconstructing the inputs checks the direct and reflected channels, beams, current phase and random draws. Only the interrupted tails and missing methods were computed. Two early attempts at index 22 encountered a proposal outside the log domain. Their results are excluded. Each successful recovery passes a bound on the complete lifted problem. The largest such gap across the recovery steps was $9.68\times10^{-8}$ or smaller. The original AO20 values at 148 and 334 remain observable but lack saved precoder matrices.

For the 647 new samples (353–999), the solver verifies the active and phase upper bounds, feasibility, randomization and terminal conditions. The first attempt at 353 stopped during the solver pilot. Its preserved initial state is reused, and the incomplete clock is excluded. The 36,709 new active steps have a maximum upper gap below $2.61\times10^{-9}$ bit/s/Hz. Across all 1,000 samples the diagnostic counts are 79,995 solver records and 19,684 precision warnings. The strict numerical tests use the recorded residuals. An accuracy warning stays visible even when those tests pass.

[Example 12](point-12.json) includes a [retained prefix](prefix-12.json) and [separate continuation](recovery-12.json). The [new sample at 353](sample-353.json) supplies a second complete example. Running the optional fresh computation reproduced all twelve saved endpoint sums in this environment, including the warning during the old-style solve. The explicit cursor entry at 354 also produced all six saved values. New solvers or linear algebra libraries can follow different paths.

**Cross-checks.** On Python's inputs, MATLAB recomputes the HU sums and checks the recorded protected SINRs and powers on 6,020 rows, including 20 additional sensitivity records. Precoder matrices exist for 4,038 of those observations. MATLAB re-evaluates their received powers, 690 phase gradients and the 23 first recovered lifted subproblems. Maximum discrepancies were below $5.6\times10^{-11}$ for signal quantities and $4.1\times10^{-15}$ for gradient norms. An early MATLAB summary of the first 25 indices rounded the lift diagnostics to integers. Explicit double precision corrected the summary. The remaining fields agreed with the earlier version. See [native-panels.json](native-panels.json).

The first independent MATLAB channel also has a [historical CVX record](native-case.json). A new solver check reproduced the 35, 3, 14 and 16 active stop counts and 979 RGD steps. All six sums agreed to $7.38\times10^{-7}$ bit/s/Hz or better. The earlier run remains a control. Only one result at index zero contributes to the independent native distribution.

## Record format

| Field | Definition |
|---|---|
| `observations` | AO, two-stage, no RIS, random RIS, AO20, AO100. Each vector contains power, sum rate, six hotspot SINRs and ten protected SINRs. SINRs are linear. |
| `stops` | First four methods in the same order. Each entry stores update count, last signed relative improvement, minimum earlier relative improvement, smallest signed increment before normalization, RGD residual norm and phase iteration count. The last two fields are zero outside two-stage. |
| `checks` | Maximum recorded relative primal violation, maximum QT or SDR violation, warning count and number of subproblems. The budget prefixes overlap the AO trajectory. |
| `flags` | Physical pass, stopping pass, solver-primal pass, bound pass, combined pass including the budget endpoints. |
| `traces` | No RIS, random RIS, AO, two-stage. Initial rate followed by every real active update. |
| `phase` | Initial criterion, terminal criterion and smallest signed increment. |
| `cpu` | Elapsed seconds for no RIS, random RIS, two-stage, its phase, AO and its phase, or null on a recovered record without a complete clock. |
| `artifact` | SHA-256 of the retained worker output for that index. The replay manifest independently covers the public files. |

The `observed-*.json` and `native-*.json` numeric pages use 40 indices per file. The full primary decision stays false if even one original stop is missed. Descriptive plots include every endpoint and do not remove these runs. Longer phase experiments have a separate maximum of 100,000 iterations without changing the gradient threshold or replacing the original decision. At Python index 41 an independent two-language extension is counted only in the additional controls.

## Reading the source graphs

The [axis calibrations and curve centers](source_marks.py) and [user CDF readings](user_marks.py) retain legend assignments, pixel support and the hashes of eleven original rasters. The original figures are excluded from this distribution. The software checks numerical comparisons from the [released coordinates](reference.json) and [per-user readings](user-readings.json). Pixel intervals describe reading resolution. They have no statistical confidence level.

- Figure 2 uses the three mean trajectories at seven visible iterations, with initialization at zero. Figure 3 keeps the chapter CPU readings, earlier elapsed times and current elapsed times in distinct groups. The two-stage timer includes the phase and subsequent beam loop. The AO timer includes the alternating updates, with phase time also reported separately. Solver initialization, model generation, process startup and file writing have different boundaries. The current environment is Windows on an Intel Core i7-10700, Python 3.12.16 with NumPy 2.3.5, SciPy 1.18.1, CVXPY 1.9.3 and Clarabel 0.11.1, and MATLAB R2022b with `-singleCompThread`. These timings cannot be substituted for the author's CPU times.
- Figures 4b and 5 use the same six-user, 20 dB inputs. The empirical quantile is the smallest value with cumulative mass at least $p$. All endpoint distributions use all 1,000 samples. Figure 6 includes 30 bar readings. A separate check compares labels rounded to two decimal places.
- Figure 7 pools the six users per sample. Its four curves include the stopped AO trajectory. The files name 20 dB for 7a and 10 dB for 7b. The subcaptions reverse those labels. Both comparisons are retained, without selecting the one with a smaller error. A clipped reading on the left axis is compared with the six-pixel neighborhood of zero. The vertical marker at $\log_2(3)$ is a rate reference. No additional 3 dB requirement was imposed on the six hotspot users.
- The two Figure 8 panels have different endpoints on their Rician axes. The final single-user legend repeats AO20. Interpreting it as AO100 comes from the section context. The [released readings](reference.json) have [per-setting checks](axes/README.md). The complete optimizer sweeps remain open.
- Figure 9 uses 12 dB and fixes the phase-center geometry while scaling the area. Its [original numerical evidence](../hotspot-fig9-20261229/EVIDENCE.md) and the [bounds for seven apertures](BOUNDS.md) answer different questions.
