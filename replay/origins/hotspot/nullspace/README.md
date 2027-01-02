# Steering through the available spatial dimensions

[中文说明](README-zh.md) · [Matched differences](paired.csv) · [All methods](means.csv) · [Channel geometry](geometry.csv) · [Physical model](../CHANNELS.md)

A surface cannot set the satellite beams directly. Its first stage changes the hotspot channels. Its second stage asks the satellite to deliver power on those channels while meeting the protected links' SINR targets. This study changes just the geometry term in the first stage and measures the resulting **downlink** rates and leakage.

**The trace-matched complement improved the mean hotspot sum rate in 24 of the 25 multi-hotspot settings at each voltage convention.** The improvement exceeded 1.96 paired standard errors in 20 settings at the physical voltage and 23 at the doubled voltage. All ten single-hotspot settings lost rate under both complement methods. For a single hotspot, forcing the projected paths to align can give up substantial received energy in other usable directions.

Here is the full comparison against Original. Counts in the middle columns refer to **settings**. The last column counts individual outcomes passing both local stop checks, out of 35,000 for each policy.

| Phase scale | Energy policy | Higher mean rate | Lower mean overlap | Lower mean spill | Higher rate and lower spill | Passed |
|---|---|---:|---:|---:|---:|---:|
| Trust | Original | — | — | — | — | 34,997 |
| Trust | Null | 18 | 35 | 14 | 5 | 34,658 |
| Trust | Trace | 24 | 35 | 13 | 5 | 34,994 |
| Normalized | Original | — | — | — | — | 34,952 |
| Normalized | Null | 12 | 35 | 15 | 6 | 30,812 |
| Normalized | Trace | 24 | 35 | 15 | 7 | 34,846 |

For example, at six hotspots and 0 dB satellite Rician factor, Trust with Trace went from **45.783 to 46.684 bit/s/Hz** (paired gain 0.901, standard error 0.059). Mean overlap fell from 63.43% to 57.89%. The active solution delivered more power to protected receivers from hotspot beams, rising from 5.921 to 6.103 noise units on average. At one hotspot and 3 dB, Trace reduced that interference by 0.701 noise units and lost 0.627 bit/s/Hz.

These are setting averages. The breakdown by user count is descriptive. The study does not select the better algorithm per draw. Across the 35 equally weighted settings, the Trust–Trace change averaged −0.009 bit/s/Hz and the Normalized–Trace change averaged −0.018. A multi-hotspot rate gain can coexist with a negative overall average, and lower geometric overlap alone does not establish lower received interference.

[Original](../phase_design.py) denotes the unmodified geometry term under the physical conditions used here. The nonorthogonal sum is a valid surrogate. Interpreting it as a joint orthogonal projector would give an incorrect guarantee. Null and Trace are new controls that test that interpretation. The comparison concerns instantaneous channels. A covariance matrix with full-rank scatter would need a different treatment.

## Why the squared matrix can reward overlap

Write $D$ for the $K$ protected channel rows, each divided by its own norm, and $C$ for the $U=16-K$ effective hotspot rows after reflection. The original proxy uses

$$
A=I-D^H D,\qquad M_0=A A^H.
$$

The $K$ rank-one terms in $D^H D$ are individually orthogonal projectors. Their sum is a projector when these directions are mutually orthogonal. In general an eigenvector of $D^H D$ with eigenvalue $\lambda$ receives energy weight $(1-\lambda)^2$. For $\lambda>2$ the weight exceeds the unit weight in the null space. With three nearly parallel protected directions this can favor a closely aligned hotspot channel. The nonorthogonal example in `test_nullspace.py` exercises this case.

For the thin row-space basis $V_r$ from the right singular vectors of $D$, use $Q=I-V_r V_r^H$. In computation we form $Q$ from the remaining right singular vectors and cross-check it by QR of $D^H$. The experiment checks that every $D$ has full row rank. Three policies use the same first-stage objective

$$
F(M) = \operatorname{Re}\operatorname{tr}(C M C^H) -
\sum_{i<j}|C_i C_j^H|^2.
$$

| Policy | Energy matrix $M$ | Question |
|---|---|---|
| Original | $M_0$ | What does the unmodified proxy do? |
| Null | $Q$ | What happens if energy counts only orthogonal directions? |
| Trace | $Q\operatorname{tr}(M_0)/U$ | What happens if that change also preserves total directional weight? |

Trace preserves the expected quadratic energy of an isotropic test vector for each realization of $D$. The actual channels need not be isotropic. Matching the trace separates part of the change in the energy-to-overlap balance. It does not preserve the eigenvalues or the particular channel's energy. The fourth-order penalty is unchanged in all three policies.

Each comparison has two voltage conventions from the [parent experiment](../physical_sweep.py). **Trust** uses the physical fields in both stages. **Normalized** doubles $H$ and $G$ in phase design. This scales energy by four and the pair penalty by sixteen. The second-stage solver always receives the unscaled physical fields. A one-hotspot case has no pair penalty, so a positive scaling alone leaves its maximizers unchanged. Numerical paths can still differ at a fixed stop tolerance.

## Differentiating the phase objective

For $C=H_h+R\,\operatorname{diag}(e^{\mathrm{i}\theta})G$ let $Y=\operatorname{offdiag}(CC^H)$ and $L=CM-YC$. The off-diagonal penalty is $\|Y\|_F^2/2$. Displacing angle $n$ gives

$$
X_n=\mathrm{i}e^{\mathrm{i}\theta_n}R_{:n}G_{n:},\qquad
T_n=X_nM-\operatorname{offdiag}(X_n C^H+C X_n^H)C-YX_n.
$$

With the Frobenius inner product $\langle A,B\rangle=\operatorname{tr}(A^H B)$, the gradient and Hessian are

$$
g_n=2\operatorname{Re}\langle X_n,L\rangle,\qquad
J_{nm}=2\operatorname{Re}\big(\langle X_n,T_m\rangle+\delta_{nm}\langle \mathrm{i}X_n,L\rangle\big).
$$

[MATLAB](check_hotspot_null.m) evaluates these terms one angle at a time. [Python](null_solver.py) uses the batched [trust-region derivatives](../trust_phase.py). Both check the gradient against a central difference of the objective, then the Hessian action against a central difference of the gradient. The matrix $M$ stays fixed since the protected channels do not depend on surface angles in this model.

## What counts as interference

The phase-stage diagnostic is $\|C(I-Q)\|_F^2/\|C\|_F^2$. It measures the fraction of effective channel energy in the protected row space. The plot reports **changes in percentage points**. A larger projected energy alone need not reduce this fraction.

After the active solver returns the physical beams $W$, let $H_p$ be the original, unnormalized protected rows and $W_h$ the columns serving the hotspot. The recorded spill is $\|H_p W_h\|_F^2/K$. It is the average extra received interference per protected receiver from hotspot beams in units of receiver noise. Power assigned to protected beams and interference between them enter every check of the original SINR. We do not impose a zero-forcing constraint on $W_h$. A zero first-stage projection residual does not imply zero received interference.

## Matched simulation and tests

The 35 distinct inputs use 100 W, 200 MHz, a 25-cell array, ground Rician factor 0 dB and an instantaneous +3 dB protected requirement. All use the same physical model and random streams as the [wave generator](../channel.py). The available satellite factors are 10 and 20 dB for the count sweep and multiples of 3 dB for the Rician sweep. The aperture sweep uses 12 dB. Its last point is case 16, shared with the six-user Rician sweep. The number and identity of protected users change with hotspot count. The ideal aperture assumptions and the 400 m common ground attenuation are unchanged.

* We generate 1,000 paired draws for each configuration. No plot values or digitized paper curves are consulted. The original solver runs again to obtain the otherwise unavailable per-draw leakage.
* Every policy starts with the same phase vector and uniform shares on that draw. The [phase step](null_solver.py) reuses the parent trust-region derivative and step kernels. It requires the angular gradient norm and largest Hessian eigenvalue at most $10^{-6}$ with a cap of 240 iterations. The [active solve](../instant_solver.py) holds these phases fixed and requires the full share gap at most $10^{-5}$ with a cap of 600 steps. Stops are local numerical checks.
* Every draw remains in the main means, including those that reach a cap or block before the corresponding tolerance. A separate column gives the paired change on the subset where both methods passed. This subset depends on the algorithms. It is a diagnostic for stopping sensitivity.
* In [records](records), the three observables per method are stored in original draw order at a resolution of $10^{-8}$, as integer ticks. Status IDs are zero-based. The setting counts above use a $10^{-7}$ change threshold in each measure’s own units. Per-draw win and loss counts require an absolute rate difference above $10^{-7}$ bit/s/Hz.
* Each standard error uses the sample standard deviation divided by $\sqrt{1000}$. For changes this is computed on matched differences. Whiskers span ±1.96 standard errors for each point separately. The same random bank is reused across settings. No simultaneous coverage or independence across points is assumed.

[10 dB count](projection-4a.svg) · [20 dB count](projection-4b.svg) · [Six users](projection-8a.svg) · [One user](projection-8b.svg) · [Aperture](projection-9.svg)

## Shortcuts and stopping sensitivity

### A closed-form phase for a single hotspot

With 15 independent protected rows, $Q=vv^H$ has rank one. Write $d=H_hv$ for the projected direct path and $b_n=R_nG_nv$ for path $n$, where $R_n$ is the surface-to-hotspot coefficient and $G_n$ is the corresponding satellite-to-surface row. Then

$$
\left|d+\sum_n b_n e^{\mathrm{i}\theta_n}\right|^2
\leq \left(|d|+\sum_n |b_n|\right)^2.
$$

Taking $\theta_n=\arg d-\arg b_n$ reaches equality. A vanishing direct term permits any common reference angle, and a vanishing reflected term permits any phase. This solves the **first stage** of Null and Trace for either voltage convention. Physical sum rate still depends on the active solve. This bound certifies the projection objective only.

[closed_form.py](closed_form.py) constructs $v$ by complete QR and evaluates the physical beams. A single hotspot has one available power share and requires no share iterations. [single.csv](single.csv) compares these rates with all four iterative variants over 10,000 channels drawn from ten configurations. The largest absolute mean rate change from exact alignment was $1.78\times 10^{-8}$ bit/s/Hz, with a peak individual change of $1.72\times 10^{-5}$. The normalized triangle-bound discrepancy stayed below $1.16\times 10^{-15}$. Exact alignment therefore offers a simple replacement for angle iteration in this rank-one case. It also shows that insufficient phase iterations cannot explain the observed single-hotspot rate loss.

### Extending the phase budget

For panels 4a and 4b at three and six hotspots, [phase_budget.py](phase_budget.py) identifies every phase that missed the first-stage stop. It reconstructs these endpoints from their original initial angles, checks the rates and statuses, and grants the still unfinished angles up to three more blocks of 240 steps. Each new block resets the trust radius to one. After each block we re-solve the physical beams from the original shares for the replayed channels and retain the other 240-step endpoints. The 600-step active cap stays fixed. [continued.csv](continued.csv) reports all 1,000 channels per comparison, including failures. Rates and statuses for the replayed subsets are in [continued.json](continued.json). An increase in the phase surrogate can lower the physical rate. This test measures budget sensitivity for four settings and does not change the five main plots.

At six hotspots and 20 dB, Normalized with Null had 304 unsuccessful phase stops at 240 steps and none by 720. Its paired difference from Original moved from −0.00398 to +0.00693 bit/s/Hz. Both pointwise intervals include zero. Across all 24 tested setting–policy pairs, one phase remained unfinished after 960 steps, in Normalized with Null at three hotspots and 20 dB. The largest absolute shift in a setting mean was 0.01103 bit/s/Hz or less. At two hotspots and 20 dB, outside this extended test, only 596 of 1,000 Normalized–Null runs passed the main stop tests. Interpret such cases as finite-budget outcomes.

## Reproduce offline

Use Python 3.12 with NumPy and SciPy. Single-threaded BLAS is recommended for these small batched matrices. Keep this subfolder with its parent hotspot modules and `instant-inputs.json`. From this folder the following commands run a short experiment, run one full setting, regenerate three primary tables and five figures from saved records, and check the results.

```bash
python -B study.py --case 3 --draws 4
python -B study.py --case 3 --output grid-03-repeat.json
python -B report.py --write new-reports
python -B test_nullspace.py
python -B diagnostics.py
python -B phase_budget.py
python -B phase_budget.py --case 11
python -B closed_form.py --case 0
```

Choose `--case` from 0 to 34. The [case table](geometry.csv) identifies every physical setting. Output commands create new files and will refuse to overwrite existing ones. `python -B report.py` checks the supplied tables and plots. Add `--controls` to compare all 70 original-control arrays against the parent simulation files. These controls are separate from the new figure generator. `phase_budget.py` verifies the supplied sensitivity table, and its `--case` option reruns settings 2, 5, 8 or 11. `closed_form.py` without `--case` prints a fresh 40-row single-hotspot comparison. Small floating-point differences may change near-threshold stops on other numerical libraries.

In MATLAB R2022b call `check_hotspot_null()` from this folder. It rebuilds the channels, forms the complement by QR, differentiates the surface objective by explicit complex perturbations, reconstructs the active beams via independent Newton prices, and scores the saved shares and phases. This checks draws 0 and 17 for all six policies in every setting. It does not repeat the full optimization. The derivative consistency checks cover the initial phases as well as terminal witnesses.

All 35,000 channel instances had $\lambda_{\max}(D^H D)>2$, ranging from 2.442 to 5.854. Trace rescaling ranged from 1.935 to 40.255. Across 210,000 endpoints the largest power deviation was below $10^{-12}$ W and the worst protected SINR margin exceeded $-3.2\times10^{-14}$ in linear units. The Python projection and trace checks stayed below $4.3\times10^{-14}$, and scaled central-difference errors for first and second derivatives below $5.9\times10^{-11}$ and $2.5\times10^{-10}$. The 70,000 re-evaluated controls matched the parent rate arrays within $5.1\times10^{-9}$ bit/s/Hz and had identical stop-status sets. The records use different decimal resolutions.

[The MATLAB replay](native.json) checks 420 states, 210 initial derivative probes and 80 single-hotspot phase witnesses. The maximum absolute discrepancies were below $1.49\times10^{-11}$ bit/s/Hz for rate, $5.32\times10^{-14}$ for overlap and $1.68\times10^{-11}$ noise units for spill. Scaled central-difference errors stayed below $5.2\times10^{-10}$. One saved angular norm that passed the Python threshold exceeded $10^{-6}$ on independently reconstructed MATLAB waves. The largest absolute change in the norm was $1.025\times10^{-6}$ or less. Relative to the objective components and Hessian size, the largest discrepancy was below $2.86\times10^{-12}$. A small scaled error does not guarantee identical absolute stopping decisions.

[A second check](thresholds.json) locates this change in case 33, draw 17, Normalized with Original, at 20,000 elements per cell. Python recorded $1.24\times10^{-10}$ and MATLAB with the same Python-generated fields found $1.16\times10^{-10}$. Substituting only the independently regenerated ground field raised the norm to $1.02423\times10^{-6}$. Switching either satellite field alone left it below $1.3\times10^{-10}$. The largest relative Frobenius change in the ground field across the 70 input triples was $1.76\times10^{-12}$ or less. With common inputs the 420 decisions agreed, with maximum absolute difference in the norm below $1.66\times10^{-10}$. The primary tables retain the original Python decisions.

To investigate this threshold without rerunning the optimizer, use `python -B angle_inputs.py fields.mat` and call `check_null_thresholds('fields.mat')` in MATLAB. The local MAT file contains only the 70 synthetic channel triples computed by Python. The [threshold check](check_null_thresholds.m) evaluates the stored angles with both those fields and an independent MATLAB reconstruction. It counts disagreements in both directions, then changes one field at a time for each disputed state. A crossing counts only the gradient-norm threshold. The full stop also depends on curvature, active shares and any blocked steps.
