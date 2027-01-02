# Separating protected directions in a two-stage surface design

[中文说明](GUIDE.zh.md) · [Shared receiver](../shared_model.py) · [Phase criterion](../../../strict/validation/hotspot-fig10-grid-20261229/grid_math.py) · [Earlier phase checks](../PHASES.md)

This experiment changes one matrix in the first stage of a 100 W statistical design. The full physical covariance, the protection gates, the phase optimizer, every user-pair penalty, the active transmit solver, the 50 shared initial states and the 1,000 validation channels stay fixed. A projection property alone cannot establish a rate gain once the transmit beams have adapted.

## The original objective

For the protected rows $h_i$, let $P_i=h_i^Hh_i/\lVert h_i\rVert^2$, $S=\sum_iP_i$ and $A=I-S$. The instantaneous [phase metric](../phase_design.py) uses $A^2$. The [statistical counterpart](../shared_model.py) uses the exact average under independent rows, up to quadrature error. For $R_i=\mathbb E P_i$,

$$
T_0=\mathbb E[A^2]=(I-\sum_iR_i)^2+\sum_i(R_i-R_i^2).
$$

This follows by expanding the square, using idempotence of each rank-one projection and factoring the cross-user expectations. Retaining the variance terms matters. The matrix $T_0$ is a valid positive semidefinite quadratic weight. But $A$ acts as a joint orthogonal projector only for mutually orthogonal protected rows. Along a unit eigenvector of $S$ with eigenvalue $s$, the weight of $A^2$ is $(1-s)^2$. A direction in the protected span with $s>2$ receives **greater weight than a direction orthogonal to all protected rows**. This is a feature of the energy proxy. The receiver still enforces the physical protection constraints separately.

For the hotspot row $c_j(p)$ including the reflecting surface, write $Q_j(p)=\mathbb E[c_j(p)^Hc_j(p)]$. The first stage maximizes

$$
\operatorname{tr}\left(T\sum_j Q_j(p)\right)
-\sum_{i<j}\mathbb E |c_i(p)c_j(p)^H|^2.
$$

The conditional expansion includes correlations due to the shared satellite-to-surface fluctuation. We retain all unordered pairs and their coefficients. Only $T$ changes. The expectation factorizes between the protected direct rows and the independent hotspot channels for the projection metrics. The preprocessing matrix is computed once before the 50 optimizations. No instantaneous validation channel is supplied to the design.

## Three alternatives

1. **Orthogonal.** For every independently simulated protected matrix $H$, take a complete QR decomposition of $H^H$. Let $Q_2$ span the final $U$ columns for $16-U$ full-rank rows. Then $P_\perp=Q_2Q_2^H$ obeys $HP_\perp=0$, $P_\perp^2=P_\perp$, and $\operatorname{tr}(P_\perp)=U$. The first-stage weight $T_\perp$ is the average of 8,192 such matrices. It is a positive semidefinite contraction of trace $U$. An average need not be idempotent and does not null every new realization.
2. **Equal trace.** Set $T_{\rm eq}=T_\perp\operatorname{tr}(T_0)/U$. This preserves the preferred directions of the orthogonal average while matching the total energy weight of the earlier objective for isotropic channels. The rescaling can give eigenvalues above one. It serves to isolate the relative weighting between energy and the user-pair penalty.
3. **Noise whitening.** For protected second moments $C_i$ and the already computed protected-only virtual uplink powers $q_i$, form $B=I+\sum_i q_i C_i$. Unit receiver noise supplies the identity. The weight is $T_{\rm w}=B^{-1}$, implemented by triangular solves. A Cholesky factor $LL^H=B$ yields $\operatorname{tr}(T_{\rm w} Q)=\operatorname{tr}(L^{-1} Q L^{-H})$. This is a soft penalty with the noise scale set by the receiver. It uses statistical covariances and changes with the target through the power prices. It is a phase heuristic, with the actual downlink designed in the unchanged second stage.

The two projection variants use the same projection bank. The auxiliary MT19937 seed is $7403201+100d+U$ for the satellite Rician factor $d$ in dB. Each of 16 blocks draws two uniform arrays in trial, feed, protected-user order, then uses $\sqrt{-\ln X}\exp(2\pi \mathrm{i}Y)$ for standard circular complex Gaussian entries. The nonuniform feed amplitudes enter through each protected row's mean and diagonal variance. A rank failure is flagged. Python checks the QR projector against full SVD on four samples per block. MATLAB computes the entire average from full SVD. The last common and original-threshold cases share one statistical training bank and one validation bank.

## Fair comparison

For each of 18 common-threshold settings, [the shared admission test](../shared_model.py) guarantees the protected-only requirement uses at most half the 100 W budget. The common target is 0.387262282961 in linear SINR. The original +3 dB target $10^{0.3}$ is feasible simultaneously at one setting, 20 dB satellite factor and six hotspots. This additional row gets its own table. Infeasible settings are never treated as zero-rate solutions.

Every arm calls [the same two-stage routine](../shared_study.py). For the original matrix the stored [shared controls](../common-fields/) supply those runs. Each new matrix uses all the same 50 angle and power-share initializations. The solver normalizes each phase objective by the larger of one and the absolute initial value. The phase step is checked at $10^{-6}$ in those normalized units. The transmit-share criterion is checked at $10^{-5}$. We report both stops and feasibility, retaining the actual winning start even on a missed local stop. The protection test is the ratio of expected desired power to expected interference plus noise. It does not bound every channel's outage.

The first-stage proxy selects a phase per initialization. The **winning initialization** maximizes the final hotspot sum of log rates using the ratios of statistical powers. The validation mean instead averages the instantaneous log rates with that same phase and transmit matrix. The two operations need not agree. Monte Carlo gains use paired channel differences. A paired standard error describes channel variability with the designs fixed. It excludes training-bank and solver uncertainty. Repeated settings use common random numbers and do not constitute independent replicates.

The method-level comparison costs 50 starts per method. The optional [combined decision](selection.csv) takes the maximum statistical objective across all four methods, costing 200 starts including the 50 previously saved. It retains the original as a candidate and never consults the validation scores. It therefore matches or improves the best statistical score of each arm by construction. Its average log rate can drop.

## Reproduce

Run from this directory in a complete checkout with the existing NumPy and SciPy dependencies. The tests rebuild a complete training bank and solve a representative start. The report and plots check the stored evidence.

```sh
python -B test_orthogonal.py
python -B orthogonal_report.py
python -B orthogonal_plot.py
python -B run_orthogonal.py --index 17
python -B run_orthogonal.py --index 18
```

Index $6j+U-1$ corresponds to the common gate with $d=10j$ dB, $j=0,1,2$, and $U=1,\ldots,6$. Index 18 uses the original target. To save a new case without overwriting the archive, supply `--output` with a new file name. Reducing `--starts` gives a short demonstration with a different selection budget. The existing shared code can regenerate the original comparison separately.

For the independent MATLAB R2022b replay run `check_orthogonal` here. This recomputes every selected beam on all validation channels from the Cartesian arrays. It checks the SVD average, the old statistical integral by an independent quadrature, all statistical denominators, the original and new feasibility tests, the selected phase objective and numerical angular derivatives for the new variants.

## Reading the evidence

[Each case](case-00.json) contains four matrices, all 150 new trial summaries, the three selected phases and transmit matrices, and all three series of 1,000 hotspot sum rates. The 50 original trial summaries and the original selected state are in the [matching field](../common-fields/field-00.json). The raw rates are rounded to ten decimal places. The computed means and standard errors retain their original precision. A phase array represents complex coefficients with unit modulus.

| Table | How to read it |
| --- | --- |
| [Rates](rates.csv) | One row per case and metric. $d$ is labelled `db` in dB, `U` counts hotspots, and `target` is linear. `score` uses statistical powers. `mc` averages the instantaneous log rates. Both are hotspot sums in bit/s/Hz. Differences subtract the original method at the same setting. |
| [Selection](selection.csv) | One row per case after comparing all four statistical winners. The seed is a zero-based start index within the stated metric. |
| [Training](training.csv) | Minimum, mean and maximum of the largest eigenvalue of $S$, counts above two, mean squared weight on this direction, projector errors and sampling checks. Rows 17 and 18 use the same protected rows. |

For the rates table, read the additional fields as follows.

* **Pairing.** `paired_se` uses the standard deviation of 1,000 within-channel differences divided by $\sqrt{1000}$. Wins and losses count those differences beyond $\pm 10^{-8}$ bit/s/Hz. The corresponding `start_` fields compare the final statistical objectives for the 50 matched starts. `runner_up_gap` compares the top two starts within an arm. `within_one_microbit` includes the winner and every start within $10^{-6}$ bit/s/Hz of it.
* **Feasibility and effort.** The reported phase and active step counts sum across starts. The two residuals describe the selected start. The smallest margin spans all 50 starts in linear SINR units. The average and worst outage frequencies refer to protected users of the selected solution.
* **First-stage checks.** Trace, minimum and maximum refer to $T$. For $N_c=\sum_i C_i/\operatorname{tr} C_i$, exposure equals $16\operatorname{tr}(T N_c)/(\operatorname{tr} T\,\operatorname{tr} N_c)$. A value of one corresponds to an isotropic weight. This measures directional preference only. The final three columns give the selected phase proxy, its angular gradient norm and the initial normalization. Proxy values from different metrics do not share a common utility scale.

The training table's half-bank difference and sampled-original difference use the spectral norm. The estimated Frobenius root mean squared error of the average projection $\widehat P$ is $\sqrt{(U-\lVert\widehat P\rVert_F^2)/(8192-1)}$, from the identity $\lVert P_\perp\rVert_F^2=U$. Neither quantity estimates the end-to-end rate uncertainty.


## What changed

Across 18 distinct banks, the largest eigenvalue of $S$ exceeded two on **147,456 of 147,456 draws**, with observed extrema 2.280 and 5.983. The result is empirical for these geometries. The original average matrix has largest eigenvalues from 3.503 to 21.208. The range for the average orthogonal projector is 0.092 to 0.751. Relative exposure falls from 1.583–4.357 to 0.017–0.664. Equal-trace scaling leaves this last diagnostic unchanged. The two half-bank estimates differ by 0.0103–0.0199 in spectral norm.

![Eigenvalue and protected-direction diagnostics](spectrum.svg)

These large differences in the proxy translate into much smaller changes in the statistical objective after transmit optimization. The table below summarizes the 18 common settings. Each row counts changes greater than $10^{-8}$ bit/s/Hz in absolute value. Changes within that tolerance are omitted from the counts. The statistical selection row has four times the start budget of a single method. Two of its raw switches to whitening improve the score by less than $2\times10^{-13}$ bit/s/Hz, effectively ties.

| Method | Statistical gains / losses | Validation gains / losses | Above / below two paired SE | Mean validation change (bit/s/Hz) |
| --- | ---: | ---: | ---: | ---: |
| Mean null projector | 4 / 11 | 7 / 11 | 0 / 4 | +0.000936 |
| Equal trace | 12 / 3 | 11 / 7 | 3 / 0 | −0.004815 |
| Noise whitening | 5 / 10 | 6 / 9 | 0 / 3 | +0.003471 |
| Statistical selection | 12 / 0 | 8 / 4 | 3 / 0 | −0.000404 |

Upper-panel powers of ten in the figure multiply the rate ticks. The three satellite Rician factors are 0, 10 and 20 dB. All channel comparisons use fixed beams after statistical selection. The counts are descriptive and have no correction for multiple comparisons.

![Rate differences over the common gate](gains.svg)

The largest positive change in the validation mean is +0.11874 with a paired SE of 0.07460 for whitening at 10 dB and three hotspots. The largest negative change is −0.12273 with a paired SE of 0.08180 for equal trace at 20 dB and three hotspots. Neither change exceeds two paired standard errors. At the latter setting, the statistical score instead rises by 0.00114. Choosing by a ratio of moments and evaluating by a mean of log rates can lead to different rankings.

For the original simultaneous +3 dB target the baseline statistical score is **2.483990** and the mean log rate is **2.198254** bit/s/Hz. Equal trace yields the largest statistical score and a validation change of +0.00000417 with paired SE 0.00000214. The worst protected-user outage in the sample is 50.8% with all four methods. The original moment constraint is met by all four. It imposes no per-draw reliability bound.

![Original request under the one admitted geometry](threshold.svg)

**Recommendation.** Use the QR or SVD construction when a projector is required. Retain the original control in rate comparisons. The added 2,850 optimizations establish that correcting the geometry alone does not consistently raise final rate. Equal trace is a useful control for investigating energy scaling. When gains in actual rate matter, compare against [direct alternating rate optimization](../shared_study.py) as well. At the admitted +3 dB setting that approach reaches 3.728 bit/s/Hz on the same validation bank. It optimizes phases repeatedly and has different computational cost. A receiver requiring explicit outage protection needs a [different service contract](../RELIABILITY.md).

### Independent checks

[Summary](summary.json) · [Native MATLAB result](native.json) · [Eight Python tests](test_orthogonal.py)

All 3,800 starts pass the reported local stops, including the 950 original starts. These are numerical stationarity checks at each stage. They provide no certificate of global optimality. Native replay validates all 76 selected states on 76,000 design-channel pairs. The largest absolute difference in a stored sum-rate sample is $5.0\times10^{-11}$ bit/s/Hz or smaller. The minimum statistical protection margin is $-6.7\times10^{-14}$ up to rounding.

The native error vector records the maxima in the following order. It covers matrix reconstruction, phase modulus, transmit power, statistical SINR, statistical score, individual sum-rate samples, outage frequencies, user means, Monte Carlo standard errors, normalized proxy value and normalized angular-gradient norm. Only the last two are restricted to the new arms. Native replay checks stored stop flags and winner selection for all starts. It independently evaluates the selected physical states without rerunning the nonconvex search.

