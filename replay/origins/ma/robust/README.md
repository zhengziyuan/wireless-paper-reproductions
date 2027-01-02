# Separating user geometry from the fast-fading sample

[Figure settings](paired.csv) · [Each slow layout](layouts.csv) · [First diffuse draw](first.json) · [Short-sample controls](../controls/README.md) · [Physical check in MATLAB](check_coupled.m)

An array position can change the mean rate and the noise of a finite-sample comparison. We hold all slow layouts fixed and compare MRT and ZF with the **same** power algorithms on the stationary and mobile arrays. These calculations use 1,000 diffuse channel realizations per user layout, distinct from the ten slots in the primary experiment. They use the reproducible fresh-draw stream already used by other MA diagnostics. Results on that stream are dependent.

![Placement differences over the Rician-factor sweep](factor.svg)

## A control with a known answer

With a single user the line-of-sight column has the same norm for every location. Under isotropic diffuse fading its complete norm distribution is unchanged. If both sites use the same power rule, the population difference is exactly zero. Random finite samples at different antenna positions need not realize that cancellation. The construction below yields a pointwise zero in all four single-user controls and keeps all other cases under the same protocol.

For each layout let $L$ be its $N\times M$ deterministic line-of-sight matrix including the users' path amplitudes. Using a full SVD, find a unitary $T$ such that

$$
TL=\begin{bmatrix}(L^HL)^{1/2}\\0\end{bmatrix}.
$$

For each site use the same complex Gaussian matrix $Z$ in this coordinate system. Each column has the original marginal path variance. The Rician channel represented in the original physical coordinates is $(\sqrt{\kappa}L+T^H Z)/\sqrt{1+\kappa}$. Rotation preserves each column's distribution under the stated spatially independent law and leaves MRT and ZF inner products unchanged. Matching the coordinates only changes the covariance **between alternatives**. This is a numerical variance control. It is specific to the spatially isotropic diffuse model, and cannot be applied unchanged to correlated channels.

- `canonical.py` constructs the unitary maps, verifies reconstruction and tests the power simplex on every realization. The two slow mobile designs can differ. Each stays fixed across all 1,000 draws.
- The fixed-site control uses the same noisy channel in both beam families. Water filling is compared to equal-power ZF. Adaptive MRT is compared to power proportional to the squared channel norm. When the first MRT allocation misses its residual target, an active-face repair is tested before accepting the result.
- The seed family is `[241005912, 2, layout]` in NumPy PCG64. The full array of complex innovations has shape 1,000 × 8 × 7 per layout. N and M select a prefix. This preserves matching over adjacent powers, user counts and Rician factors.

## Uncertainty

Let $\bar d_i$ and $s_i$ denote the mean and standard deviation of the 1,000 within-layout rate differences. For each policy, the table gives the average of the 50 layout means, a paired standard error across those 50 means and the conditional Monte Carlo standard error

$$
\frac{\sqrt{\sum_{i=1}^{50} s_i^2}}{50\sqrt{1000}}.
$$

The latter measures fast-sample noise if the 50 layouts are fixed. It should not be added to the former. The former already includes that noise and relies on a sampling model for the layouts. Ordinary intervals use Student's $t$ quantiles with 49 degrees of freedom. The `_family` columns use Bonferroni allocation over 57 multiuser settings and four policies. The intervals are approximate and do not cover unmodeled effects or bias in the statistical objective.

The ten-slot case `k-6-5` gives a negative adaptive MRT difference. Here the mean is −0.00322 bit/s/Hz, its paired standard error is 0.00576 and the estimated conditional standard error is about 0.00563. The 1,000-draw estimate does not establish the sign. The [crossed comparison](crossover/README.md) also evaluates the original ten samples after alignment (−0.11747) and the 1,000 fresh samples in physical coordinates (+0.00467). Both large-sample differences are smaller than one paired standard error. On the same 50 layouts, independent ten-draw groups from the fresh sample can still favour either site.

## Coverage and findings

The six figure axes use 64 points with 61 distinct settings. Four are single-user controls. Over the remaining 57 settings, the lower endpoints of the simultaneous intervals exceeded zero in **54** cases for proportional MRT and **51** cases for each of adaptive MRT, equal-power ZF and ZF with water filling. All remaining intervals included zero. No simultaneous interval lay below zero. These counts summarize the same experiment across policies and should not be added together.

Only the matched adaptive MRT estimate had negative sample means, at −20 and −15 dB with six antennas. The [factor plot](factor.svg) keeps both. For equal-power ZF the [deterministic calculation](../inverse/README.md) provides a way to remove the uncertainty from the fast fading under the specified independent Rician model.

We re-evaluated 61 × 50 × 1,000 × 2 = **6,100,000** site channels in MATLAB, including a direct least-squares check for ZF. The first two MRT candidates needed further power work on 1,182 site channels. The largest checked power stationarity gap was below $10^{-5}$. The largest discrepancy in the eight site-rate means per layout was below $1.2\times10^{-13}$ bit/s/Hz. The [native logs](native/) include the per-setting maxima. This validates the physical evaluation of the supplied powers. Global optimality of adaptive MRT remains unproved.

## Recompute a full setting

From this directory run the following. The new directory should be empty. No original MATLAB workspace is required.

```sh
python -B uncertainty.py
python -B canonical.py k-6-5 new-run --mat --diffuse
```

Use `check_coupled` without arguments for the compact MATLAB check of the first draw at both sites on all layouts. To check 100,000 physical site channels for one key after generating the files, use

```matlab
root = 'new-run';
key = 'k-6-5';
fields = arrayfun(@(i)fullfile(root,sprintf('noise-%02d.mat',i)),0:5:45,'UniformOutput',false);
powers = arrayfun(@(i)fullfile(root,sprintf('%s-%02d.mat',key,i)),0:2:48,'UniformOutput',false);
out = check_coupled(key,fields,powers);
```

The full checks use the linked numerical designs and regenerated fading fields, including the power fractions returned by Python. MATLAB independently recomputes the physical rates and residuals. Its ten-component error vector is documented in [the checker](check_coupled.m). Large intermediate arrays can be regenerated and are omitted from the repository.
