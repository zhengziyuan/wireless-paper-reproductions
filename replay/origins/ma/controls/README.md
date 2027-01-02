# Holding the fast power rule fixed

[Matched contrasts](contrasts.csv) · [Slow layouts](per-layout.csv) · [User-count example](../LOADING.md) · [Fresh channel check](../robust/README.md)

**What is the placement gain under the same power allocation rule?** This control compares the fixed half-wavelength lattice with the selected movable layout. Positions are chosen on the slow time scale, separately for MRT and ZF. Both use the same 50 user layouts. Each layout contributes ten fast observations. No position search is repeated on those observations.

![Power and Rician-factor controls](power.svg)

![User-count controls](users.svg)

## Reading the columns

We retain the 64 axis entries of Figures 5–8 and 11–12, including three repeated operating points. Their 61 distinct settings contain 57 multiuser and four single-user cases. Each geometry is checked for half-wavelength separation and travel limits.

| Policy | Same rule at both sites | Positive layout-mean contrast out of 57 | More than 1.96 paired standard errors above zero |
|---|---|---:|---:|
| `proportional` | MRT with power proportional to squared channel norm | 54 | 50 |
| `mrt` | MRT with adaptive nonnegative powers | 53 | 49 |
| `equal` | ZF with equal transmitted powers | 54 | 50 |
| `zf` | ZF with water filling over active streams | 54 | 50 |

The counts use a $10^{-7}$ threshold for positive differences. They describe this sample. Nearby settings share layouts and fading. The columns `mixed_mrt` and `mixed_zf` compare a simplified mobile allocation with an adaptive fixed one. Those differences include the cost of using different digital policies.

The adaptive MRT contrast at `k-6-5` is about −0.217 bit/s/Hz, with a layout-paired standard error of 0.071. This is the one negative estimate exceeding 1.96 paired standard errors in absolute value. At this weak line-of-sight level the [independent fading check](../robust/README.md) estimates a much smaller difference. Both estimates remain available.

## Physical calculation

- Normalize each MRT column. Reconstruct every desired and interfering power and compute the sum of the user log rates. Adaptive powers are candidates from the earlier [power transforms](../qtransform.py) and [power challenge](../power_challenge.py). Use the physical rate and test the allocation on the simplex. The active set can include silent users.
- Recompute the effective ZF gains on the physical channel. For water filling, find the self-consistent active streams, set inactive powers to zero and check that the powers sum to the budget. Equal power is a separate numerical control.
- Compute a paired difference within each layout and then its average over 50 layouts. The standard error divides the sample standard deviation of those 50 differences by $\sqrt{50}$. The ten fast slots in a layout do not represent ten new user geometries.
- Reuse the [24 user-panel controls](../LOADING.md) and compute the remaining 37 settings. A failed optimization tolerance retains its flag. Projected spectral steps can finish an inner solve that needs additional work. A Newton step on the active simplex face handles remaining power residuals. The solvers provide feasible local solutions, with no claim of globally optimal MRT powers.

## Run

From this directory use `python -B matched_fast.py` to reconstruct the tables and figures. To recompute a fresh case on the same ten observations, run `python -B matched_fast.py --case k-6-5 --output new.json`. In MATLAB use `check_pairs` to reconstruct all 61,000 site and draw combinations (61 settings × 50 layouts × 10 observations × 2 sites).
