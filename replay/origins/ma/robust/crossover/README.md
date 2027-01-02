# What changed at −15 dB?

[Summary table](contrasts.csv) · [Rebuild](blocks.py) · [MATLAB check](cross_check.m) · [All Rician factors](../factor.svg)

The mobile array lost 0.217 bit/s/Hz against a stationary array on the ten stored draws per user layout, with adaptive MRT at both sites. The larger comparison changed two aspects at once. Here we cross the old and new draws with two ways of pairing the sites. We keep the 50 user layouts, their slow placement decisions, six antennas, five users, normalized power of one watt and the Rician factor fixed. A positive difference favours the mobile site.

| Fading sample | Site pairing | Difference, bit/s/Hz | SE across layouts | SE conditional on layouts |
|---|---|---:|---:|---:|
| [10 stored](archived.json) | Physical coordinates | −0.21684 | 0.07116 | 0.10157 |
| [Same 10](mapped.json) | Aligned means | −0.11747 | 0.05953 | 0.06078 |
| [1,000 fresh](physical.json) | Physical coordinates | +0.00467 | 0.01017 | 0.00971 |
| [Same 1,000](aligned.json) | Aligned means | −0.00322 | 0.00576 | 0.00563 |

With either pairing the fresh result is close to zero. With the ten stored draws both results are negative. Changing the pairing alone therefore does not account for the short-sample loss. The different draw counts and the different seeds of the two samples are still linked. These four rows cannot identify a gain caused by moving the array in this setting.

## How much can ten draws change the answer?

Within each of the 50 layouts we divided the 1,000 fresh draws into 100 disjoint consecutive groups of ten. For each group we averaged over exactly the same 50 layouts.

| Pairing | Groups below zero | Minimum | Maximum | SD over groups |
|---|---:|---:|---:|---:|
| Physical coordinates | 44 / 100 | −0.19370 | +0.26233 | 0.09523 |
| Aligned means | 55 / 100 | −0.16817 | +0.12785 | 0.05643 |

The original difference falls below all 100 fresh group means under physical pairing. This setting was picked because of its unusual negative result. The block ranks describe sensitivity and should not be interpreted as a pre-specified test. Groups reuse all layouts. They cannot supply 5,000 independent deployments.

## What stays fixed

In physical coordinates the same complex diffuse matrix is added to the two sites' deterministic channels. In the aligned case a separate unitary matrix rotates each site's deterministic matrix into the [positive square-root representation](../README.md), then the two sites receive the same diffuse matrix there. An inverse rotation puts each sample back into physical coordinates. Both constructions have the specified marginal distribution under independent, spatially isotropic diffuse fading. The second reduced the conditional standard error here by about 42%. The reduction can vary with the channel law and power policy.

We calculate four policies. `proportional` and `mrt` use MRT with channel-norm and adaptive powers. `equal` and `zf` use ZF with equal powers and water filling. Power fractions in the original comparison are replayed including the saved repairs. For each remaining cell we solve both power allocations on the corresponding channels, check feasibility and test the first-order residual for adaptive MRT. We retain the proportional-power benchmark. No global claim is made for nonconvex power loading.

Each JSON file contains 50 layout averages in fixed then mobile order, within-layout standard deviations of paired differences, 10-draw group differences, and their between-layout standard deviations. In the table `se` uses the 50 paired layout means. `conditional` estimates the standard error from fast fading alone, holding these layouts fixed. The two errors overlap. `below_196` and `above_196` count groups more than 1.96 within-group standard errors across the 50 layouts on one side of zero. The reported `minimum` and `maximum` apply to groups.

## Replay

From this directory use the first command to verify every contrast from the distributed summaries. The second re-solves the comparison into a new directory and writes power and noise exchanges.

```sh
python -B blocks.py
python -B solve.py new-run
```

From MATLAB in this directory run `check = cross_check('new-run')`. The independent implementation rebuilds the geometry, the channels and every rate, checks MRT powers, and obtains ZF powers by a least-squares left inverse. The [published comparison](independent.json) covers 202,000 site and draw pairs across the four cases. Intermediate MAT files are regenerated locally.
