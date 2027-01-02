# What happens after 100 alternating cycles?

[Base sweep](../INSTANT.md) · [Case means and work](means.csv) · [Paired comparisons](differences.csv) · [Implementation](follow.py) · [Independent MATLAB check](check_follow.m)

![Mean and incremental sum rate as a function of budget](budget.svg)

## Matched histories

This experiment tests the effect of a finite iteration budget. The 100 W reconstruction of Figures 4, 8 and 9 has 35 distinct inputs and 1,000 channel draws per input. We count the repeated point shared by Figures 8a and 9 only once. At 100 alternating cycles, 28,167 endpoints pass both tests and 6,833 remain unfinished. Keep the former values unchanged at all longer budgets. Every mean over a setting still divides by 1,000.

For the 29 settings containing unfinished cases, run [alternating optimization](../alternating.py) without interruption and save the state at cycle 100. Check the same channel, step count and sum rate against the archived 100-cycle data. From this snapshot compare two branches.

- **Continue alternating.** Retain the phase inverse-Hessian approximation and the separate share and phase updates. Allow up to 500 more cycles. When a line search in a block fails, keep that input and try again on the next cycle.
- **Switch at 100.** Reuse both the shares and phases and run [joint optimization](../joint.py) for up to 500 further steps. Reconstruct power prices and initialize a new joint inverse-Hessian approximation. This transition has an evaluation cost.

`Joint` is a third reference with its own 600-step run from the common initialization. It can reach a different basin. The two continuation branches share all decisions through 100 cycles. Their budgets match in outer iterations. They can require different numbers of physical objective evaluations and different elapsed times. `extra_calls` includes additional work on the unfinished cases, including line searches, after cycle 100. `extra_steps` measures additional outer steps.

The common first-order test requires the share simplex gap and Euclidean phase-gradient norm to be at most $10^{-5}$. Report stalls and cap exits, including their returned values in all means. A pass establishes numerical stationarity in this parameterization. It cannot certify global optimality. At 200, 400 and 600 steps we check monotone improvement from 100 within numerical precision and compare each outcome with its own [upper bound](../ceilings/README.md).

## What changed

For six hotspot users at 20 dB, the following comparisons come from the same 1,000 physical channels. At cycle 100, 776 still need work.

| Method | Mean at 600 | Gain over AO100 ± paired SE | Additional calls after 100 |
|---|---:|---:|---:|
| Continue alternating | 23.303739 | 0.043221 ± 0.004102 | 79,422 |
| Switch to joint steps | 23.303482 | 0.042964 ± 0.004052 | 69,361 |
| Joint from the original initial point | 23.420915 | 0.160396 ± 0.027934 | Separate run |

After extending the AO run, direct joint optimization still leads by 0.117176 ± 0.027921 bit/s/Hz. It wins 424, ties 280 and loses 296 comparisons. The switch at 100 ties continued AO on 997 of the 1,000 draws. Extending the budget and changing the early search path are different interventions.

Across the 35 settings, the switch reduces the total number of additional objective calls from 626,957 to 472,260. At resolution $10^{-7}$, the two continuations tie on 34,955 draws. Switching wins 15 and loses 30. These are counts across settings that share random samples. One continued AO run hits the iteration limit. Eighteen switched runs stop without an acceptable step. The [extra Newton check](../refinement/README.md) resolves these 19 residuals without a material change in the rates. MATLAB has independently reconstructed all 13,666 additional states and both stopping counts.

## Read the data

- `means.csv` contains one row per setting. `active` counts the trajectories continued at cycle 100. Both branches' pass, blocked and cap counts sum to 1,000 when the original stopped cases are included.
- `differences.csv` gives six comparisons for each of the 35 settings. The sign is **left minus right**, in bit/s/Hz. Standard errors use the sample standard deviation of paired differences divided by $\sqrt{1000}$. Ties use a $10^{-7}$ bit/s/Hz tolerance.
- Each `case-...csv` file covers at most 500 continued channel IDs. It records the intermediate utilities, final shares and phases, work counts, residuals, power and protected margin. A stopped trajectory carries its terminal value forward to later checkpoints.

## Run it

From this directory, run `python -B follow.py 11 --output new-six-user-run` to compute both branches for the six-user, 20 dB case. Run `python -B budget.py` to rebuild the comparison from all saved states and verify the tables and chart. For the separate MATLAB check, add the parent directory to the MATLAB path and call `check_follow`. It rebuilds channels for each selected ID, recovers prices and downlink beams, and checks both residuals, 100 W, the +3 dB protected SINR and the sum rate for all 13,666 endpoints.

The [separate second-order check](../refinement/README.md) revisits all missed stopping tests without changing this comparison.

