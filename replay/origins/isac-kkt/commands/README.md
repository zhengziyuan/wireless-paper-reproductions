# Finite actuator commands for rotatable arrays

[Continuous study](../README.md) · [Aggregate results](resolution.csv) · [All paired changes](changes.csv) · [Saved states](results/) · [MATLAB check](check_lattice.m)

![Change in utility after rounding and recovery](ticks.svg)

## Question

A continuously optimized orientation can place a ray almost on the boundary of the visible hemisphere. With exponent $b=0$ and a hard front mask, a small command error can switch a path from full gain to zero. With $b=2$, the amplitude goes to zero continuously. The two physical models can respond very differently even if their nominal designs have equally small derivatives.

This is a numerical command-resolution test. We do not infer a measured actuator specification. No random pointing jitter, backlash, coupling, gain calibration or travel cost is assumed.

## Protocol

Use the local second-order states of configurations 12 and 42 before the [first joint selection](../selection.csv). Both have four transmit elements, two users, 36 reflecting elements, 30 dBm, sensing weight 10 and independent component limits of ±90° on both panels. Repeat each comparison on the same 100 channels for each gain law. The horizontal categories are angle steps in degrees, applied to all six Euler components. We leave all channel and signal parameters unchanged.

1. **Nearest ticks.** Round each component to the nearest representable command, resolving exact halves towards positive infinity. Hold the entire digital beam and reflecting phases fixed. Evaluate the realized rate, overlap and pattern error. Even when target overlap vanishes we retain the communication rate and set the limiting normalized error to one. The measured loss includes all such cases.
2. **Adjacent search.** For each component, allow the lower and upper ticks surrounding the continuous input. Enumerate their Cartesian product of at most 64 orientations. Include the locked zero orientation as a fallback. Evaluate all distinct choices using the original beam and phases. Require overlap above $10^{-14}$ and, at $b=0$, every absolute direction cosine above $10^{-9}$. A grazing grid ray within $10^{-12}$ of zero is treated as invisible in the nearest-tick diagnostic. Select the highest admissible utility. If the nearest point passes these tests it is always available.
3. **Beam and phase recovery.** Keep the selected six commands fixed. Re-optimize the transmit beam and reflecting phases with the real Hessian restricted to the remaining coordinates. Evaluate every accepted step on the original objective. Allow up to 120 additional updates, recording the number of trials, steps and reason for termination on every channel.

The last two comparisons require additional computation. Neither guarantees a global optimum over the entire command lattice. A higher utility than the continuous input is possible when a local search moves to another basin. The first-order test after recovery applies only to the beam and reflection variables. A change of visibility counts any difference across the user, sensing and bridge rays. A ray crossing does not by itself quantify the utility loss.

## Reading the numbers

`base` is the continuous input. `rounding`, `choice` and `final` are the three stages. Main changes subtract the input utility on the same channel. `*_vs_rounding` uses the nearest-tick value instead. Error bars are one paired sample standard error across the 100 channels. Each panel has its own vertical scale. The vertical zero means equal utility. Each count below the plot uses the nearest-tick design. `near` counts continuous inputs with a minimum absolute direction cosine below $10^{-7}$. `origin_fallback` counts selections outside the immediate adjacent set. Feasible misses of the first-order tolerance remain in the mean.

## Numerical result

At 0.01° and $b=0$, nearest rounding changes at least one visibility flag on 75 of the 100 channels. Mean utility goes from 6.4023 to 4.6492. Looking at the adjacent grid corners gives 6.3210. With additional beam and phase work it reaches 6.3671. The paired change relative to continuous control is then −0.0352 with standard error 0.0282. The number of individual losses larger than one falls from 38 to 1. No channel was dropped. At $b=2$ and the same resolution the mean loss after re-optimization is below 0.00001. At the much coarser step of 5° the $b=2$ values are 7.0303, 6.7227, 6.8170 and 6.9924, respectively.

All 800 fixed-command updates reached their smooth beam and phase tests. Their orientation coordinates are discrete and held fixed for this test. The MATLAB maximum absolute discrepancy across the four recorded physical quantities is below $3.2\times10^{-11}$. These results do not establish an optimal tick or the probability of failures in a physical actuator.

## Rebuild

From this directory, run `python -B lattice.py fresh --first 1 --last 100`. The stored complex inputs make this possible without reconstructing earlier search stages. Alternatively pass `--inputs PATH` for a newly generated folder containing `angular-012.mat` and `angular-042.mat`. Run `python -B feedback.py` to enumerate the candidates of each public design again, check the endpoints, and rebuild the numerical tables and figure. MATLAB `check_lattice` rebuilds the physical fields of the input, rounded, selected and re-optimized designs independently. [Its summary](native.json) includes all 800 channel, resolution and exponent combinations.
