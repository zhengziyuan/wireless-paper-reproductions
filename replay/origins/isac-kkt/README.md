# Rotatable arrays with coupled beam, surface and angle updates

**[Combined Figs. 2–17](receiving/final/README.md)** · [Combined data](receiving/final/coordinates.csv) · [First joint selection](coordinates.csv) · [390 operating points](settings.csv) · [Per-channel choices](selection.csv) · [Numerical audit](audit.json) · [Two illumination constraints](service/README.md) · [Finite angle commands](commands/README.md) · [All selected states and signed perturbations](selected/README.md)

The **first joint selection** below uses new simulated channels and directly evaluated physical designs. No point is fitted to the printed plots. The study keeps the original transmit precoder, phase-only reflecting array, independent rotation limits and weighted sensing objective. It adds a joint second-order search and an explicit check of the realized candidate on each channel.

For each setting the first comparison is the [initial independent search](../isac/README.md). Next come [same-channel reuse](../isac/REVISED.md), [re-optimization at the destination](../isac-polish/README.md) and [a second comparison](../isac/FINAL.md). The last of these supplies the **input** to this study. Each stage has its own work counts. Comparing the last with the first measures the aggregate benefit of several extra calculations.

For example, setting 42 has mean utility **7.12744** here and **7.20461** after the receiving-setting solves, exchanges and angular-limit refinements. The ordinary residual test passes for 33,180 and 34,465 of the same 39,000 setting–channel pairs respectively. These counts refer to different search budgets. The [sector comparison](sector/README.md) freezes the first selection. The [service comparison](service/README.md) takes its thresholds from the local setting 46 solution before this selection.

## Figure guide

| Variable | Utility | Communication rate | Pattern NMSE |
|---|---|---|---|
| Transmit power with $b=0$ | [2](charts/joint-02.svg) | [4](charts/joint-04.svg) | [6](charts/joint-06.svg) |
| Transmit power with $b=2$ | [3](charts/joint-03.svg) | [5](charts/joint-05.svg) | [7](charts/joint-07.svg) |
| Transmit antennas | [8](charts/joint-08.svg) | [9](charts/joint-09.svg) | [10](charts/joint-10.svg) |
| Users | [11](charts/joint-11.svg) | [12](charts/joint-12.svg) | [13](charts/joint-13.svg) |
| Rotation limit | [14](charts/joint-14.svg) | [15](charts/joint-15.svg) | [16](charts/joint-16.svg) |

[Figure 17](charts/joint-17.svg) traces the communication and sensing tradeoff over 37 weights. Every rate, pattern error and utility triplet is taken from one joint physical state per realization. At the same weight, a lower rate can yield higher utility if the NMSE reduction outweighs the rate loss. With a common candidate set, both rate and NMSE are nonincreasing as the weight on NMSE increases. The [service-preserving control](service/README.md) asks a separate question and uses the same three sensing constraints for all four rotation policies.

## Objective and local model

Let $p_\ell$ be the realized power in each sampled sensing direction and $d$ the desired pattern. For nonzero pattern power and positive overlap, minimizing the normalized squared error over a scalar gain gives

$$
\beta=\frac{d^Tp}{p^Tp},\quad E=\frac{\|d-\beta p\|^2}{d^Td},\quad U=\sum_k\log_2(1+S_k/I_k)-\rho E .
$$

Here $I_k$ includes receiver noise and every interfering stream. Build it directly to avoid subtraction of nearly equal powers. A transmit beam has a full-power normalization, the surface phases have unit magnitude and each enabled Euler component stays in its specified box. The scalar gain is profiled at the current point. A very low error by itself need not imply high illumination in both target directions.

[The derivative code](second_order.py) uses real and imaginary parts of the power-normalized precoder, phase increments and free physical angles. For a vector $y$ of total and interfering communication powers and sensing powers, the Hessian of $U(y)$ in these coordinates is

$$
H=J_y^T U_{yy}J_y+\sum_j U_{y_j}\nabla^2 y_j .
$$

This retains cross derivatives between the digital beam and the field, the response of the fitted gain, and the mixed second derivatives of rotations. On the unit beam sphere we subtract the radial multiplier on the digital block and project both arguments into the tangent plane. [Directional tests](test_curvature.py) compare these terms with changes in the original physical gradient. The test covers 260 directions at 130 states in 72 model families, away from changes of visibility.

[The search](newton_phase.py) diagonalizes the small real quadratic model. On the free coordinates it solves a shifted trust-region equation, including an extreme-eigenvector step if positive curvature remains. A diagonal scaling gives phase and Euler increments scales of 3 and 0.18 radians respectively. At an angle limit an outward step is blocked, while an inward step remains available. We normalize the beam, exponentiate phase increments, clip angles and evaluate the exact utility. The radius starts at 0.45 and is at most 1.8. Each trial can compare three scales, with shorter trials, a gradient direction or a solve holding angles fixed available as safeguards. Only sufficient ascent in the physical objective is accepted. Count every physical trial, including rejected candidates. The extra budget is 140 accepted iterations per setting and channel at most.

## Visibility, tolerances and stopping

Three numerical scales serve different purposes. A cosine of magnitude at most $10^{-7}$ contributes to the summary count labelled `grazing`. The local constrained model considers nearby faces within $2 \times 10^{-6}$. For cosines within $10^{-14}$, [an additional check](selected/visibility.py) records the signs chosen by each implementation and evaluates the same input at two higher precisions. The last check separates rounding at a visibility boundary from a solver residual on the chosen side. It does not change the physical controls.

The gain is explicitly zero on the back of a panel, including when $b=0$. In that case crossing the horizon causes a jump. Even a one-sided optimum can fail an ordinary smooth projected-gradient test. With $b=2$, visibility boundaries can still change derivatives of the field. The search keeps the $b=0$ direction cosines farther than $10^{-9}$ from zero to avoid floating-point sign ambiguity. A $0.01^\circ$ change near normal crossing can easily exceed this guard. [A discrete control](commands/README.md) checks what happens when continuous angles cannot be realized exactly. We report two local diagnostics.

- The ordinary test uses a full digital tangent norm with an inward radial check, the Euclidean phase-gradient norm divided by the square root of the number of reflecting elements, and the box-projected angle-gradient norm. Each must be at most $10^{-5}$. The earlier 0.01 cutoff is a looser descriptive count. Full-budget, no-progress and rounding exits are retained.
- If a direction cosine is within $2\cdot10^{-6}$ of grazing, [a supplementary model](horizon.py) fits nonnegative multipliers to nearby visibility and box normals. It can move along the active level set with the Lagrangian curvature and a correction back to that level. We still try the ordinary unrestricted model. The branch residual allows these additional reactions. Neither a branch pass nor a small change in objective is counted as an ordinary pass.
- A candidate needs $d^Tp>10^{-14}$. We reject zero overlap. For a small positive overlap in the directional model we can try moving the free angles along its derivative and then re-evaluate the entire design. This numerical floor does not specify useful service. The [additional control](service/README.md) directly constrains the two powers.

## Which record is plotted?

[The files for individual settings](results/) contain one row per channel in the embedded `csv` field, two complex physical witnesses for seed 1 and any additional signal powers needed for reuse. `origin` labels the incoming solution. `reason` and all local residuals refer to the local solve **before** the last candidate comparison. [The settings table](settings.csv) gives the preceding, local and chosen means and standard errors. The suffix `gain_se` uses the sample standard deviation of 100 paired changes divided by ten. These are Monte Carlo errors at the given settings.

[The selection step](joint_status.py) admits candidates only from compatible configurations on the same channel, with permitted angle ranges. It scales the precoder if transmit power changes, recomputes the rate, checks overlap and applies the receiving objective weight. [The source table](selection.csv) stores the winning setting ID for each of 100 seeds per row. The receiving solution itself remains available. Comparisons of nested feasible sets therefore include useful designs already found for the smaller set. This costs extra trials and can favor a setting with more eligible inputs. A design selected from another setting has no general stationarity guarantee under the receiving objective. [The post-selection check](selected/README.md) recalculates these residuals and tests both sides of each free Euler coordinate. Its results define the starting population for [receiving-setting optimization](receiving/README.md).

## Checks and fresh solves

Run these from this directory with the [replay environment](../../README.md). `joint_figures.py` checks or redraws the first joint selection. For the combined panel set, use the [merge commands](receiving/final/README.md).

```text
python -B test_curvature.py
python -B joint_status.py
python -B joint_figures.py
python -B joint_figures.py --output new-plots
```

[The MATLAB replay](review_joint.m) reconstructs all channel-level comparisons using saved component powers where required. It additionally rebuilds channels, gains, design constraints and gradients for the incoming, local and selected solutions of seed 1 for all 390 settings. During generation the 39,000 local terminal designs were independently checked from full complex beam transfers. [Summaries by interval](native/) report the coverage and the largest discrepancies. Compact witness replay and full physical verification have different coverage.

For a new run **through the combined results**, follow the [complete chain from the same channel bank](regeneration/combined/GUIDE.zh.md). This includes refinement at each destination setting, transfer rounds and checks around visibility boundaries. The [joint-angle supplement](receiving/coupled/README.md) is an additional sensitivity test with its own adoption thresholds.

To regenerate **through the first joint selection** from channel inputs, follow the [four commands](regeneration/README.md). The [isolated run](regeneration/independent/README.md) tests that scope. Subsequent stages have their own stored upstream inputs and replay commands. Start with `python -B -m regeneration.primary ../primary-run`, then run the refinement study with `--mat`. The primary command does not read previous plot measurements. Use the resulting sibling directories as follows.

```text
python -B checkpoint.py ../primary-run ../target-run --id 42 --seeds 1 --exchange one.mat
python -B rolling.py ../primary-run ../target-run new-bank --start 0 --stop 390 --mat
```

The intervals in `rolling.py` index the fixed work order in [checkpoint.py](checkpoint.py). They do not index the numeric setting IDs directly. Each output file stores its actual ID. `--start 0 --stop 1` runs the 100 paired channels of setting 42. Keep the MATLAB exchange option for independent checks of all states. For an individual standalone solve from a saved physical input use [the six-study command](../../RUN.md).
