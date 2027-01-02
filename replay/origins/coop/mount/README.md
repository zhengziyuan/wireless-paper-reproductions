# Panel orientation and the weakest satellite link

[Paper reconstruction](../propagation/README.md) · [Direction factors and proof in Chinese](NORMAL.zh.md) · [A clearance correction](../elevated/README.md) · [All 960 comparisons](comparisons.csv) · [Solver diagnostics](stops.csv)

**At the last protection setting of Figure 4**, the six-user minimum SINR of AP-AO is 13.42315 with the original reflection gain. Applying cosine power factors at the user-facing mount gives 6.23005. A common tilted mount brings it to 10.60459. Each value comes from a new phase and transmit calculation. Satellite location still determines the comparison to a single spacecraft. All antenna-pattern assumptions here are sensitivity tests. No hardware measurement is inferred.

![Three-satellite, six-user results with five panel models](thresholds.svg)

## Separate the geometry and the response

Fix the three LEO positions and six terminals of the [signed, spherical last-leg experiment](../propagation/MODEL.md). Use one 5 × 5 panel of reflecting subsurfaces per terminal. The common mounting normal of each panel accounts for all four possible incoming LEO directions. These are the three in the cooperative geometry and the extra single-satellite location. The same normal is reused for the respective single-satellite tests, independent of channel factor or leakage threshold.

Let $n$ point out of the panel, $u$ toward the local terminal and $s$ toward the incident source. Use the power factor $F=[n^Ts]_+^q [n^Tu]_+^q$ when enabled. Both the LEO and the GEO reflected path powers change, including their scattered components. The [small geometric dual](NORMAL.zh.md) bounds the weakest angle factor across the LEO sources. The worst cosine product rises from approximately 0.000153 to 0.437 across the six sites. Only this **geometric** objective is certified by the direction calculation. The end-to-end SINR also depends on interference, leakage and the phase optimization.

| Record | Panel normal | Power pattern | Minimum SINR | Sum rate (bit/s/Hz) |
| --- | --- | --- | ---: | ---: |
| [sphere](rates-sphere.csv) | Toward the user | Fixed gain | 13.42315 | 23.10189 |
| [rotated](rates-rotated.csv) | Common maximin | Fixed gain | 13.33819 | 23.05075 |
| [front](rates-front.csv) | Toward the user | Cosine | 6.23005 | 17.12403 |
| [tilted](rates-tilted.csv) | Common maximin | Cosine | 10.60459 | 21.21975 |
| [narrow](rates-narrow.csv) | Common maximin | Cosine cubed | 7.94222 | 18.96380 |

This table uses `M046` with 50 W and 16 transmit elements on each LEO, a LEO Rician factor of 20 dB, a terrestrial factor of 10 dB and a protected-receiver limit of 0.12 times its noise power. Ratios and individual SINRs are linear. Sum rate uses all six individual values. In the full 120-setting comparison, `tilted` improves AP-AO over `front` at 120 settings. For MR-TTS-TS there are 106 improvements and 14 declines. The direction objective alone does not predict the result.

Changing the mounting angle changes every subsurface coordinate. [pointing.py](pointing.py) recomputes incident steering and the spherical terminal leg, including the first-order term. The initial commands compensate for the common last-leg phase shift. A tilt still changes relative angles of multiple sources. The aperture response uses the reference point for gain. See the [variation across the panel](geometry.json). The paper's zero-altitude coordinates also put part of the ideal reflecting aperture below the reference sphere. [A separate experiment](../elevated/README.md) checks raised terminals and panels.

## Compare like resources

The grid spans 12 protection levels, two LEO factors and two phase-based schemes shared by the single and cooperative systems. There are 24 cooperative configurations and 96 single-satellite configurations, the latter covering two latitudes and two array shapes. Each side has 150 W and 48 transmit elements in total. Within the three-satellite design we enforce a separate 50 W cap on each transmitter.

* Counting both 6 × 8 and 4 × 12 single arrays individually, the cooperative design wins **96 of 96** minimum-SINR comparisons at latitude 1.25° and **12 of 96** at 2.5° in each of the five models. All 12 latter cases use MR-TTS-TS, the 4 × 12 single array and a 20 dB LEO factor. The [rate comparison](cooperation.csv) gives the same counts.
* Selecting the [stronger single array by minimum SINR](stronger-single.csv) for each setting leaves **48 of 48** wins at 1.25° and **0 of 48** at 2.5° for each model. This second benchmark permits adaptation of the array shape. Its sum rate uses the same selected physical design. Counts share geometries and thresholds and do not estimate a probability of winning.

![Comparison to 1.25 degrees](near.svg)

![Comparison to 2.5 degrees](far.svg)

![Rates for the five panel responses](rates.svg)

## What to reproduce

In this directory, use the [replay environment](../../../RUN.md) with one BLAS thread. The command below requires a new target directory and reads only programs.

```sh
python -B from_geometry.py new-site --states
```

The script recomputes 600 configurations including the reference, 1,920 endpoints, nine CSVs and four SVGs. The tested source-only run matched all 13 products byte for byte. A separate check uses the [saved physical controls](states) and the [nominal bank](../propagation/sphere/states). For each of the four additional profiles, MATLAB constructs the link geometry, rebuilds the moments and checks 384 physical endpoints. Run `check_mount('tilted')` in MATLAB here and replace the argument with `'front'`, `'rotated'` or `'narrow'` to repeat. See [recorded discrepancies](native).

All final fixed-phase power brackets meet the numerical tolerance in this experiment. The largest relative gap in each profile and every missed phase stop remain in [stops.csv](stops.csv). For example, `narrow/M066` with AP-AO ends at 2.29932 with a fixed-phase gap near $1.37\times10^{-7}$, yet **none of its three starts** passed the full stopping rule. An intermediate power calculation can fail even if the last one passes. The next checks keep this first version available.

## Giving the power constraints some room

MATLAB and Python recompute the same controls independently. Tiny positive violations can be hidden by a tolerance. The largest observed positive excesses were about $4.05\times10^{-8}$ W in per-satellite power and $1.52\times10^{-9}$ in the protected link's normalized interference. We therefore also give a setting strictly inside both constraints. Multiply all **powers** by $\beta=0.999999$, or the transmit amplitudes by $\sqrt{\beta}$, and leave the phases alone.

For useful power $S$, self and multiuser leakage $I$, and fixed disturbance $N>0$,

$$
\beta\gamma\leq\gamma'=\frac{\beta S}{\beta I+N}\leq\gamma,\qquad \gamma=\frac{S}{I+N}.
$$

Both transmit power and interference delivered to the protected terminal scale linearly. [power_margin.py](power_margin.py) widens the intervals using the per-profile maximum absolute differences between the two implementations, rounded up with extra padding. It checks the limits after scaling and bounds the sum rate by applying $\log_2(1+x)$ to each user's interval. Across [1,536 endpoints](strict.csv) the smallest remaining margins are $4.97\times10^{-5}$ W or more and $8.48\times10^{-9}$ or more, respectively. Every [paired comparison](strict-pairs.csv) retains its sign for both metrics, with 432 wins for the three satellites and 336 for the single satellite. Run `python -B power_margin.py` to check the saved tables. These are finite-run checks under the stated channel model. They do not quantify hardware uncertainty.


## Check every beam update

A final power bound can hide a poor intermediate solve. This issue arose in the **new Python implementation**. The [original protocol](../propagation/README.md) and its stopping records remain available. For AP-AO we kept the same three initial phase vectors and required a bound at **every** beam update. The experiment covers the 216 main configurations and 480 controls with alternate mountings.

Given a feasible minimum $L$ and a fixed-phase power upper bound $U$, require

$$
-10^{-9}\ \leq\ \frac{U-L}{\max(1,U)}\ \leq\ 2\times10^{-7}.
$$

On failure, [stage_prices.py](stage_prices.py) adds linear inequalities for the maximizing beam at the current prices. At target SINR $\gamma$, let $\xi=\gamma/(1+\gamma)$. The requirement that a stream's weighted useful signal $s^\top t$ divided by its weighted total power and resource charge be at most $\xi$ is

$$
(s-\xi a)^\top t-\xi c^\top\rho\leq0,
$$

where $a$ includes the desired term, $c$ gives the resource costs, and $t,\rho$ are the normalized user and resource prices. Each tested direction adds a necessary inequality. A finite collection cannot prove the bound for every direction. After each [price update](../propagation/wave_prices.py) we therefore maximize again over all directions and independently compute a feasible allocation. We also try resetting prices when a previous iterate supplied the first start. Only a result passing the gap and feasibility tests can continue.

* [All 2,088 starts](stage-audit.csv) now pass, with 4,701 beam updates. The largest normalized gap in the new trajectories is $1.779\times10^{-7}$ or less. This guarantee concerns the **fixed-phase steps**. A relative stopping rule for an alternating search cannot establish joint optimality.
* [Eight interventions](stage-repairs.csv) occurred. Six selected a reset, two selected added inequalities. At the first step of `sphere/S086`, start 0, the interval $[11.39510,174.79109]$ shrank to $[11.708757475,11.708757539]$. The initially loose interval says little about how far from optimal the actual SINR was.
* [Recomputed endpoints](stage-changes.csv) include the AP-AO control and any dependent PA controls. The selected AP-AO value increased by $1.18\times10^{-7}$ at `sphere/M006` and $3.14\times10^{-7}$ at `narrow/M066`. Both selected single-satellite results stayed unchanged. [MATLAB](steps-native.json) checked all eight resulting states. Its largest absolute difference in the weakest-user SINR was $1.43\times10^{-7}$, comparable to the small changes themselves. We use the correction for the reliability of the steps, without claiming a measurable rate improvement.

```sh
python -B stage_prices.py new-steps
python -B stage_report.py --from-runs new-steps
python -B stage_report.py
```

Add `--focus` to the first command for the four affected configurations only, using another new directory. The second command requires all 696. The third verifies the stored audit and retained controls. In MATLAB run `check_mount('guarded')`. The [height experiment](../elevated/README.md) tests a different geometry and includes its own safeguards.

