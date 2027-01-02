# How much of the sensing pattern can a beam change recover?

[Back to the 16 figures](../README.md) · [Derivation and support inequality](METHOD.md) · [中文推导](DERIVATION.zh.md) · [Protected designs](checked.csv) · [Numerical bounds](certificates/bounds.csv)

At 30 dBm and exponent 2, the 100 joint-rotation designs score **0.22864** on the sampled grid and **0.86784** on the same scene measured over solid angle. Both scores use the *same physical fields*. A beam redesign brings the second score down to **0.86451**, while keeping each user's SINR and the illumination at each marked direction at least as high in the final numerical check. This matters if the application calls for coverage between the marked directions. The added cost function is a sensitivity study. The original grid and all 16 paper comparisons remain available.

![Service tests and bounds for 600 designs](protected.svg)

## What was held fixed

Each [input](reference) specifies one physical waveform and installation from the [first joint selection](../coordinates.csv) for one of six configurations (IDs 42–47) and one of 100 matched channel draws. The base station and surface rotations, surface phases, locations, channel realization and transmit budget stay fixed. The target covers two azimuth/elevation rectangles. Integrals are uniform in solid angle with the coherent sum of the direct and reflected fields. The directional power therefore includes their interference. The 66 discrete grid samples and the new integral each refit their own scale.

For a fixed pose, four transmit ports give a 16-dimensional real description of the Hermitian covariance. [Angular moments](solid.py) make the repeated beam search small. A homogeneous [convex covariance program](covariance.py) yields candidate beams. Recover one communication beam per user and transfer any positive semidefinite remainder to the sensing signal. This preserves useful signal and total covariance in exact arithmetic. The associated support inequality gives a lower bound on the error attainable by **any** feasible beam at this pose on the specified integration rule. A tested feasible beam gives an upper bound.

## Compare the two numerical versions

* [First search](designs.csv) and [initial summary](policies.csv) accept normalized margins down to $-10^{-8}$. On reevaluation, 130 of 600 designs have at least one slightly negative margin, as low as $-6.08\times10^{-9}$. This tolerance matters for claims of exact service preservation.
* [Revised search](feasible.py) tests corrections on the power sphere, improvements to the support direction, and direct complex beam updates when necessary. A candidate must pass all four recomputed service margins. The reference remains available. See [actions and margins](checked.csv) and [threshold counts](widths.csv).
* The revised maximum interval width is $5.09\times10^{-7}$. All 600 widths are at most $10^{-6}$, up from 585. Of these, 59 retain a reference beam. The interval applies to the fixed quadrature, channels and installations. A second quadrature provides a sensitivity check. Neither calculation bounds continuous integration error or determines the best rotation.

| Base / surface | Band error before | After | Paired decrease ± SE | Better on band | Worse on grid |
| --- | ---: | ---: | ---: | ---: | ---: |
| Rotating / rotating | 0.86784 | 0.86451 | 0.00334 ± 0.00058 | 93 | 94 |
| Rotating / fixed | 0.92878 | 0.92166 | 0.00712 ± 0.00124 | 86 | 86 |
| Rotating / absent | 0.91946 | 0.91748 | 0.00197 ± 0.00032 | 74 | 72 |
| Fixed / rotating | 0.91667 | 0.91309 | 0.00358 ± 0.00068 | 93 | 91 |
| Fixed / fixed | 0.97992 | 0.97259 | 0.00733 ± 0.00136 | 91 | 85 |
| Fixed / absent | 0.97793 | 0.97620 | 0.00173 ± 0.00031 | 79 | 71 |

The last columns count changes larger than $10^{-6}$ out of 100. SE is the sample standard deviation of the paired decrease divided by 10. Full precision is in [protected.csv](protected.csv). The two marked samples $(36^\circ,27^\circ)$ and $(144^\circ,9^\circ)$ lie on the upper azimuth edges of the windows. Preserving power at both samples does not require the same out-of-window leakage or the same least-squares fit on the original grid. The joint-rotation row illustrates this trade-off. For ID 42 the grid NMSE here is 0.22864, before [receiving-setting refinements](../receiving/final/summary.csv) reduced that mean to 0.22355.

## Recompute

From this folder, with the repository dependencies installed, use a new output path. Restrict `solve` to complete groups of ten using `--first` and `--stop` (exclusive) if needed. Run `present` after all groups are complete. The initial search and the stricter support calculation both start from the inputs in `reference` and the channel model, with no figure or saved beam-redesign result required.

```text
python -B fresh_windows.py all ../new-sectors
```

A fresh solve regenerated all 600 first-pass and 600 strict design records. The JSON values matched the saved records. The six CSV files and both SVG files matched byte for byte in the recorded environment. Use the numerical checks below for other machines. Conic solver versions, linear algebra and floating-point arithmetic can change the choice among nearly identical beams.

```text
python -B sector_report.py
python -B feasible.py
python -B brackets.py
```

In MATLAB, run `check_solid(0,600,true)` and `check_interval(0,600,true)` from this folder to repeat the physical summation for every case. Omitting the arguments uses one integrated example per configuration while retaining the mechanical and link checks for the full set. The archived [first](native) and [second](support-native) passes integrated 1,200 and 600 designs respectively. Their largest discrepancies across the reported fields were below $2.5\times10^{-13}$ and $1.6\times10^{-9}$, respectively. Tiny signed differences at active boundaries depend on evaluation order. These are numerical checks.

![Original sampled metric and the initial solid angle study](windows.svg)
