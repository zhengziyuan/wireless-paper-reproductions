# Two-timescale movable arrays

[中文实验指南](GUIDE.zh.md) · [Recovered parameters](PROVENANCE.md) · [Derivations](MATH.md) · Preprint arXiv 2410.05912v2 · [Earlier independent reconstruction](../../strict/validation/two-timescale-ma-20261229/README.md)

**使用原作者仿真中保留的 50 组布局和每组 10 次散射，重算可移动阵列的慢尺度位置和快尺度波束。** 图 11 的八天线、七用户 MA-ZF 结果为 42.47184 bit/s/Hz，原图约 42.4720。此前独立重建为 35.4302。方向生成方式、阵元顺序和初始间距都会影响结论。保留两套实验使这些因素可以单独核查。

The central question in *Two-Timescale Design for Movable Antenna-Enabled Multiuser MIMO Systems* by Ziyuan Zheng, Qingqing Wu, Wen Chen and Guojie Hu is whether array positions chosen on slow channel statistics can improve rates under simple instantaneous precoders. This release reconstructs the two position algorithms, evaluates simulated log rates separately from the objectives they optimize, and supplies matched controls and improved solvers.

## New simulation figures

All principal rates below are numerical simulations. No hardware measurements are used. [curves.py](curves.py) reads the solved arrays, channel-rate summaries and feasible beam candidates, with no dependence on figure readings. [plots.py](plots.py) renders the primary tables. A separate [forensic comparison](comparisons.json) keeps the historical coordinates. A small difference from a published curve is evidence about implementation choices, with no bearing on feasibility by itself.

| Figures | Data and units | Run definition |
|---|---|---|
| [3–4](plots/convergence.svg) | [3](curves/fig03.csv) · [4](curves/fig04.csv) · sweep | Original coordinate updates. Separate sample log rate, last lower model and updated statistical criterion. |
| [5–6](plots/power.svg) | [5](curves/fig05.csv) · [6](curves/fig06.csv) · dBm | Joint positions with postchecks. Fixed MRT and joint beams retain the best instantaneous feasible candidates. Fixed ZF uses water filling. |
| [7–8](plots/factor.svg) | [7](curves/fig07.csv) · [8](curves/fig08.csv) · dB | Same comparison over channel factors at 1 W. |
| [9–10](plots/area.svg) | [9](curves/fig09.csv) · [10](curves/fig10.csv) · wavelengths | Coupled region and spread pitch. |
| [11–12](plots/users.svg) | [11](curves/fig11.csv) · [12](curves/fig12.csv) · users | Jointly refined positions, physical amplitude-transform MRT and nonnegative fixed ZF. |
| [13–16](plots/spatial.svg) | [13](curves/fig13.csv) · [14](curves/fig14.csv) · [15](curves/fig15.csv) · [16](curves/fig16.csv) · sweep | Every scatter draw is scored. Independent, Bessel and sinc channels share the same slow array. |
| [17–18](plots/position.svg) | [17](curves/fig17.csv) · metres · [18](curves/fig18.csv) · wavelengths | Position estimates enter the slow design. Actuator commands have worst-case reserves for both axes. |
| [19–20](plots/grid.svg) | [19](curves/fig19.csv) · [20](curves/fig20.csv) · sites per axis | Complete set enumeration at D=3,4 and local search thereafter, with two continuous controls. |

The `value` column is the plotted ordinate in bit/s/Hz. The `se` column uses the 50 layout means when available. The `calculation` column specifies the estimator or optimization policy. Horizontal reference lines for continuous placements repeat a single simulation across D. The main figure set has no historical chart values. The [unseen-layout panel](plots/validation.svg) takes paired differences from [its independent simulation](heldout/).

![Feasible mobile and fixed controls across transmit powers](plots/power.svg)

## Start here

Use the [replay dependencies](../../requirements.txt). Run commands from this directory in a complete checkout. Python needs NumPy and SciPy. The released numerical inputs suffice for all core experiments. The historical source scripts, CVX and original MAT containers are unnecessary. The short test below includes an original-length low-factor placement, both fixed-array inner problems, physical endpoint checks, numerical gradient checks and chart regeneration.

```sh
python -B test_ma_origin.py
python -B recheck.py p-100-30
python -B gradient_test.py
```

To replay the power-panel operating point near the top of Fig. 5 including the independent multi-start controls, use the next command. It writes a new result only when an output path is requested. The design can take several minutes depending on the linear algebra library. For a quick example of the slow placement algorithm alone, run the two-layout command.

```sh
python -B reproduce.py p-100-30 --extended
python -B retain_fixed.py p-100-30
python -B historical.py k-6-0 --geometries 2
```

Independent MATLAB checks run in base R2022b. The first call recomputes both 30 dBm points, including the recovered 50×10 sample set. The second checks physical endpoints, power and minimum spacing on refined designs. The remaining functions test conditional ZF rates, analytical gradients via numerical differences, beam witnesses and grid scores.

```matlab
check_archive
check_archive([], {'p-6-30','p-100-30'}, true)
check_law
check_extensions
check_slow_design
```

## Reading the evidence

- The [source settings](plan.py) fix the abscissas first. The [reference reader](references.py) joins the earlier EPS and preprint coordinates only after computation. The original graphics are excluded.
- A rate from the original formula can diagnose how a plotted value arose. When that formula relaxes power feasibility, it remains in a distinct column. Power-corrected curves always enforce nonnegativity.
- The main population is 50 simulated layouts with 10 stored channel draws each. Identical settings appearing in several figures share one solve. The geometry, scatter, pitch and sample count differ from the earlier 100×1,000 reconstruction, which remains available for sensitivity checks.
- All rates are in bit/s/Hz. The standard error uses 50 layout means as the units. In a paired comparison we first subtract the layout means. The repeated draws and adjoining power points are dependent.
- The registered default is 1 W, N=6 transmit antennas and M=5 users, with two rows, half-wave minimum spacing and a two-wavelength starting pitch. The moderate and strong factors are 6 and 100 in linear units. All other parameters and interpretations are in [the provenance table](PROVENANCE.md).

## Operating-point keys

| Figures | Reproducible example | Meaning |
|---|---|---|
| 3–6 | `p-100-30` | Power at 30 dBm, linear κ=100. Both 30 dBm settings include 600 actual sweeps. |
| 7–8 | `k-4-40` | Four antennas at 20 dB. The last key component is dB + 20. The six-antenna 20 dB point reuses `p-100-30`. |
| 9–10 | `a-6-6-5`, `pitch-6-6-5` | N=6, κ=6 and 0.5 wavelength pitch. Coupled window versus fixed A=2. |
| 11–12 | `m-8-100-7` | N=8, κ=100, seven users. The six-antenna five-user points reuse the 30 dBm solutions. |
| 13–16 | `s-8-15`, `k-6-35` | Fifteen dB, eight or six antennas. Both use five users. |
| 17–18 | `python -B sensitivity.py` | All 51 user and actuator displacements in each configuration. |
| 19–20 | `python -B grids.py 6` | Exhaustive small grids and the additional dense-grid placement algorithm. |

The [underlying statistics](inputs/checks.json) include conversion residuals. Where an original file pair is available, the optional converter compares independent fields by name and numeric shape.

```sh
python -B channels.py --positions pos_user_gene_500.mat --scatter H_NLoS_gene.mat
```

## Historical diagnostics

The traces preserve **rate summaries for all 600 actual sweeps**, together with the solved final arrays. A full recomputation recreates all intermediate arrays in memory. The data files never contain a moving average in place of an actual point.

| Column in the [historical comparison tables](tables/) | How to interpret it |
|---|---|
| `figure`, `panel`, `curve`, `x` | Article ID, subpanel, legend entry and horizontal coordinate. The subpanel uses κ, dB or antenna count according to the study. |
| `reference` | Coordinate decoded separately from the preprint or figure data. An empty cell means the point has no individual reference. |
| `source`, `difference` | Source-like replay or stated reconstruction and its signed difference from the reference. The power and factor panels use a frozen lower model for the iterative fixed comparators and a relaxed value for fixed ZF. |
| `se` | Between-layout standard error of the source values when layout means are available. |
| `physical` | Feasible simulated rates for the power, factor and loading panels. This includes recomputing the true rate after an iterative subproblem. |
| `optimized` | First-pass joint array refinement, the independent multi-start fixed baseline, feasible ZF water filling or guarded placement for the error panels. The primary power and factor panels add per-draw retention. |
| `polished` | Refined mobile rate after the constrained second-order and contact checks on flagged designs. Changes are confined to the affected layouts. |
| `paired_se` | Standard error of the optimized-minus-physical change for Figs. 5–12, or the original protocol's change from zero for Figs. 17–18. |
| `alternative` | Updated slow objective in Figs. 3–4, earlier implementation of the fixed iterative benchmarks, pitch-only control, last correlated draw, or the refined unguarded array in the displacement tests. |

The six scripts below recompute the endpoint audits, regenerate every comparison table and SVG in memory, and check the numerical summary. They leave retained files unchanged.

```sh
python -B quality.py --all
python -B check_positions.py
python -B tables.py
python -B curves.py
python -B plots.py
python -B findings.py
```

The table keys can also drive individual scientific experiments. These examples test an unseen population, fresh fading on the same population, one noisy observation, mobile arrays under drift, and the full ordered grid for a single user layout. Fresh Gaussian draws use a PCG64 stream per layout with seed components 241005912, 2 and its zero-based index. Prefixes share identical draws across array sizes and loads. For a timing comparison, set the BLAS library to a single thread before launching Python.

```sh
python -B improve.py p-100-30 --held-out
python -B resample.py p-100-30
python -B measurement.py 6 50
python -B curvature.py
python -B contacts.py
python -B sensitivity.py
python -B finite.py 6 0
python -B variant.py
python -B retain_fixed.py p-100-30
```


## Interpreting the grid comparison

The [earlier complete statistical enumeration](../../strict/validation/two-timescale-ma-20261229/sets/README.md) covers every grid size on independent layouts. This release adds an experiment on the recovered population. The two approaches use different simulated inputs and answer different questions.

- [Continuous positioning](continuous.py) runs the paper's coordinate updates in the grid's actual bounding box. Both methods start at pitch 1.6. [A second continuous solution](grids.py) uses joint gradient refinement from two deterministic pitches.
- The four-antenna window spans [−1.6, 1.6] on both axes. The six-antenna window extends the upper y limit to 2.4. All grid endpoints are included. When shifting a centered array to the rectangle's center, the slow criterion stays invariant. We recompute physical rates after the shift.
- At D=3 and 4 the recovered-population search examines every unordered feasible set. At larger D it tests one-element moves, warm starts from the rounded continuous policy and includes coarser choices wherever the grids nest. Only these first two sizes receive an exhaustive claim on the recovered layouts.
- For D=3 the [ordered experiment](finite.py) compares designs chosen using the slow objective with two selectors using all ten channel draws. The first keeps that set and chooses its best ordering. The other chooses both the set and its order. The full search has 3,024 assignments per four-antenna layout and 60,480 per six-antenna layout. Independent fast-channel evaluation follows all decisions.

| N, method | Statistical selection | Order only | Full selection | Fresh statistical | Fresh order | Fresh full |
|---|---:|---:|---:|---:|---:|---:|
| 4, MRT | 10.9082 | 11.4301 | 11.5039 | 10.9382 | 10.9414 | 10.9280 |
| 4, ZF | 19.9230 | 20.0955 | 20.1141 | 19.9565 | 19.9601 | 19.9530 |
| 6, MRT | 10.8612 | 11.2451 | 11.2902 | 10.8816 | 10.8807 | 10.8662 |
| 6, ZF | 28.4894 | 29.0628 | 29.0896 | 28.5149 | 28.5147 | 28.5013 |

Each row is a mean over 50 layouts. Columns 2–4 use the original ten fields. Columns 5–7 use 1,000 fresh fields per layout with positions and labels held fixed. A six-antenna ZF gain of about 0.60 on the selection data becomes a difference of about −0.014 on new draws. Part of the apparent gain can come from assigning the favorable finite-sample scatter rows to particular antennas. The paired errors in [findings.json](findings.json) characterize that comparison. These selectors use information unavailable to the slow controller.

```sh
python -B continuous.py
python -B grids.py 4
python -B grids.py 6
python -B finite.py 4 0
```


## Does position adaptation help on new channels?

At 30 dBm, compare the refined solution with the source-like position algorithm on the same 50 layouts. Both use identical MRT or ZF power policies and the same 1,000 fresh channel draws per layout. The arrays were selected before scoring. Every number after ± in this table is one paired standard error in bit/s/Hz.

| κ | Mobile policy | Refined minus historical | Refined minus half-wave, same policy |
|---:|---|---:|---:|
| 100 | MRT | +1.945 ± 0.390 | +15.088 ± 0.540 |
| 100 | ZF | +0.935 ± 0.125 | +16.023 ± 0.729 |
| 6 | MRT | +0.499 ± 0.111 | +6.594 ± 0.244 |
| 6 | ZF | +1.130 ± 0.149 | +10.443 ± 0.416 |

The [39 fresh-channel evaluations](fresh/) reuse earlier layout decisions and perturb only fast fading. A second [independent evaluation](heldout/) uses layouts 51–100. For those placements the optimizer sees the new layouts' directions and gains and starts from two deterministic lattices. It has no access to the stored samples. At κ=100, N=6, M=5 the matched half-wave gains on the unseen layouts are 14.33 under MRT and 16.16 under ZF using the archived projection. Under the Cartesian projection the gains are 13.57 and 12.96. The comparison against the fixed two-wavelength lattice tests adaptation beyond simply providing a wider aperture. These matched beam policies answer a separate question from comparison against the power-optimized fixed schemes.

![Paired gains from the unseen layouts, with two standard errors](plots/validation.svg)

### Checking convergence claims

Of the 10,000 joint first-pass positions, 9,994 passed the independently recomputed first-order checks. All six flags were MRT cases. The [second-order solve](second_stage.json) cleared three. An [active-constraint solve](contacts.json) cleared the other three. The last three returned feasible stationary arrays with residuals below 10⁻¹². The first-pass arrays are retained. The `polished` column changes only the affected layouts using the [selection rule](contacts.py). Numerical convergence here means satisfaction of local residual, feasibility and tolerance checks.

A guarded array reserves enough space for any per-axis displacement up to 0.05 wavelengths. At that amplitude, 18 out of 50 six-antenna ZF layouts with the refined unguarded policy violate a boundary or spacing constraint. The guarded policy has no such violations. Their corresponding mean rates are 33.531 and 33.368 bit/s/Hz. Retaining a rate for an infeasible realized placement diagnoses the cost of the violation. It does not certify a deployable command.


## Sampling and spatial correlation

[Matched spatial traces](results/s-8-15.json) use identical trajectories and Gaussian draws across independent, Bessel and sinc kernels. The [archived correlated-driver slice](variant.json) is a separate experiment with layouts 26–50, a 1.5-wavelength pitch and κ=15 dB. Computing a rate after the sample loop uses only draw ten. At sweep 600 this exceeds the mean of all ten by 0.2498 bit/s/Hz under the Bessel law and 0.2281 under the sinc law. The maximum absolute differences over sweeps 1–600 are 0.3453 and 0.3681. This quantifies a concrete implementation effect on that slice. It does not identify which code generated every published point.

An antenna covariance acts in N dimensions and the ZF user factors act in M dimensions. The [conditional calculation](MATH.md) avoids an incompatible product. At sweep 600 with N=6, M=5, κ=6 and a Bessel kernel, the average ZF estimates from [the conditional experiment](conditional/p-6-30.json) are 30.6621 as a lower bound, 31.0799 by integration and 31.4011 as an upper bound. Both inequalities concern the conditional expectation. Estimation still samples the interfering channels. The six antenna and eight antenna sweeps stay separate.


## Independent checks

| Check | Scope and outcome |
|---|---|
| [Element-by-element MATLAB implementation](checks/matlab-slow.json) | First layout at each of five representative settings. All ten MRT/ZF first-stop indices match the Python results. Across 39,682 coordinate moves the largest final position discrepancy is below 6×10⁻¹³ wavelengths. |
| [Historical terminals](checks/matlab-historical.json) | 136 settings. MATLAB recomputed 136,000 mobile sample rates, the fixed ZF costs and allocations and the stored MRT powers. Maximum absolute discrepancy across the tracked quantities is below 2.2×10⁻¹². |
| [Jointly refined terminals](checks/matlab-refined.json) | 100 settings and 100,000 mobile sample rates, with a maximum layout-mean discrepancy below 7×10⁻¹⁴ bit/s/Hz. |
| [Beam and gradient witnesses](checks/matlab-controls.json) | 1,170 fixed beam checks from layout one, 42,400 coordinate derivatives on selected solutions, 26,000 grid scores and all six corrected arrays. Maximum first-order residual from numerical gradients was 3.33×10⁻⁵ before the extra six checks. Each of the six was below 10⁻⁷. |
| [Conditional channel check](checks/matlab-law.json) | 24,000 physical scores, including the final draw alone. Independent determinant-based adaptive quadrature checks 24 individual conditional laws. Maximum difference across the recorded checks is below 4×10⁻¹⁴. |
| [Python derivative checks](checks/derivatives.json) | 1,152 coordinate derivatives from three independent calculations. The maximum difference from fourth-order central differences is below 3.1×10⁻⁹. |

The MATLAB commands in the introduction are short examples. To reproduce the complete terminal checks from these files, use the following selections in this directory. File order affects only the order of the returned rows. MATLAB uses independent null spaces, physical projections, rate formulas and numeric gradient checks. The extra trajectory solver implements both continuous-coordinate updates from the input geometry.

```matlab
a = dir(fullfile('results','*.json'));
histKeys = erase({a.name},'.json');
b = dir(fullfile('refined','*.json'));
jointKeys = erase({b.name},'.json');
c = dir(fullfile('beam-qt','*.json'));
beamKeys = erase({c.name},'.json');
histReport = check_archive([],histKeys,false);
jointReport = check_archive([],jointKeys,true);
beamReport = check_extensions([],beamKeys);
lawReport = check_law;
trajectoryReport = check_slow_design;
```

The code and newly computed plots use the repository's original-code license. Article artwork, historical source archives and external solver code are excluded.


## What still differs from earlier plots

The [historical branch comparison](findings.json) has 200 mobile ordinates for Figs. 5–12, counting repeated settings at their plotted locations. Of these, 131 differ by at most 0.001 and 142 by at most 0.01 bit/s/Hz. The maximum mobile differences on Figs. 5, 7 and 8 are 0.00171, 0.00142 and 0.00049. On Fig. 6 the 30 dBm ZF point at κ=6 differs by 0.103. The motion-region branch remains less certain. For Fig. 10, changing only pitch reduces the average absolute ZF difference from 0.6134 to 0.1496, but a discrepancy above 1.5 remains. The main figure explicitly couples aperture and pitch at every point.

The historical curves for Figs. 17–20 still differ substantially. At zero error, for example, the six-antenna ZF baseline is 32.6693 while the graphical reading is 35.2341. We have no definitive reconstruction of the old plotting protocol. A [dimensional test](check_units.py) retains the original nominal commands. At wavelength 0.05 m, the 0.05-wavelength error means 0.0025 m. For six antennas, MRT yields 17.3877 at that error. Deliberately entering 0.05 m produces 7.3746. With correct units, instantaneous ZF yields 32.5589, while stale ZF beams yield 25.5073. This sensitivity does not establish that an old script made either mistake. Fault-injection results are confined to [the audit](checks/audit.json).

The [diagnostic tables](tables/) include the fixed ZF relaxation. Of 30,500 evaluated setting/channel pairs, 5,029 have at least one stream below −10⁻¹² W under that relaxation. At 1 W and κ=100 the affected count is 71/500, and enforcing physical powers reduces the value from 17.93308 to 17.88480. Each new figure uses nonnegative allocations.


## Retaining feasible beam candidates

A multi-start WMMSE run can settle at a lower local optimum than the original feasible-start quadratic transform. The [final fixed-array control](retain_fixed.py) compares the independent multi-start beam with the historical transform endpoint, a WMMSE solve initialized at that endpoint, the strongest retained fixed MRT beam and nonnegative ZF water filling. It compares feasible rates **per instantaneous channel**, using the same transmit budget and current CSI. It never chooses an operating point using the average of later draws. The [retained records](retained/) list the chosen index per draw, the ranking of the candidates, sample witnesses and paired layout differences.

| 30 dBm, 6 antennas and 5 users | κ = 100 | κ = 6 |
|---|---:|---:|
| Jointly refined MA-MRT | 20.99557 | 12.47766 |
| Jointly refined MA-ZF | 33.63846 | 32.03166 |
| Retained fixed MRT | 14.59762 | 12.67599 |
| Fixed ZF with nonnegative powers | 17.88480 | 21.63075 |
| Fixed joint QT endpoint | 23.52586 | 24.59004 |
| Independent multi-start WMMSE | 23.22444 | 24.10314 |
| Retained joint fixed beam | 23.62788 | 24.64418 |

For κ=100 the best joint fixed beam came from the independent starts on 69 draws and the extra QT-initialized branch on 431. For κ=6 the counts are 64 and 436. MA-ZF exceeds the retained joint fixed control here by 10.01 and 7.39 bit/s/Hz. MA-MRT falls below that joint control at both settings. The architecture supports gains under matched simple beam policies, and the choice of baseline changes their size. The retained comparison is a feasible local benchmark.

Across the 39 settings the restored fixed QT beam and the four-start solution were recalculated before retention, with a maximum layout-mean difference below 8×10⁻¹⁵ from their earlier records. The additional QT-initialized branch had no cap events. In the separate preliminary amplitude updates for the MRT control, 25 attempts reached their iteration cap. The power-simplex stage checked all 19,500 outputs with maximum feasible directional derivative below 10⁻⁵. See [the numerical summary](findings.json) for caps of independent starts and the [retained records](retained/) for the final comparison.

