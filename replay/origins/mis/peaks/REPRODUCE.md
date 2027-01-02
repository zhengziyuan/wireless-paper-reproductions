# Rebuild and test the fixed-schedule experiments

Run these commands in the directory containing this guide with the adjacent MIS modules and data left in place. Use Python 3.10 or later, NumPy and SciPy. The plots are SVG written with the standard library. No solver package, plotting library, network access or external raw data is required. For reproducible timing set the BLAS thread count to one before launching Python.

## Read-only checks

The first command runs all ten tests and verifies the released tables, phases and five SVGs in one invocation. The second additionally repeats every angular bound, including the decimal checks at the final protected solutions.

~~~sh
python -B verify_peaks.py
python -B verify_peaks.py --deep
~~~

For narrower checks use the individual programs.

~~~sh
python -B test_peaks.py
python -B peak_report.py
python -B peak_charts.py
python -B beam_panels.py
python -B local_gain.py
~~~

The ten unit tests cover a known three-row subproblem, an extra power inequality, analytical angular derivatives, derivatives and restoration of the power floors, rejection of a corrupted peak or threshold, high-precision voltage checks, the one-sided guard edges, independent minima of power and SINR, and the trust-region spectral shift. The report rebuilds all phase arrays and both scans. It checks the angular witnesses and uses the stored upper amplitudes for the short check. The chart and map commands regenerate all five SVGs and compare them with the distributed versions. The last command verifies the local improvement bounds.

Repeat the angular branch and bound for every design, including both initial schedules and the exchange control, with

~~~sh
python -B peak_report.py --deep
~~~

This checks intersections of the newly computed and archived per-target intervals. The maximizing direction need not be unique. Box counts, direction choices and the last decimals can depend on floating-point libraries. The separate design and dense meshes are evaluated even when both grids contain the same maximizing sample.

In MATLAB R2022b run

~~~matlab
q = check_peaks()
b = check_local()
~~~

The MATLAB code uses the two saved phase vectors, offsets and angular witnesses. It rebuilds the pair of complete scans, the nine target echoes in every position, the two link-budget SINRs, each active angle derivative and the 22,509 displayed map samples. It compares the summary, individual targets and matched grid-control table to the recomputed values, identifies the power and SINR minima independently and checks floor values against the source schedules. The angular upper bound itself comes from the Python subdivision.

## Fresh tables and figures

Choose new output directories. These commands use the saved complex phases and rerun the numerical enclosures. No plotted ordinate is read.

~~~sh
python -B peak_report.py --output new-tables
python -B peak_charts.py --input new-tables --output new-charts
python -B beam_panels.py --input new-tables --output new-maps
~~~

The [summary](summary.csv) reports the weakest metrics, gradient norm, weighted slack and trial counts. The [target table](targets.csv) gives all nine directions per design, including normalized signal, same-slot interference, SINR, gain over the corresponding baseline, peak witness, the multiplier mass and floor status. An active floor uses absolute log surplus below $10^{-7}$. The positive multiplier count uses a separate $10^{-10}$ threshold. The zero-based indices **weakest_power_target**, **weakest_sinr_target** and **archive_sinr_target** locate each minimum independently. The file name for a local design replaces the underscore with a hyphen. For example **floor851_fixed** maps to [floor851-fixed.json](floor851-fixed.json). Each [map row](beam-grid.csv) holds one target at one polar angle, followed by 61 azimuths in ascending order. The values are power in dB relative to that target's desired echo. The color scale saturates at its endpoints.

[controls.json](controls.json) points to the three inputs in the parent study. [enclosures.json](enclosures.json) gives the file name of every local endpoint. Each such record stores the real and imaginary parts of the 400 and 256 complex coefficients in row-major order. Indices of targets, slots and competing scan samples are zero-based. The chart labels T1 through T9 correspond to target indices 0 through 8. A rival index of $-1$ designates an angular direction free of the finite grid. The first nine scan entries are the exact target directions, followed by mesh rows with azimuth varying fastest.

## Solver reruns

The frozen inputs are [analytic](../contrast/path-analytic-70-2.json), [SINR 851](../contrast/path-sinr-851-70-2.json) and [the exchange result](../sector.json). Each solver command below starts from an existing record, writes to a fresh destination and leaves the archived outputs untouched. Changing a source path to a newly computed endpoint chains the stages explicitly.

~~~sh
python -B peak_solver.py --cap 90 --stages 8 --output new-grid-pilot.json
python -B sector_run.py --cap 90 --stages 9 --output new-move-pilot.json
python -B exchange_step.py grid-pilot.json --cap 785 --output new-grid-warm.json
python -B floor_steps.py ../contrast/path-sinr-851-70-2.json --cap 900 --mode sector --output new-floor851-warm.json
~~~

The finite-grid run stopped at its time allowance after 785 accepted steps without a metric reset. The original requested cap of 1,250 remains in the record. Setting the cap to 785 replays the completed budget without a machine-dependent time limit. For a time-limited stage use the completed iteration count. Steps that discover a missed rival and rejected proposals also count when present. A replay by iteration count can therefore have a different final stop label. Close floating-point ties and line-search branches can also produce different points on this nonconvex problem.

The second stage works from the same physical state, with the same signal floors when present. Here the SINR 851 command reads the archived first-stage endpoint. The analytic command includes both stages, using the original analytic schedule's powers. The two analytic stages accepted 174 and zero updates respectively. That case is retained as a useful failure of local peak search.

~~~sh
python -B fixed_design.py floor851-warm.json floor851 --second 1150 --output next-851
python -B fixed_design.py ../contrast/path-analytic-70-2.json flooranalytic --first 900 --second 1150 --protected --output next-analytic
python -B ridge_refine.py floor851-second.json --cap 750 --output new-851-ridge.json
python -B ridge_refine.py floor851-ridge.json --fine --cap 650 --output new-851-refined.json
~~~

An independent check of an individual local record is available for any phase endpoint. This command takes the complex arrays from that record and performs the full continuous search.

~~~sh
python -B peak_check.py floor851-refined.json
~~~

## Additional phase budgets

Tracking, the safeguarded pass and active-equation polishing are further optimizations on frozen schedules. The time-limited tracking pass from **floor851-refined** completed 217 iterations, with 216 accepted steps and one metric reset. The analytic comparison used the same count. Local refinement uses the best broad checkpoint and can reject the most recent phase update.

~~~sh
python -B ridge_refine.py floor851-refined.json --track --cap 217 --output new-851-tracked.json
python -B ridge_refine.py flooranalytic-second.json --track --cap 217 --output new-analytic-tracked.json
python -B active_polish.py floor851-tracked.json --cap 1000 --period 10 --output local-851
python -B active_polish.py flooranalytic-tracked.json --cap 1000 --period 10 --output local-analytic
python -B equalize.py floor851-local.json --cap 45 --threshold 1e-8 --output polished-851.json
~~~

The local and safeguarded programs save **step.json** and, when successful, **fixed.json** in a new directory. The last command separately repeats active-equation polishing at the saved 851 local endpoint. That step is already included in the local run.

The following direct checks rebuild the primary result with the ordinary and tighter continuous bounds. The second command repeats a full angular subdivision with independent active-ray calculations. The [derivation](TIGHT_BOUND.md) explains why both outputs are retained.

~~~sh
python -B peak_check.py floor851-fixed.json
python -B tight_sector.py floor851-fixed.json
~~~

The unrestricted continuous controls are the analytical moving-peak pilot and the earlier [exchange record](../sector.json). Their search paths and budgets differ. Only the separate grid-retuning experiment below fixes both the starting phase pair and all nine power thresholds.

## Development records

[The early grid trial](grid-early.json) and [the capped trial](grid-capped.json) preserve two superseded runs from the same grid pilot. Their traces show pivot counts reaching 112 and 320, respectively. Both stopped for limited model gain with non-negligible dual residuals. They did not meet the stopping test. The public solver now allows up to 1,200 pivots and checks cancellation in the bordered system. The superseded phase arrays are included to reproduce the measurements, including their failures. Running the current solver with their outer iteration caps alone does not restore the superseded pivot policies.

~~~sh
python -B peak_check.py grid-early.json grid-capped.json grid-warm.json
~~~

## How to compare stopping records

Read **cap**, **stages**, **unit**, **completed** and **stop** together in [the summary](summary.csv). The cap applies to each stage. The earlier two starting schedules each consumed 28 × 70 inner iterations. The exchange control consumed 17 × 115. Their **earlier_gradient** values are in the smoothed objective units named by **earlier_objective**. Their **gradient** fields are empty because those controls did not supply the independent active-ray certificates used here.

For smoothing pilots the completed count records accepted phase moves over all temperatures and **stop** refers to the last temperature. Their individual stage exits are in the history arrays. Working-set records report the completed outer iterations when available, otherwise the sum of accepted moves, metric resets, exchanges and explicit rejections. A failed last line search may contribute candidate evaluations without producing a completed step. The local continuation algorithm can force a full angular pass before attempting another displacement. The active-equation stage separately counts set changes and Newton moves in **completed**. Its **accepted** count gives the Newton moves alone.

The **phase_trials** column records the evaluations counted by each solver. Internal angular searches, box subdivisions, phase derivatives and linear algebra have different costs. These counts cannot be interpreted as equal runtime or equal work across the methods. **checkpoint** denotes the retained broad search in continuation runs. Blank fields indicate quantities that the relevant stage does not record.

## Safeguarded continuation and the fixed-power grid comparison

The first safeguarded pass had a nominal cap of 1,000 and stopped at its time allowance after 576 iterations. It accepted 557 moves, reset the model five times and rejected 14 broader checks. The second pass accepted 332 moves, reset twice and rejected 16 broader checks. It stopped on its residual at iteration 350. One active-equation Newton update then produced the selected analytic design.

~~~sh
python -B safeguarded_sqp.py flooranalytic-local.json --cap 576 --output analytic-a
python -B safeguarded_sqp.py flooranalytic-advanced.json --cap 1100 --output analytic-b
python -B tight_sector.py flooranalytic-fixed.json
python -B mesh_control.py floor851-fixed.json --cap 480 --output finite-control
~~~

For a chained rerun, replace **flooranalytic-advanced.json** by **analytic-a/step.json** in the second command. The finite control returns **step.json** and a separate **polished.json** when the active equations succeed. [The matched comparison](mesh-contrast.csv) gives the exact changes at the weakest level and for each target. Its continuous changes are reported as intervals. The **mesh851** records have **selected** equal to zero. They are separate diagnostics and cannot supply the main beam map.

## Files needed in a clean checkout

Keep this directory with its immediate parent MIS study. The numerical scripts import the adjacent modules **aperture.py**, **contrast.py**, **sensing.py**, **maximin.py**, **off_grid.py**, **comm_report.py**, **comm_grid.py** and **communication.py**. Inputs from the parent are the two phase records in **contrast** and **sector.json**, all linked above. A clean checkout can verify the stored endpoints, independently recompute the finite and angular results, draw all five figures and run the phase optimizations from the saved initial states. The earlier schedule-generation experiments are covered by [the parent study](../ECHO_MODEL.md).

The MATLAB checks use the exported numerical files, the three parent design records and base MATLAB R2022b. No optimization toolbox is required. They repeat all finite-grid power calculations, derivatives, the power-floor and noise checks, the paired grid changes, the local curvature bounds and the beam map. Repeating the angular branch and bound requires the Python command with **--deep**.

The [grid-only control](mesh851-warm.json) used 94 accepted phase steps within the 480-step cap and stopped on the residual. The extra active-equation polish did not replace that point. Its recorded log and linear complementarity values are very slightly negative because several echo powers differ from their lower limits by less than $8\times10^{-13}$ in log units. The checks retain those signed residuals and apply the explicit roundoff tolerances in [the independent checker](peak_check.py).

## Expected coverage

The numerical archive covers 23 phase pairs, 207 targets at their scheduled displacements, 3,285 positively weighted rival constraints, 16 local phase radii over two designs and 22,509 displayed map samples. Repeating the subdivisions on the archived setup accounted for 14,342,770 boxes including both sets of intervals for the two final protected phase pairs. The box count can vary across numerical libraries. The independent test compares the interval intersections.

The MATLAB R2022b replay used 3,779,613 scan entries. Its largest absolute difference in linear peak ratios was below $7.77\times10^{-9}$. The discrepancy in linear gradient norms was below $1.74\times10^{-9}$, and the largest absolute difference in the matched grid-comparison table was below $9.04\times10^{-13}$. The display mesh had a largest error below $4.85\times10^{-8}$ dB after formatting the CSV. Across both designs and all 16 local-bound rows, the largest discrepancy was below $5.41\times10^{-13}$.

In **check_peaks** the eleven entries of **errors** give the maximum differences in the following order.

1. Echo power, interference and SINR in linear units.
2. Linear peak ratios on both full scans.
3. Witness voltage and converted angular endpoints.
4. Active-rival log ratios.
5. Log-gradient norms.
6. Weighted log slack.
7. Linear-gradient norms.
8. Weighted linear slack.
9. Phase-gradient norms against the optimization record.
10. Weighted linear slack at the broader angular lower endpoint.
11. Numerical fields in the per-target and design tables.

The **pairedError** and **mapErrorDb** fields are separate. The CSVs are presentation tables with finite decimal precision. To recompute the angular endpoints and multipliers at full precision, use the corresponding JSON records.
