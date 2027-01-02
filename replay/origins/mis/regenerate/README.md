# Generate new MIS designs and plots

[Communication](../LINKS.md) · [Sensing](../ECHO.md) · [Full replay guide](../../../RUN.md)

Start in **replay/origins/mis/regenerate** in a complete checkout. All paths below are relative to that directory in both Python and MATLAB. Keep separate new directories for each experiment. These commands solve the physical problems and generate their own figures. To redraw the checked numerical states, use [redraw.py](../../../redraw.py).

Use the repository Python environment with NumPy and SciPy. Set each of `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `OMP_NUM_THREADS` to `1` **before** starting Python and keep the same numerical backend across stages. For MATLAB use one computational thread. The simulation inputs are dimensions, target or user directions, power and a random stream. The [main settings](../../../strict/validation/mis-sensing-closed-20261229/settings.json) and [58 earlier geometries](../../../strict/validation/mis-sensing-closed-20261229/preprint/additional.json) provide the sensing cases. A previously plotted curve is never a reference objective or a stopping condition.

## Communication, Figures 7–11

For a smaller run, change `link-run` to `pattern-run` throughout and add `--patterns-only` to the first command. This runs all six geometries needed by Figures 7 and 8, including the axis control. It keeps all 6,000 starts per geometry.

1. In the shell run `python -B fresh_links.py python link-run`.
2. In MATLAB run `q = fresh_links_native('link-run')`.
3. In the shell run `python -B fresh_links.py figures link-run`.

The complete run has 859 distinct layouts. [Python](fresh_links.py) screens and optimizes phases and shifts. [MATLAB](fresh_links_native.m) reads only the plan, generating its own phases, stationary references and continuation states in `exchange`. The join re-evaluates both sets, checks the static competitors, constructs upper bounds and solves the two-direction special cases. Output is in `link-run/figures`. The dimension order of the seed list preserves the stream indexing. Each plotted result is looked up by physical dimensions and user count.

If the Python optimization is interrupted at a complete batch, add `--resume` to the same first command. The native stage can validate and reuse completed batches of its own. Use an unchanged plan and a single writer per directory. An incomplete, malformed or mismatched input must fail validation.

### Check the full communication bank and the extra controls

First complete all three steps above without `--patterns-only`. The following checks reproduce controls that do not enter the main plots. In MATLAB run `extra_checks('link-run','passing.json')`. Then return to the shell.

```sh
python -B additional_links.py link-run additional
python -B audit_links.py link-run additional passing.json
```

[additional_links.py](additional_links.py) recalculates 71 extra settings from the 12 × 12 first-layer grid with 200 starts each. Seven required continuation. The main Python sweep has 41 continuations. A second curvature stage was used once. The [MATLAB check](extra_checks.m) applies the curvature test to eight already passing settings. Together with the 30 follow-ups in the main run, this reproduces the 38 recorded MATLAB checks.

[audit_links.py](audit_links.py) reads the release only after both solvers, the figure generation, and the extra computations finish. It joins states on physical configuration keys, compares parsed records with each implementation's respective bank, then checks the six tables and six SVGs byte by byte. See [the recorded matches](link-checks.json). Exact equality describes this run with the same environment. Differences in library versions, stopping points or selected initial phases should be investigated at the state level.

## Sensing, Figures 7–16

1. In the shell run `python -B fresh_sweeps.py python sweep-run`.
2. In MATLAB run `n = fresh_sweeps_native('sweep-run')`.
3. In the shell run `python -B fresh_sweeps.py figures sweep-run`.

The first two steps accept case intervals, e.g. `--first 0 --last 55` and `fresh_sweeps_native('sweep-run',0,55)`. The lower endpoint is included, the upper excluded. Complete **0–150** before the third step. Each stage verifies the case numbers. Both solvers use 6,000 starts and both gains. The plot calculation also tests distinct-offset matching, continues unfinished states, recomputes rates and interference at the receiving power when phases are transferred, and evaluates the RIS controls. The [Python join](fresh_sweeps.py) writes `power-summary.csv`, `power-statistics.json` and ten SVG/CSV pairs in `figures`. It preserves cases with zero travel and distinguishes optimization from the quadratic rule where the latter is undefined.

4. From the same directory run `python -B audit_sweeps.py sweep-run`. This is a comparison after the calculations. Without the folder argument the checker verifies the [recorded comparison](sweep-checks.json) against the distributed evidence, using only the standard library.

The independent rerun reproduced the 150 Python settings, 150 offset assignments, 29 continuations and 150 power-group rows exactly after ungrouping the files. For 32 of the 150 MATLAB rows, JSON encoding lost at least one singleton dimension. The comparison restores only the documented one-row trace or single-target fields and requires equal values throughout. The 15 curvature reruns agree on the saved terminal state, search history and all other fields except `after`, the displayed dB score. Multiplying the identical terminal value by two adjacent floating-point approximations of $10/\ln(10)$ explains every difference, with a maximum of $3.56\times10^{-15}$ dB rounded up. All 24 products, including ten CSV/SVG pairs, agree byte for byte. Figures 15 and 16 here use the original incidence convention. See [path lengths and quantization](../illumination/README.md) for the additional model and its own independent solve.

## Sensing, Figures 2, 3, 5 and 6

[The trajectory driver](fresh_paths.py) starts from the 20 × 20 and 16 × 16 geometry. The two coefficients use the **same initial phase vectors**. All 6,000 starts are extended for each coefficient, including those that did poorly in the first 30 sweeps. Substantial CPU time is required.

~~~sh
python -B fresh_paths.py screen paths-run
python -B fresh_paths.py leaders paths-run
python -B fresh_paths.py follow paths-run --mat
python -B fresh_paths.py repair paths-run
python -B fresh_paths.py figures paths-run
~~~

- `screen` and `follow` accept `--first 0 --last 1` to process just block zero. Complete blocks `[0,188)` before the next stage. There are 32 starts in each block except the last, which has 16. A zero-based trial index belongs to the new algorithm. The earlier relaxed formulation uses one-based start numbers.
- `leaders` first re-solves the two short-run winning blocks. It retains every block leader's continuation. `follow` starts the other trials from the same verified screening states. The per-trial linear arithmetic means are formed before discarding their histories. Reusing a leader's result does not change its iteration budget.
- `--mat` additionally writes all 12,000 uniform-budget endpoints, with 656 variable phases each, for independent verification. Omit it if these intermediate arrays are unnecessary. Use [check_all](../allstarts/check_all.m) from MATLAB as follows.

~~~matlab
addpath('../allstarts')
d = dir(fullfile('paths-run','mat','block-*.mat'));
assert(numel(d)==188)
files = arrayfun(@(r) fullfile(r.folder,r.name),d,'UniformOutput',false);
q = check_all(files);
assert(q.designs==12000 && max(q.max_errors)<1e-7)
~~~

- `repair` tests the residual misses from that uniform budget, including any block losers. `figures` checks the final winners across all blocks, recomputes the angular fields, and writes 23 files, including the short-run Figure 3, linear plots of the revised algorithm and one-way power maps. The separate earlier probability-relaxed Figure 5 and 6 controls are available in the [historical experiment](../../../strict/validation/mis-sensing-fig3-20261229/README.md).

## Sensing, Figure 4

The [power-protected experiment](SECTOR.md) uses a fixed set of nine shifts and nine lower bounds on the target echoes. The [mesh controls](../peaks/REPRODUCE.md) test the effect of optimizing a finite angular scan. Check the continuous sector even when a coarse and a finer grid agree.

## What should match?

For the same states compare the actual complex responses, optimal discrete shifts, minimum values, units and plot coordinates. Fresh optimization can change a selected trial or a local branch across numerical backends. Keep the earlier and new state files separate. Do not copy a winning score, choose a seed to match a chart or treat one run as a global certificate.

## What we reran to check this entry point

- For communication we tested the small six-layout entry point and then solved all **859** configurations in each language using 6,000 starts per configuration. Each run reproduced its own 859 primary states, 5,154,000 starts per language in total. We obtained the same stationary bounds, the same two-direction checks, and twelve byte-identical plot and table files. The additional 71 controls, 48 Python continuations, the one remaining curvature step sequence and all 38 MATLAB follow-up controls matched as well.
- For sensing Figures 7–16, the Python and MATLAB stages were run separately over all 150 indexed settings. After collecting the independently generated stages, all 150 common-geometry power records and 29 first continuations agreed with the released records. Fifteen further curvature records agreed except for the last rounding of the recorded dB score, at most $3.56\times10^{-15}$ dB. All ten SVG files, ten plot tables and the summary matched byte for byte.
- For sensing Figures 2, 3, 5 and 6 the [independent run](independent-echo/README.md) starts from the physical settings and seeds. It covers all 188 blocks, both normalization rules and all 12,000 fixed-budget endpoints. The 25 single-PRI endpoints that needed more work were solved again. MATLAB checked the complex controls, with maximum absolute discrepancy below $1.02\times10^{-14}$. All 23 figure products matched. One additional curvature record has a difference of $7.11\times 10^{-15}$ dB in a derived field. The physical endpoints, choices and stop flags agree. The [exact discrepancy](independent-echo/curvature.json) is retained.
- For Figure 4, see [the independent continuation from the seeded aperture](SECTOR.md). No chart is used to initialize the solve.

These are observations on the tested software versions. Recheck the physical controls and numerical tolerances when using a different backend.

