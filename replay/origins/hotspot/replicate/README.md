# Solve hotspot Figures 2–10 from model inputs

[Figure 10, Table I LoS comparison](../../../../fig10/README.md) · The LoS entries are −3 dB for protection and 20 dB for terrestrial fading. This page retains the separate +3 dB / 0 dB control.

[中文方法](METHOD.zh.md) · [Main study](../INSTANT.md) · [Channel equations](../CHANNELS.md) · [Case 13](../CASE13.md)

This entry reconstructs the **100 W Cartesian array** study. It starts with the six protected-receiver layouts and physical constants in [instant-inputs.json](instant-inputs.json). Every numerical stage builds new channels or consumes checked stages of the **same run**. The original graph coordinates, older study outputs and saved choices of beams and phases are unnecessary.

## Run an example

Use Python 3.12 with NumPy and SciPy. Run from this folder in the public tree. Use a fresh writable directory whose parent exists. These commands work offline.

~~~sh
python -B run.py new example
python -B run.py status example
python -B -m unittest test_replicate
~~~

Open [the study description](../INSTANT.md) to interpret the methods. Your local example writes `example/result/summary.json` and a `figures` subdirectory. The default covers one setting with six hotspot candidates, ten protected terminals and a 20 dB satellite factor. The sample charts cover iterations, the sum-rate distribution and individual rates. The timing, strategy comparison and fixed-beam results are tables at that setting.

| Mode | Instantaneous settings × draws | Fixed-beam settings × starts per method | Charts |
| --- | ---: | ---: | --- |
| `sample` | 1 × 8 | 2 × 2 | 2, 5, 6 |
| `preview` | 35 × 8 | 19 × 2 | 2–10, reduced budget |
| `full` | 35 × 1,000 | 19 × 50 | 2–10, full budget |

Every mode computes the protection limits for all 18 geometry and Rician-factor combinations, then evaluates each selected statistical design on 1,000 channels. The two-start examples use initialization indices 0 and 1. At each setting the instantaneous examples use IDs 0–7 from the same 1,000-draw bank. They preserve solver iteration limits. Small examples exercise the implementation. They are too small for publication estimates.

~~~sh
python -B run.py new short-grid --mode preview
python -B run.py new my-study --mode full
~~~

The longer calculation runs serially and may take hours. The full mode generates the released table formats with the same reporting code, including the 120-step figure and timing trials. The CPU label refers to the executing machine. Fresh timing, local optima and round-off depend on the environment. We do not require byte equality with the archived study.

## Split a calculation

The following is an alternative to the full command. Use a different new directory. Each step returns after writing a checked stage. To solve all remaining stages, run the final command without `--only`.

~~~sh
python -B run.py new split --mode full --plan
python -B run.py resume split --only instant-11
python -B run.py resume split --only clock-6
python -B run.py resume split --only admission
python -B run.py resume split --only field-18
python -B run.py status split
python -B run.py resume split
~~~

| Stage | Work and dependencies |
| --- | --- |
| `admission` | Compute all 18 moment tests, 54 intervals, a common target, 18 gradient checks and 12 diagnostic starts. |
| `instant-00` through `instant-34` | One [channel setting](../transfer.py) per stage with its own instantaneous admission. |
| `clock-1` through `clock-6` | Time two methods in three alternating-order trials each. User count U requires `instant-(5+U)` in two digits. The last stage also solves the 120-cycle trajectory outside the timer. |
| `field-00` through `field-17` | After admission, use the common target. Index the 0, 10 and 20 dB groups in order and then the six user counts within each group. |
| `field-18` | After admission, solve the sole feasible simultaneous +3 dB setting. |
| `result` | Verify the selected stages. Assemble fresh study files and draw the figures. |

The first 12 instantaneous cases are 4a and 4b in user order. Cases 12–20 and 21–28 are 8a and 8b in increasing satellite factor. Cases 29–34 are the first six apertures of Figure 9. At 28,000 elements per cell the inputs match case 16 and reuse precisely that draw bank. The sample mode needs `instant-11`, `clock-6`, `admission`, `field-17`, `field-18` and `result`.

### Integrity and interruption

`new` refuses an existing directory. Each completed stage contains digests of its files, inputs and prerequisites tied to a unique run ID. Interrupting a solver leaves that stage unpublished. A later explicit `resume` checks all committed stages before doing any further work. A directory beginning with `.partial-` is ignored. The first missing stage starts at its beginning. No solver resumes a partially updated state. A changed input, incompatible runtime fingerprint, missing prerequisite of a committed stage or changed output causes an error. Keep the original run for diagnosis and use a new directory after changing code or settings.

Use a local, trusted folder and one process per run. These digests detect accidental mismatches. They do not authenticate third-party workspaces or identify every CPU or numerical-library build. Keep one run on one machine for comparable timing. The CLI sets common BLAS and OpenMP thread limits to one before importing NumPy.

## Reading the input parameters

The six records retain the [channel reader](../channel.py)'s original 4b labels. The 100 W calculations take the feed and protected-user coordinates, boresight and surface centre from those records. [The scenario builder](../transfer.py) replaces the hotspot positions and generates the 25 cell centres.

| Quantity | Layout record | Physical study |
| --- | ---: | ---: |
| Satellite power $P_T$ | 25 W | 100 W |
| Receive gain $G_R$ | $10^6$ | $10^5$ |
| Noise bandwidth $B_u$ | 500 MHz | 200 MHz |
| Satellite Rician ratio | 99 linear | $10^{d/10}$ at the specified $d$ dB |
| Surface-to-hotspot Rician ratio | 1 linear | 1 linear |
| Requested protected SINR | 2 linear | $10^{0.3}$ linear |
| Surface-to-hotspot amplitude coefficient | 0.2 | 0.28 at 28,000 elements per cell |

The normalization $P_T G_R/B_u$ remains 0.05 in both columns. On unchanged direct links at the same Rician ratio, the channel amplitude halves and a full-power beam's amplitude doubles. The relocation, surface model and target still change the problem.

The hotspot centre is $(8000,0,-5)$ m. With $U>1$, candidate $j$ starts at angle $2\pi(j-1)/U$ on a 10 m ring. The surface centre is $(8400,0,0)$ m. A cell of $m$ elements has ideal area $m\,10^{-4}$ m². Its amplitude coefficient uses that area divided by $(0.025\ \mathrm{m})(400\ \mathrm{m})$. Surface phases use actual distances. This keeps the stated common range only in the amplitude. The layout and aperture assumptions limit any extrapolation to hardware.

The [random generator](../channel.py) fixes MT19937 seeds $3309957+100b$. Blocks $b=1,2,3$ generate the direct, satellite-to-surface and surface-to-hotspot scatter in order. Block 4 supplies starting angles. Generate the complete 1,000-draw uniform arrays before slicing, even for short examples. Drawing smaller arrays directly changes the paired samples.

## What the stages preserve

- **Physical model.** The compact input contains six records in original layout slots 6–11. Slots 0–5 are deliberately empty. The source records document the starting convention. [The physical transformation](../transfer.py) sets 100 W, 200 MHz, gain $10^5$, ground factor 0 dB, protected target $10^{0.3}$, a 10 m ring for multiple hotspots and the ideal 25-cell tilted aperture. An increase in elements per cell changes area and cell spacing. The [separate-centre model](../CASE13.md) and the 25 W control are separate experiments.
- **Instantaneous service.** [The physical sweep](../physical_sweep.py) generates the channel and checks protection on every draw. All methods see the same admitted channels. This study requires all sampled IDs to pass. A failure halts the stage. We retain the extra rescaled phase proxy, raw sum rates, selected full-state witnesses, stopping flags and the per-user rates for the two six-user distributions. Incomplete convergence remains visible. The 20-cycle endpoint comes from the same path as the 100-cycle alternating solver.
- **Statistical service.** [The admission solver](../shared_model.py) computes lower and upper endpoints at 50 W, 100 W and in the interference limit. The common target is the smaller of 0.5 and the weakest 50 W lower endpoint. Designs use the restored 100 W budget. [The statistical solver](../shared_study.py) selects by moment score and evaluates fixed beams independently over the fading bank. A protection constraint concerns a ratio of mean powers. It does not ensure reliability on every realization. The simultaneous +3 dB requirement applies to protected users. The sum objective can concentrate all useful service on a single hotspot candidate.
- **Timing.** [The timing stage](fresh_models.py) follows [the batch timer](../measure.py). It measures total process time, process time inside the phase update and elapsed time. The reported milliseconds divide a full group by its number of channels. The phase timer in alternating optimization includes active re-evaluation during phase trials. Channel generation and admission are outside the timers. The full mode checks timing records with the reference validator. Reduced trials retain zero CPU readings below timer resolution.
- **Summary.** The result directory contains `transferred/case-NN.json`, `transferred/users-NN.json` where applicable, `instant-admission.json`, `timing/`, `duration.json`, `common-limit-*.json`, `common-guard.json`, `common-fields/` and `figures/`. [The full renderer](../corrected_figures.py) reads only the new archive. The [short-run renderer](fresh_report.py) adjusts observation counts, labels and scope. Tables also include paired differences and `statistical-users.csv`. This last table marks a **user's average** below $10^{-7}$ bit/s/Hz. Figure 6 counts **individual draws** below this threshold.
- **Sampling.** Figure 5 sums within each draw before sorting. Figure 7 pools six correlated users per draw. Stored inverse empirical quantiles use the smallest integer rank reaching each probability, with the minimum at zero. Means, paired comparisons and uncertainty intervals use complete channel draws as the sampling units. Reused random streams across settings preclude treating the whole grid as independent.

## Minimal source tree

Keep the public directory structure. [run_store.py](run_store.py) lists every dependency in `SOURCES`. Only 22 adjacent Python modules, the scripts and input in this directory, and two small Python files under `strict` are needed. The latter are `hotspot-satcom/fig10_independent.py` and `validation/hotspot-fig10-grid-20261229/grid_math.py`. No files from a privately held workspace are required. The script redirects the existing channel input reader to this directory, then restores its location. It does the same for the renderer within a single serial process. A fresh installation can omit all the parent study's CSV, JSON and SVG files.

## Independent checks of this entry

The test host ran 64-bit Windows with Python 3.12.16, NumPy 2.3.5 and SciPy 1.18.1. The validation used a clean copy of 29 Python files and the single model input above. In four passing tests we exercised interruption, changed and unrelated stages, prerequisite checks and a fresh six-stage example. A second run completed all 62 stages in `preview`, producing nine SVGs and 12 CSVs. One of the 36 short measurements returned a zero phase CPU tick. It remains visible in that run. All 54 interval records and the diagnostic file matched the released values.

We also ran **selected** full-budget stages. The comparison with the released data took place after solving.

| Full stage | Fresh check on this host |
| --- | --- |
| `instant-11` | All 1,000 draws passed. Per-draw sums, individual rates, saved witnesses and stopping counts matched. The alternating 100-cycle mean was 23.260518 bit/s/Hz with 224 stops. The joint mean was 23.420915 with 981 stops. |
| `clock-6` | A separate process checked the fresh `instant-11` checkpoint. Six timed method calls agreed with their saved rates to $5.1\times 10^{-10}$ bit/s/Hz. The 121-point mean trajectory and its standard errors matched. At 120 cycles the mean was 23.278390 and 410 runs had stopped. |
| `admission` and `field-18` | All 150 trials, three selected states and each 1,000-draw return vector matched for the simultaneous +3 dB target. Mean hotspot sums were 2.567571 without RIS, 2.198254 for two-stage and 3.727966 for alternating optimization, in bit/s/Hz. Only hotspot candidates 1, 3 and 4 respectively had mean rates above $10^{-7}$ in those designs. |

These spot checks cover the six-hotspot 20 dB case and statistical admission across the grid. These were the first checks of this entry. A [subsequent 62-stage full-budget run](independent/README.md) reproduced all 86 non-timing items. Figure 3 uses fresh local timing measurements. Compare computed rates, constraints and stopping counts before comparing local CPU measurements.
