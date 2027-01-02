# Rebuild the combined ISAC result from channel inputs

[中文说明](GUIDE.zh.md) · [Measured stages](validation.json) · [First joint search](../independent/README.md) · [Final tables](../../receiving/final/README.md)

This experiment starts with ten channel tables, their manifest and the protocol. It recomputes the local designs and passes their actual beams, phases and poses through all receiving, angular and box corrections to [Figures 2–17](../../receiving/final/charts). It keeps the visibility convention of `receiving/final`. The [active-path sensitivity test](../../receiving/active/README.md) is a separate experiment.

## Read the result first

| Stage | Ordinary pass | Same-side pass | Probe gain over threshold | Side and probes pass |
|---|---:|---:|---:|---:|
| S First selection | 33,180 | 37,212 | 1,346 | 37,169 |
| X First exchange | 33,991 | 38,346 | 489 | 38,344 |
| R Repeated transfers | 34,460 | 38,939 | 7 | 38,937 |
| M Combined | 34,465 | 39,000 | 0 | 39,000 |

All counts refer to matched setting–draw pairs. The same-side check uses the visibility branch and its slack, with tolerance $10^{-5}$. The probe count records a utility gain **above** $10^{-6}$ from either signed Euler-coordinate test at $2\times 10^{-7}$ rad or $0.01^\circ$. Clearing both tests is a finite diagnostic. It gives no global guarantee and does not imply that the ordinary projected rotation residual is small.

Stage A reoptimized 245 difficult local controls. Of these, 77 met the original stopping criterion. Stage D reoptimized 1,831 selected controls, of which 1,760 cleared both receiving diagnostics. X evaluated 2,076 proposals across 115,638 compatible setting–draw combinations, recorded 2,416 adoptions and improved utility by more than $10^{-7}$ on 2,170 draws. R received 593 cases and performed 1,039 receiving solves in 8 rounds. C tested 63 local angular cases and took 14 of these through the box search. M made 69 adoptions over 4 rounds, including 4 deferred promotions after the decimal check.

In the combined result 2,735 decisions carry an adoption record. Such a record can retain an incumbent on a tie. Relative to S, 2,502 utilities rose, 825 rates fell and 1,043 pattern errors rose. All three counts apply a threshold of $10^{-7}$ to the absolute difference. These counts can overlap. There are still 1,973 small positive probe gains. The largest is 8.760e-7 at setting 84, draw 32.

[Six cases at 30 dBm](validation-30dbm.csv) extend the [preceding stage table](../independent/stages-30dbm.csv) with X, R and M. For setting 42 both arrays rotate. The rate is in bit/s/Hz, the pattern error is normalized and the utility subtracts ten times that error from the rate. The first gain is X minus the earlier `selected` stage. Each subsequent gain compares with the preceding row on the same 100 draws. For this example M added no utility to R. That last step addresses other difficult cases.

| Setting 42 | Rate | NMSE | Utility | Paired utility change ± SE |
|---|---:|---:|---:|---:|
| X | 9.426544 | 0.223729 | 7.189257 | 0.061821 ± 0.035526 |
| R | 9.440072 | 0.223546 | 7.204614 | 0.015357 ± 0.007445 |
| M | 9.440072 | 0.223546 | 7.204614 | 0.000000 ± 0.000000 |

The 706 plotted points refer to 318 distinct settings. All 390 enter the calculation. Figure 17 displays four schemes with a RIS, omitting two schemes without a RIS at 36 other weights each. The NMSE abscissa decreases toward the right. Each uncertainty is the sample standard deviation across 100 channels divided by ten. Gains use paired differences. Reuse of the same draws across settings does not yield 39,000 independent observations.

## Quick verification

Start in `replay/origins/isac-kkt`. Use the relative paths shown with a complete LF checkout. This command uses Python's standard library and writes nothing.

```sh
python -B regeneration/combined/verify.py
```

[The checker](verify.py) checks the archived model and table signatures, then [replays](walk.py) each sparse adoption from its proposal and draw ID. It checks angle containment, power ratios, feasible metrics, utility changes, sample means and paired standard errors. It independently maps each plotted axis to settings and quantities. This does not rerun numerical searches or recover the unpublished temporary MAT files. The physical rerun is step P below.

## Full calculation

Use [the specified packages](../../../../requirements.txt) and one BLAS thread. Keep paths short, outside the interpreter, site packages and checkout. `../../../cold` and `../../../isac-model` are example sibling paths of the checkout. Use unused directories. Python 3.12 was used for this test. In PowerShell set these values in each terminal before starting Python.

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
```

In a POSIX shell use `export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1` instead.

### Recompute the upstream controls

Start in `replay/origins/isac-kkt`. [The isolated model](../independent/isolate.py) contains 28 Python sources, ten channel tables, their manifest and the protocol. The three solver commands use that copy. Keep all three result folders intact, including the MAT files. MATLAB is optional. SciPy reads the MAT exchange.

```sh
python -B -m regeneration.independent.isolate ../../../isac-model
cd ../../../isac-model/isac-kkt
python -B -m regeneration.primary ../../cold/primary
python -B ../isac-polish/run_refinement.py study ../../cold/primary ../../cold/transfer --mat
python -B rolling.py ../../cold/primary ../../cold/transfer ../../cold/local --start 0 --stop 390 --mat
```

Our recorded test used the completed [isolated intervals](../independent/validation.json) from this same study. The upstream phases covered 450 settings, 16,210 transferred front-side draws and all 390 local joint settings. We reused their newly generated primary, destination and local outputs. We did not run the first 5,989.534 seconds again. The joint selection is computed afresh below, without a previous `selection.csv`.

### Continue in a second terminal

Return to the **original** `replay/origins/isac-kkt`. The compact paths below assume the preceding sibling directory layout. Every command starts a fresh process with a new output directory.

```sh
python -B regeneration/combined/start.py screen ../../../cold/S --primary ../../../cold/primary --transfer ../../../cold/transfer --joint ../../../cold/local
python -B regeneration/combined/start.py additional ../../../cold/A --prior ../../../cold/S
python -B regeneration/combined/start.py destination ../../../cold/D --prior ../../../cold/S
python -B regeneration/combined/start.py exchange ../../../cold/X --prior ../../../cold/S ../../../cold/A ../../../cold/D
python -B regeneration/combined/start.py rounds ../../../cold/R --prior ../../../cold/S ../../../cold/A ../../../cold/D ../../../cold/X
python -B regeneration/combined/start.py corners ../../../cold/C --prior ../../../cold/S ../../../cold/D ../../../cold/X
python -B regeneration/combined/start.py merge ../../../cold/M --prior ../../../cold/S ../../../cold/X ../../../cold/R ../../../cold/C
python -B regeneration/combined/start.py physical ../../../cold/P --prior ../../../cold/S ../../../cold/A ../../../cold/D ../../../cold/X ../../../cold/R ../../../cold/M --joint ../../../cold/local
```

| Folder | Source | What it calculates |
|---|---|---|
| S | [screened.py](screened.py) | Candidate selection, physical recomputation, local and receiving triggers |
| A | [paired.py](paired.py) | Extra optimization of difficult **local** designs before selection |
| D | [paired.py](paired.py) | Receiving solve for **selected** designs failing either diagnostic |
| X | [offers.py](offers.py) | Present A and D to all compatible settings on the same draw |
| R | [repeated.py](repeated.py) | Re-optimize problematic incoming controls and present them again |
| C | [boundaries.py](boundaries.py) | Investigate unresolved local controls from X on both sides of nearby visibility transitions and at box limits |
| M | [merged.py](merged.py) | Merge R and C, handle close comparisons, and repeat affected transfers |
| P | [endpoints.py](endpoints.py) | Find the actual terminal beams, RIS phases and poses and recalculate the physical scores on all draws |

Locate the new `summary.csv`, `coordinates.csv`, `assessment.json` and 16 charts under `../../../cold/M/data`. P writes `physics.csv` with the independent means and standard errors. The analysis of unchanged controls uses the **same** fresh local MAT bank as S. The last accepted proposal supplies changed controls, with exactly one power rescaling at its destination. No successive scaling is compounded along the decision log. The final sources by last adoption were S for 36,265 draws, X for 1,688, R for 981 and M for 66.

For shorter A or D jobs, append `--first 0 --stop 90` to the A command and choose `A1` as output. Run A again with `--first 90 --stop 245` into `A2`. Replace each downstream `A` folder argument by both paths. Apply the same rule to D. Use half-open intervals on the ordered trigger list, ending at the count in S's `stage.json`. Our test cut A at 90 and D at 760. With separately generated upstream intervals, pass all disjoint local output directories after `--joint` in both S and P.

### Compare only after the numerical run

```sh
python -B regeneration/combined/compare.py ../../../cold/report.json ../../../cold/S ../../../cold/A ../../../cold/D ../../../cold/X ../../../cold/R ../../../cold/C ../../../cold/M ../../../cold/P
```

This **optional** command writes `report.json` and `report-30dbm.csv`. Only this comparison step opens the released solution and figure archive in the full calculation. All 167 logical tables, histories and figures agreed in this run, including all 48 SVGs from X, R and M. It requires exact agreement of parsed histories, CSV fields and SVG text after joining split tables and normalizing line endings. One presentation change is recognized for `received-14..16` and `rounds-14..16` only. “Maximum angle from the reference pose (degrees)” became “Absolute limit per Euler angle (degrees)”. The final three range plots already use the latter. The Jacobian, angle boxes, plotted values and model are unchanged.

## What the test establishes

[The runner](start.py) materializes a source-only model with the upstream inputs, 22 additional public solver and reporting modules, [data adapters](fresh_inputs.py) and one step module. It records source and data digests in each `stage.json`. Each worker's Python open audit permits that model, its own output, installed libraries and the declared numerical predecessors. It checks rejection of an excluded path. No reference SVG or plot-coordinate table is admitted. This is a check for accidental dependence in a trusted CPython workflow. It is not an operating-system sandbox or proof against malicious code. A missing receipt denotes an incomplete run. Keep successful outputs immutable and choose a new destination after a failure.

Input adapters supply freshly selected controls at the same settings as the public routines. They also replace fixed historical queue-length checks with joins on the new setting and draw IDs. The workflow targets this experiment with nonempty incoming and local queues. The iteration caps, line searches, decimal tie rules and acceptance thresholds remain in the original numerical modules. The Python run does not fabricate or import old MATLAB checks. Existing [native verification](../../receiving/final/README.md) remains separate. The smallest accepted overlap was about $1.00000000073\times 10^{-14}$ and the smallest absolute visibility cosine at $b=0$ about $1.00000000021\times 10^{-9}$. They meet their numerical guards with very little room. They provide no evidence of robustness to practical pose errors. An exact cross-machine replay can fail after last-bit BLAS differences alter a near-tie, transfer or queue. Stage P is a numerical test in its own right. The final archive comparison should remain separate from candidate selection.

A file-list size limit stopped the first attempt at P before numerical execution. The recorded P and comparison calls used one additional data-only operation. It losslessly packed S's data and receipt into two checksummed pieces. Before use, the original 447 files (including the receipt) were restored and checked individually by digest. This adds no numerical step. The public commands read the same files directly from the S folder.

The new 10 numerical calls took 1,243.751 s in their stage runners, excluding queueing and the later archive comparison. The stage receipts and data occupied 34,624,601 bytes excluding source snapshots and temporary handoffs. On all 39,000 terminal draws, maximum absolute discrepancies for utility, rate and NMSE were 4.903e-13, 7.105e-15 and 6.627e-16. The sample classifications were unchanged in the batch replay. The largest absolute difference over the 4,236 plotted mean and SE fields was approximately 1.137e-13. The release retains compact receipts and the 30 dBm table.
