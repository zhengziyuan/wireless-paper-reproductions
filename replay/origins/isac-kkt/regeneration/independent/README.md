# ISAC optimization from a clean model tree

[Why the inputs suffice](../README.md) · [Model inventory](isolate.py) · [One interval at a time](run.py) · [Post-run comparison](compare.py) · [中文说明](GUIDE.zh.md)

The test starts with the 100 channel draws for each of ten array/user combinations. Those ten tables, their SHA-256 manifest and the joint search protocol are the complete data inputs. A new model tree contains exactly these 12 files and 28 Python sources from `isac`, `isac-polish` and `isac-kkt`. The solver does not receive any saved beams, selected IDs, figure readings or plots. The independent check concerns initialization, data flow and numerical repeatability. It uses the same physical solver and does not replace the separate MATLAB implementation.

**Endpoint.** The directory and step named `final` in this test mean the [first joint selection](../../coordinates.csv). Its 390 × 100 selections have 33,180 ordinary residual passes. The [later combined figures](../../receiving/final/README.md) include separate receiving-setting optimizations and boundary corrections, reaching 34,465 passes. Their replay starts from stored controls. The experiment here ends before that additional budget.

A separate [continuation of this run](../combined/README.md) now carries these freshly solved controls through all subsequent exchange rounds, boundary checks, and the combined plots.

## Ordinary run without any precomputed designs

Use the Python packages in [requirements.txt](../../../../requirements.txt), with a single BLAS thread. Start in `replay/origins/isac-kkt`. Choose unused paths outside the replay tree and keep the model tree separate from all output directories.

```sh
python -B -m regeneration.independent.isolate ../../../isac-model
cd ../../../isac-model/isac-kkt
python -B -m regeneration.primary ../../isac-fresh/primary
python -B ../isac-polish/run_refinement.py study ../../isac-fresh/primary ../../isac-fresh/transfer --mat
python -B rolling.py ../../isac-fresh/primary ../../isac-fresh/transfer ../../isac-fresh/local --start 0 --stop 390 --mat
python -B -m regeneration.rebuild --primary ../../isac-fresh/primary --extended ../../isac-fresh/transfer --source ../../isac-fresh/local --check-mat --output ../../isac-fresh/final
```

These four original entry points can run in the new tree with the checkout unavailable. The outputs include all complex solver states required by later stages. The final command evaluates all 39,000 local terminal designs and the 39,000 selected states at the receiving settings. It never requests a reference gallery.

Once all results exist, return to the original `replay/origins/isac-kkt`. The following optional read-only command compares them against the released study. Add `--exact` to require identical numbers and SVG bytes.

```sh
python -B -m regeneration.independent.compare ../../../isac-fresh/primary ../../../isac-fresh/transfer ../../../isac-fresh/final --joint ../../../isac-fresh/local
```

## The bounded test

The validation here splits calculations into independent intervals. It runs the same numerical kernels, then executes the public assembly routines using the fresh outputs in place of duplicate optimization. It does not claim to have run four uninterrupted processes. All intervals use the original 100-draw batches, the default line searches, the model visibility policy and the published termination tests.

A small first experiment from the original `isac-kkt` directory, after creating the clean tree above, is

```sh
python -B -m regeneration.independent.run base ../../../isac-model ../../../isac-parts/p036 --first 36 --stop 48
```

This solves 12 primary settings, including IDs 42–47, with no earlier study files. The one-process command creates a new directory and exits. `cold.json` includes the opened model files, the hashes of the outputs and the means. An incomplete set of intervals cannot supply a full selection.

Use `python -B -m regeneration.independent.run STAGE MODEL NEW_OUTPUT` with the indicated arguments for each subsequent call. Folder arguments such as `--base` take one or more explicit paths after the option. Run each command in its own interpreter. All intervals are half-open.

| Stage | Interval or join | Earlier outputs to specify |
|---|---|---|
| `base` | `--first A --stop B` in 0–450. Use multiples of 12 except for 450. | None |
| `primary` | Join all 450 settings, including 60 rear-side controls | `--base` all primary intervals |
| `target` | `--first A --stop B` in 0–390 in [transfer order](../../../isac-polish/improve.py) | `--base` all intervals, `--primary` the join |
| `transfer` | Join the destination searches and rescan | `--base` all intervals, `--primary` the join, `--target` all target intervals |
| `joint` | `--first A --stop B` in 0–390 in [joint order](../../checkpoint.py) | `--base` all intervals, `--target` all intervals, `--transfer` the join |
| `six` | Restricted 30 dBm comparison between compatible settings among 42–47 | `--primary` and `--transfer` joins, `--joint` interval [0,6) |
| `final` | Full reconstruction with complex-state verification | `--primary` and `--transfer` joins, `--joint` all intervals |

The first six joint positions are the six 30 dBm settings. The two no-RIS designs cannot exchange candidates with the other four. For a small test, `six` restricts only the last choice of joint candidates. Its initial designs still depend on the complete upstream search. Excluding other compatible candidates from the final choice can change the winners. In the full run, the same six local solutions enter the final bank exactly once.

## Checks during the experiment

- [Primary intervals](primary_stage.py) call the public solve, physical check, score formatter and MAT exporter. The join invokes `primary.build`, supplying those fresh MAT records where a repeated solve would occur. The export callback checks identity and ordering while retaining the interval files. Every generated primary score table must be byte-identical before and after the MAT round trip.
- [Target intervals](target_stage.py) call `run_refinement.rebuild` on disjoint parts of the specified order. At the join, the only substituted computation is `one`, read from the new interval records. For every changed draw the initial state must equal the newly selected primary state after the exact power rescaling. Both endpoints are re-evaluated. The complete transfer summaries, second selection and signal components are rebuilt.
- [Joint intervals](joint_stage.py) use `Bank` and `rolling.generate` with the unchanged 140-step cap. There is no replacement of the joint solver. At the final join the public `regeneration.rebuild.build` reads the new outputs, checks all MAT arrays, compares the finite candidate choices by two implementations and audits each plotted coordinate. A wrapper records physical metric errors without changing tolerances.
- [The access check](isolate.py) limits solver imports to the model tree and Python dependencies. A CPython audit hook checks Python file opens and directory listings against this tree, the admitted upstream files, installed libraries and a new output tree. An excluded-file probe must fail. This detects accidental dependencies in the Python workflow. It provides no OS-level sandbox against malicious programs. The command-line interval runner checks upstream file hashes and common ancestry. The recorded validation used separate protected process receipts and pinned the admitted files at each invocation.
- [The final comparison](compare.py) reads the earlier publication only after the fresh study is closed. Target chunks are matched by setting and channel because their file boundaries can differ. The comparison omits wall times and the earlier study's native review. MAT files serve as physical checkpoints. Their headers can contain timestamps.

An ordinary optimization result can stop on a cap, fail an improvement test or yield a weak stationarity residual. Matching a regenerated solution establishes reproducibility under this protocol. It does not certify global optimality, real-time feasibility or independence across settings sharing the same draws.

## A second implementation of the selection checks

[selection_audit.py](selection_audit.py) uses Python's standard library. It never imports the optimization or assignment routines. It needs the freshly generated scores, per-stream signal and interference powers, incoming source IDs and local solver records. It uses no article data or prior study files.

After an ordinary run, return to the original `isac-kkt` directory and choose a new output path.

```sh
python -B -m regeneration.independent.selection_audit ../../../isac-fresh/primary ../../../isac-fresh/transfer ../../../isac-fresh/final ../../../isac-fresh/selection-check --joint ../../../isac-fresh/local
```

For a split run supply every local interval after `--joint`. If the `six` output is available, also pass `--restricted PATH_TO_SIX` to verify its recorded IDs. Without it the six-setting choice is computed independently.

The audit performs each comparison on the actual draw. It checks shape, user count, directivity, rear-side convention, presence of a RIS and containment of both angle boxes before permitting a transfer. It uses the power ratio $10^{(p_t-p_s)/10}$ for powers in dBm. When power changes, each stream's useful and interference powers are scaled together. The receiver noise stays at 0.001 W. A candidate must also clear the target overlap floor. The destination weight is applied before maximizing, and the incumbent wins a tie. Floating-point logarithms may differ at the last bit. The script records both ID disagreements and the largest corresponding loss of utility. That loss must be within $10^{-11}\max(1,|U|)$ for each draw.

The resulting `stages-30dbm.csv` shows seven stages for each scheme. The columns `rate`, `nmse` and `utility` are means over 100 draws. The standard errors use the sample standard deviation divided by ten. `gain` compares utility to the immediately preceding row of the same scheme, with the independent start compared to itself. `gain_se` uses the 100 paired differences. The restricted stage is an extra comparison using a smaller final pool. No extra local optimization is performed there.

## Observations from this run

The [validation record](validation.json) includes the exact model hashes, elapsed time and counts for each phase. [The 30 dBm table](stages-30dbm.csv) follows the same six settings through seven stages. To inspect the stored record and the installed model hashes quickly, without rerunning the simulations, use `python -B -m regeneration.independent.check_record` from the original `isac-kkt` directory.

| Check | Coverage | Result |
|---|---:|---|
| Primary optimization | 450 × 100 | All 38 score batches survived MAT reloading byte for byte |
| Destination searches | 16,210 changes across 366 settings | All rescaled initial arrays agreed exactly. No endpoint metric discrepancy |
| Local joint search | 39,000 | 34,437 ordinary residual stops, 4,461 no-progress exits, 102 step caps |
| Final selection | 39,000 | 33,180 satisfy the ordinary residual tolerance after selection |
| Physical reevaluation | 39,000 local + 39,000 selected | Largest utility difference $2.28\times10^{-13}$ or less |
| Scalar selection replay | Primary, incoming, six restricted and final | Zero source ID disagreements |

The first 120 primary settings used the interval function directly. The other 330 ran through the public module entry, with the same exported batches. The protected calls used new snapshots and explicit upstream hashes. The two final reconstructions used the public `--check-mat` argument parser. The quick record check only validates the recorded evidence and its accounting.

Out of the 3,320 final source changes, 1,702 improved utility by more than $10^{-7}$ on the same draw. A changed identifier by itself gives weak evidence of a useful gain. For the six-setting pool, the largest gain among five changes was only $3.56\times10^{-15}$ or less. The independent scalar check also matched the means within $2.28\times10^{-13}$ and their standard errors within $7.11\times10^{-15}$.

For setting 42, permitting both rotations, mean utility was 3.97942 for the independent solve, 7.03032 after local joint optimization and 7.12744 after full selection. Expanding the last candidate pool from six to the full compatible set improved utility by 0.09712 with paired SE 0.04987. Rate increased from 9.23183 to 9.41387 bit/s/Hz in that last comparison while NMSE increased from 0.22015 to 0.22864. Optimization targets their weighted difference. Neither component alone is guaranteed to improve, and a transferred design need not remain stationary at the destination.

The separate final comparison matched all 4,088,140 numeric fields, including setting and draw identifiers, the two sets of 706 plotted coordinates and the local stopping records. The 16 primary, seven transfer and 16 joint SVG files were byte-identical. This is a same-environment result. Different numerical libraries can change individual last digits and tie outcomes.

The 32 calls used 5,989.534 seconds of execution time, excluding queueing, and retained 238.06 MiB including source copies and exchanges. The primary solves and join used about 2,728 s, the transfer pass and join about 615 s, and joint optimization about 2,584 s. The remaining 62 s covered the restricted and full reconstructions, scalar verification and post-run comparison.

### Caption revision

The independently produced 39 SVGs matched the reference bytes at comparison time. The release clarifies that the abscissa in Figures 14–16 limits **each** Euler component. A total rotation need not obey the same angle bound. The only change to the 40 copied files is that single caption in `isac/revised.py`. The record checker reconstructs that line before checking its original SHA-256 and reports `caption_updated`. Use the default copy for the current figures. Use `--recorded-title` with `isolate` for the original 40-file snapshot. A cross-version numerical comparison still applies, while an exact byte comparison of plots requires matching captions.

