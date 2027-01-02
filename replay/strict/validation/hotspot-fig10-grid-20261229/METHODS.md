# Figure 10 · methods and replay

[Figure 10, Table I LoS comparison](../../../../fig10/README.md) · The LoS entries are −3 dB for protection and 20 dB for terrestrial fading. This page retains the separate +3 dB / 0 dB control.

[Results and reference readings](README.md) · [Statistical model](grid_math.py) · [Endpoint verifier](verify_grid.py) · [Native MATLAB solver](../../hotspot-satcom/fig10_native_start.m)

## Experimental unit

A case has U = 1…6 hotspot users and K = 16 − U protected users. It uses 16 feeds, 16 simultaneous streams, 25 RIS subpanels, 100 W and unit noise. The terrestrial Rician factor is 0 dB. A protected user's linear SINR target is 10^0.3. The case ID is U plus 6 times the satellite factor in dB divided by 10. The special [case 13 archive](../hotspot-fig10-case13-20261229/README.md) includes intermediate states. The other cases provide all terminal designs, recorded objective histories, stop summaries, precision warnings, diagnostics and the 1,000 rates for each chosen design. Only the compact archives are distributed. Private simulation files and large restart logs are unnecessary for the portable checks.

Within each case and language, each scheme uses start IDs 0 through U. NoRIS uses the direct paths. TwoStage optimizes a phase criterion before its active design. AO alternates active and phase updates. Each language selects its largest passing statistical objective per scheme, breaking exact ties in favor of the first start. All non-winners count. The reference readings never enter the optimization or selection.

## Independent checks

1. Reconstruct the first and second moments of the complex Gaussian links. Condition on the ground link to account for the shared satellite-to-RIS channel. Evaluate the joint fourth-moment terms needed for the angular criterion and check its gradient at saved phase endpoints. For the protected-user direction matrices, numerical quadrature is independent of the worker's integration. Verify trace, positive semidefiniteness, Hermitian symmetry and the square of the combined projection.
2. For a fixed phase, let Q be a channel second moment and W the full matrix of precoders. The expected received power of stream j is the quadratic form of column j in Q. The denominator contains unit noise and every other stream. The corrected quadratic transform (QT) applies a vector auxiliary to the square root of Q. The printed scalar formulation is insufficient for a general full-rank moment. For details see the [one-user analysis](../hotspot-fig10-case13-20261229/README.md).
3. The active block maximizes the sum of logarithms of one plus the fixed-auxiliary lower SINRs on its domain. MATLAB uses SDPT3 and the geometric mean of these positive arguments divided by fixed positive scales. Taking logarithms gives a positive multiple of the original objective plus a constant. This preserves the subproblem maximizers. The one-user objective can be optimized directly. Independent checks recompute feasibility and the lower-bound inequalities. A separate tangent-plane estimate with nonnegative multipliers bounds the fixed-auxiliary objective numerically. Its refinement only changes the estimate. It does not change the recorded design. The multiuser absolute tangent gaps and the one-user relative dual gaps have different definitions. Among cases 14–18 the largest absolute tangent-gap diagnostic was 8.44 × 10⁻⁵ bit/s/Hz. Inaccurate statuses remain visible.
4. Keep the 200-iteration active and outer caps, 100,000-step phase cap, 10⁻⁴ relative objective stop and 10⁻⁶ phase-gradient threshold. A small objective increment is evidence of that stopping test alone. Power must be at most 100 × (1 + 10⁻⁵) W. The absolute linear SINR shortfall must be at most 10⁻⁵. The maximum squared-modulus error must be at most 10⁻¹². The stored primal and QT-inequality tolerances are 10⁻⁵. The new runs preserve the original solver-specific warnings.
5. For each selected fixed design, evaluate 1,000 independent channel draws with shared primitive random numbers across schemes and languages. `rate` is the analytic moment-based sum of log rates. `empirical_ratio` applies the rate expression to mean sampled powers. `sample_mean` averages the 1,000 instantaneous sum rates. Its estimated standard error uses the sample standard deviation divided by √1000. The paired difference is MATLAB minus Python on matching draws. Its standard error is computed from the individual differences. These estimates do not quantify uncertainty in the unknown original geometry or in a historical optimization.

The record of each new full-trajectory check precedes reduction to terminal states. On the portable files, `verify_grid.py` independently checks the terminal rates, phase residuals, constraints, selected IDs, all sample vectors and stopping histories. Some diagnostics of discarded intermediate iterates are recorded summaries. To independently inspect every iterate, create a fresh archive as described below.

## Repeating the calculations

From the repository root with the [replay dependencies](../../../requirements.txt), run `python -B replay/verify.py`. This includes the dedicated one-user replay. For the 20 dB comparison alone, enter this directory and run

```sh
python -B comparison.py --db 20
python -B plot_comparison.py 20 output.svg
```

For MATLAB sample verification of the U = 6, 20 dB coordinate, generate the ten standard-normal blocks once. Choose a new, writable scratch folder in place of `DRAW_DIR`.

```sh
python -B shared_normals.py 6 DRAW_DIR
```

Then in MATLAB R2022b, in this directory, run

```matlab
addpath('../../hotspot-satcom')
result = check_samples('case-18','DRAW_DIR');
assert(result.checked == 6000 && result.max_abs < 1e-9)
```

This entry uses only the released designs and common draws. A separate execution on the released case 18 files reproduced all 6,000 samples with a maximum absolute difference of 1.32 × 10⁻¹² or less. To optimize one new MATLAB start with a configured CVX 2.2.2 and SDPT3, read the case's inputs and choose a valid start ID. A full comparison needs all starts.

```matlab
cvx_solver sdpt3
f = jsondecode(fileread(fullfile('case-18','inputs.json')));
one = fig10_native_start(f,'AO',0);
disp(one.checks)
```

For a fresh Python run, follow [the single-stage instructions](../../hotspot-satcom/README.md) with the required `--u` and `--satellite-db`. Use a fresh data home and review each handoff. On a closed, quiescent Windows case, `export_closed.py` verifies predecessor links and exports a numerical archive to a new file outside that home. Give the exact terminal `after` value from the last accepted stage. From this directory, for case 18, use

```powershell
python -B export_closed.py --case 18 --home $env:FIG10_SCRATCH --after $previous --output point18.json
```

The MATLAB call `replay_grid_matlab('point18.json')` checks the resulting pre-reduction archive without calling an optimizer. The exporter was cross-checked against the case 18 archive, including all 21 Python starts. The archive requires the original guarded worker history. It cannot be generated from the compact endpoints alone.

## Retained interruptions

- Case 4 had two MATLAB heap errors (`0xc0000374`). The first NoRIS attempt stopped before the first committed event. A new process computed all five missing starts. TwoStage finished all five starts and wrote its result before exiting abnormally. A fresh process verified 60 chained events (20, 10, 10, 10, 10), rebuilt the five results without solving and matched the entire serialized result byte for byte. Its SHA-256 is `a38a87a9e34bd32380beb7f90b1299773f7ea3cd0d68fa53057db15e99ec1199`. Both original processes remain failed in the record.
- In case 14 the first native NoRIS worker completed ID 0, then stopped before ID 1 because a nested callback reused a variable name. The callback was corrected and only IDs 1 and 2 were added. A first independent verifier attempt also exposed a contraction-index error. The corrected check re-evaluated all saved states.
- In case 16 MATLAB reported a heap error on exit after NoRIS had serialized five results. The process remains recorded as a failure. A fresh MATLAB process reconstructed those five outputs from the 25 committed events, checked each predecessor, recomputed the physical endpoints and required byte-identical serialization. The resulting SHA-256 is `82a3cb745b6532e846ea6041e813003be5eb25616c67505b533cb30e29de6280`. An initial replay probe that requested an unavailable CVX initialization was discarded. The verified replay checked the committed initial precoders directly, without re-optimizing. Independent QT and paired-draw checks followed.
- Table I also lists a 20 dB terrestrial link and −3 dB protected-user target for LoS. None of those numbers are mixed into this comparison. The open record distinguishes numerical consistency under the reconstructed inputs from fidelity to the authors' unknown inputs and curves.
