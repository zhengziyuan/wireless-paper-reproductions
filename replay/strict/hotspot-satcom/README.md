# Figure 10 numerical implementation

[Figure 10, Table I LoS comparison](../../../fig10/README.md) · The LoS entries are −3 dB for protection and 20 dB for terrestrial fading. This page retains the separate +3 dB / 0 dB control.

This directory is isolated from the previously published `strict/hotspot-satcom` implementation. Its earlier configuration and results are retained in the original locations.

Start with the [portable case 13 replay and measured limitations](../validation/hotspot-fig10-case13-20261229/README.md). It runs without a solver and checks the two independently optimized sets of trajectories. The [grid evidence](../validation/hotspot-fig10-grid-20261229/README.md) separates the final IEEE display from the earlier thesis figure.

## Fresh Python optimization

The supplied supervisor uses Windows Job Objects and local file leases. It runs **one named stage** in a new process. It was tested on Windows, Python 3.12.16, NumPy 2.3.5, SciPy 1.18.1, CVXPY 1.9.3, Clarabel 0.11.1 and SCS 3.3.1, with one thread per numerical library. Use a dedicated empty local directory outside the code and virtual environment. The commands below assume PowerShell in this directory, a dedicated active environment and an existing absolute path provided in `$env:FIG10_SCRATCH`.

```powershell
python -m pip install -r requirements.txt
$common = @('--home', $env:FIG10_SCRATCH, '--u', '1', '--satellite-db', '20')
python -I -B run_guarded.py @common --inspect
```

Review the printed paths, versions, source digests and free space before launching a worker. Retain the inspection fingerprint in `$pin`. Use a short data path to avoid path-length limitations. If the solver packages have a separate installation, supply their absolute directory with `--site` in every invocation.

```powershell
python -I -B run_guarded.py @common --pin $pin --step scenario --after NEW --confirm-single-writer
```

Check the scenario and the receipt. Retain its `after` string separately in `$previous`. Only if `next_step` reads `projector-0000`, the first projector can be calculated with

```powershell
python -I -B run_guarded.py @common --pin $pin --step projector-0000 --after $previous --confirm-single-writer
```

For each further invocation, review the result and use its own `next_step` and `after`. An interrupted inner loop can yield the same step with a new accepted boundary. `closed` is terminal. In a run without intermediate yields the case 13 order is one scenario, 15 projectors, NoRIS 0 and 1, TwoStage 0 and 1, AO 0 and 1, then evaluation. The latter stores paired samples every 100 draws. The full configuration keeps 16 feeds and streams, K = 16 − U and all U+1 starts per scheme. A failed or capped start stays visible even when another design is selected.

- `run_guarded.py` is the user-facing single-stage launcher. `run_statistical_final_ieee_defaults.py` is the inner worker. The legacy `run_statistical_validated.py` belongs to the historical test contract.
- The inspection fingerprint binds the location, runtime, code and settings. It records what you inspected. Independently trust the checkout and dependency sources before use.
- The supervisor checks for 101 GiB free space plus a start margin, stops early at 24 MiB of Job writes, checks an 8 MiB checkpoint budget, and limits each Job to 600 seconds. Polling cannot enforce a hard filesystem quota.
- The common lock covers only cooperating programs. No other writer may use this data home. A pending lock, ambiguous process exit, unexpected partial file, source change or broken predecessor chain calls for manual review. Keep the original state. Never reuse a process ID or remove a lock just to proceed.
- Each language uses a shared explicit phase schedule. The optimizer sees the channel moments, power and NHU constraints. The figure readings are consumed only by separate comparison programs.

## MATLAB

From the repository root with the MATLAB JVM enabled, the first replay needs no CVX.

```matlab
base = fullfile(pwd,'replay','strict');
addpath(fullfile(base,'hotspot-satcom'));
v = fullfile(base,'validation','hotspot-fig10-case13-20261229');
addpath(v);
report = replay_matlab(v);
```

For a fresh independent optimization use a separately configured CVX 2.2.2 with SDPT3. The retained runs used MATLAB R2022b. Each call computes one start and returns its states and stopping records. The following runs AO start 0. The complete point also requires AO start 1 and both starts for `'NoRIS'` and `'TwoStage'`.

```matlab
cvx_solver sdpt3
r = case13_native_start(fullfile(v,'python','inputs.json'),'AO',0);
disp(r.checks)
disp(r.evaluation.hu_sum_rate)
```

With one HU, maximizing its QT lower SINR divided by a positive scale has the same optima as maximizing its log rate on the feasible improvement domain. This avoids CVX's approximate exponential-cone treatment. The original log rate and corrected, full-rank NHU constraints are checked after every step. The MATLAB function is an in-memory numerical entry with an optional checkpoint callback. Run it under your resource controls. The Windows Python launcher supervises the Python worker only.

For shared-channel MC, run from the repository root in a shell. Give a **new** scratch directory in place of `CHANNEL_DIR`. The ten temporary MAT files together occupy about 10.5 MB and do not belong in Git.

```sh
python -B replay/strict/validation/hotspot-fig10-case13-20261229/shared_draws.py CHANNEL_DIR
```

Then use `m = replay_mc('CHANNEL_DIR');` in the MATLAB session above. This uses the stored Python and MATLAB endpoints. The [array digests](../validation/hotspot-fig10-case13-20261229/shared-draws.json) refer to the original run's little-endian complex arrays, without MAT headers. Platform differences can change last bits. Verification uses meaningful numerical tolerances in addition to retaining byte identities.

## Scope of tests

The numerical packet includes independent polarizations, angular gradients, QT dual diagnostics and MC replay. Windows engineering tests cover owner identity, numerical guards, locks, exceptional returns, input binding, checkpoint continuity and corruption. Their synthetic inputs do not count toward any simulation budget. Use `python -B -m unittest discover -s . -p "test_*.py"` from this directory with the solver dependencies and a short, dedicated `WIRELESS_REPRO_TEST_HOME` path. No third-party binaries or manuscript figures are included.
