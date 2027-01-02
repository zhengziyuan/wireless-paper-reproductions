# Regenerate Figures 3–20 from the simulation inputs

[中文说明](GUIDE.zh.md) · [Shared model and provenance](../PROVENANCE.md) · [Independent checks](../README.md)

`regenerate.py` runs the position and beam optimizers again. It accepts the 50 paired simulated layouts and ten diffuse draws in [three input files](../inputs/). The same geometry file also contains held-out layouts. Only layouts 0–49 enter these figures. No previous array locations, power vectors, winners, CSVs, PDFs or SVGs enter the calculation. The output directory must be new.

For a short verification of records already in a checkout, use `../curves.py` and `../fullgrid/fullgrid_report.py` in their own directories. Those programs recompute tables from saved records. The workflow below starts from the inputs.

## Start with one point or one figure pair

Use Python 3.12 and the [pinned dependencies](../../../requirements.txt). Run the commands in this directory. A single BLAS thread is recommended for the many small matrix factorizations. Use new paths for every invocation.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B test_regeneration.py
python -B regenerate.py --key p-100-30 --output point
python -B regenerate.py --figures 3 4 --output convergence
python -B compare_figures.py convergence
python -B audit_endpoints.py convergence
```

`--key` runs one physical setting and writes new solver records. The example is the 30 dBm, linear Rician factor 100 setting shared across several figures. The slow optimizer receives the first stop of the sequential solver **computed during this run**, plus deterministic pitch starts. A `--key` run produces solver records only. For the complete Fig. 5–6 chart, including the per-channel fixed-beam comparison, run the following commands from the checkout.

```sh
python -B regenerate.py --figures 5 6 --output power_run
python -B compare_figures.py power_run
python -B audit_endpoints.py power_run
```

`compare_figures.py` needs at least one complete plot from `--figures` or `--pilot`. `audit_endpoints.py` also works on a single key. Inspect the JSON output, including `changed` and `different_stopping_indices` and, for grid runs, `deployment_changes`. Zero exit status alone does not imply matching endpoints. Numerical agreement and identical file bytes are separate checks.

To generate all non-grid figures, select one figure in each group.

```sh
python -B regenerate.py --figures 3 5 7 9 11 13 17 --output figures_03_18
```

Selecting any part of a shared chart requests its full panel group. An individual grid figure can be requested on its own. The table gives the CSV range in `curves/` or `fullgrid/` and the name of the shared SVG.

| Figures | SVG | Recomputed quantity |
|---|---|---|
| 3, 4 | `plots/convergence.svg` | 600 actual coordinate sweeps, statistical objective, lower bound and mean simulated rate |
| 5, 6 | `plots/power.svg` | Power in dBm, joint positions and instantaneous fixed-array controls |
| 7, 8 | `plots/factor.svg` | Rician factor in dB |
| 9, 10 | `plots/area.svg` | Aperture in wavelengths with the matched initial pitch |
| 11, 12 | `plots/users.svg` | User count with a common fixed MRT power policy |
| 13–16 | `plots/spatial.svg` | Independent, Bessel and sinc diffuse fields over 600 sweeps |
| 17, 18 | `plots/position.svg` | User-estimation errors in metres and actuator errors in wavelengths |
| 19, 20 | `fullgrid/fig19.svg`, `fullgrid/fig20.svg` | Feasible full grid by resolution with paired ten-draw and 1,000-draw rates |

## Build an input-only copy

This optional isolation step is useful to test for hidden file dependencies. `make_snapshot.py` copies an explicit set of model and solver code, C source, MATLAB coefficient generators and the three input JSON files. It checks their input digests. It excludes the reference results and both comparison programs. Use a fresh directory outside your checkout. For example, from this directory on a POSIX system run

```sh
python -B make_snapshot.py "$HOME/ma_clean"
python -B "$HOME/ma_clean/origins/ma/regeneration/regenerate.py" --figures 3 4 --output clean_chart
python -B compare_figures.py clean_chart
```

The last command runs from the original checkout **after** generation. `complete.json` contains the settings, versions, input digests and output digests, and is created only after all requested calculations finish. A failed attempt leaves its partial directory intact. Start a new directory after diagnosing the cause.

## Include the full grid search

Use x86-64 with AVX2 and a trusted local build of [sets.c](../../../strict/validation/two-timescale-ma-20261229/sets/sets.c). Keep floating-point contraction and fast math disabled. One Linux example with Clang follows. On Windows pass an equivalent locally built x64 DLL and set the thread counts before Python starts.

```sh
clang -O3 -mavx2 -ffp-contract=off -fno-fast-math -fPIC -shared ../../../strict/validation/two-timescale-ma-20261229/sets/sets.c -o sets_local.so
python -B regenerate.py --pilot --library ./sets_local.so --output pilot
python -B compare_figures.py pilot
python -B regenerate.py --library ./sets_local.so --output all_primary
```

The pilot runs `p-100-30`, `p-6-30`, `m-8-100-3` and `k-4-40`, both complete convergence figures, the first ten nonzero user-error levels and both guarded actuator curves, plus both 4×4 grids for all 50 layouts. The comparison checks these selected values as well as the two convergence charts. The full command covers all 100 distinct non-grid settings and 26 discrete resolutions. Allow substantial CPU time. The six-antenna dense grids and the 600-sweep simulations dominate.

By default, the full grid uses Python geometry coefficients. To reproduce the additional cross-language diagnostics, generate a new set of independent coefficients using MATLAB R2022b. Run in this directory with the JVM enabled.

```matlab
addpath('../fullgrid')
prepare_fullgrid('coefficients')
```

```sh
python -B regenerate.py --library ./sets_local.so --fields coefficients --output paired
python -B compare_figures.py paired
python -B audit_endpoints.py paired
```

The optional files hold fields, gains and grid coordinates derived from the input geometry alone. Each language undergoes the full search. Omitting `--fields` leaves seven cross-language diagnostics blank per grid row. All plotted data still come from the full Python-coefficient search. Both continuous controls, the earlier local grid comparator and its nested-grid candidates are regenerated. The optional D=3 permutation study uses the ten original draws for an explicitly labeled selection experiment. It has no effect on the main grid winners. `--skip-order` skips that supplementary calculation.

## What the checks establish

- [Point construction](source_point.py) holds the direction convention, motion box, half-wavelength spacing, stopping rules and channel draws fixed. A first-order miss invokes an independent trust-region solve, then contact equations for an unresolved MRT position. An uncertified selected endpoint stops generation. Per-start logs retain unsuccessful attempts.
- Fixed-array MRT chooses between two feasible power candidates per instantaneous realization. The full-beam local comparator also retains the feasible MRT and nonnegative ZF candidates. No claim of a globally optimal continuous design is implied. Early stopping and cap counts remain in the fresh records.
- Figure 17 redesigns from disturbed user estimates, then scores at the unperturbed users. Figure 18 reserves 0.05 wavelengths at each wall and requires pair distances of at least `0.5 + 2√2 × 0.05` before the actuator error. Its plotted mean is from the guarded design.
- [Grid generation](grid_from_inputs.py) uses the same statistical target, symmetry screening and exact finalist products as [the full-grid search](../fullgrid/METHOD.md). The deployed sorted set follows the documented near-tie policy. A fresh channel draw cannot influence grid selection. Only the paired rate evaluation uses the 1,000 new draws per layout.
- [Table checks](compare_figures.py) compare numerical columns to the released simulation tables within an absolute tolerance of `1e-6`. Standard errors use layout means. SVG byte identity is reported separately. [Endpoint checks](audit_endpoints.py) also report changes in stopping indices, coordinates, rates, strict maximizers, product hashes and deployed sets. Small numerical differences can change active-set decisions or strict ties on another platform. The comparison commands never modify the run.

## Completed input-only check

[Verification record](verification.json) · [Numerical and graphical checks](compare_figures.py) · [Layout identity](audit_endpoints.py)

The pilot exercised the public generator and five tests. The full repeat used the same functions in separate bounded runs, so the published check is a staged execution of the calculation. Each Python calculation started in a fresh copy containing 43 code files and the three input JSON files. A runtime check blocked reads from the reference model and results tree. The grid screen also received a locally compiled kernel and new MATLAB operands computed only from the geometry. The joins used only the new records. An independent final comparison opened the published tables and endpoints. The 19 successful stages took about 45 minutes combined on the test host, including setup and verification and excluding queue time.

| Check | Result |
|---|---|
| Primary figure tables | 55,756 numerical cells in 29,628 rows within `1e-6` |
| Charts | All nine main SVGs and the supplementary ordering SVG matched byte for byte |
| Coordinate stops | All 10,000 endpoints and first-stop indices matched |
| Joint solutions | All 9,700 endpoints matched, including three trust-region and three contact repairs |
| Grid solutions | All 5,200 receiver and coefficient combinations matched in deployment, strict maximum and exact product digest |

Only Figure 17's CSV differed in bytes. With ten error levels per block instead of batches of 25 or 50, the maximum difference in a mean or standard error was `1.42e-14` bit/s/Hz. Three supplementary eight-antenna spatial settings use sweeps alone, which explains the 300 fewer joint solves. These checks concern reproducibility under an explicit physical model. They do not establish that a selected continuous solution is globally optimal.
