# Full statistical searches for movable antennas on the recovered layouts

[中文导读](GUIDE.zh.md) · [Model, coverage and precision](METHOD.md) · [Figure 19 table](fig19.csv) · [Figure 20 table](fig20.csv) · [Order check](ordering.csv)

Figures 19 and 20 test how grid resolution affects placement. Here every grid uses the same 50 simulated layouts from the recovered source, with the paper's statistical objective for placement and a separate channel simulation for the achieved sum rate.

The [earlier recovered-layout study](../grids.py) exhausted the unordered sets at $D=3,4$ and used local moves at larger resolutions. This extension retains that evidence for comparison. It searches the complete grid at each resolution, including the coarse grids. The [existing search kernel](../../../strict/validation/two-timescale-ma-20261229/sets/sets.c) is shared with the separate 100-layout experiment. This extension generates its own fields and scores for the recovered layouts.

## Conditions and figures

| Figure | Antennas | Users | Grid size per axis | Array region in wavelengths |
|---|---:|---:|---|---|
| 19 | 4 | 3 | 3–18 | $[-1.6,1.6]\times[-1.6,1.6]$ |
| 20 | 6 | 5 | 3–12 | $[-1.6,1.6]\times[-1.6,2.4]$ |

The aperture includes the boundary. Minimum separation is half a wavelength. The transmitter shares 1 W across all beams. The linear Rician factor is 100. The statistical search uses the folded direction convention of the recovered model. Each selected set is deployed in increasing grid-index order and held fixed for the entire channel experiment. Panel columns use the original 10 scatter draws and a fresh 1,000 draws per layout. All plots use newly calculated rates. No paper readout enters the objective, candidate list, stopping decision or plotted data.

![Full four-antenna grid comparison](fig19.svg)

![Full six-antenna grid comparison](fig20.svg)

## What changed

At the finest tested grid, full search improved the achieved rate most for six antennas with MRT. Its gain over the earlier grid search was **2.967 ± 0.276 bit/s/Hz** on the 1,000 fresh draws. In 49 of 50 layouts the gain exceeded $10^{-8}$ bit/s/Hz, with one tie at that tolerance. The corresponding gain for four antennas with ZF was much smaller at **0.0123 ± 0.0021**.

| Antennas | Beam | $D$ | Grid, original 10 | Grid, fresh 1,000 | Fresh gain over earlier grid | Fresh gain over refined continuous |
|---:|---|---:|---:|---:|---:|---:|
| 4 | MRT | 18 | 16.3433 | 16.3838 | +0.5857 ± 0.0911 | −0.0270 ± 0.0513 |
| 4 | ZF | 18 | 21.1047 | 21.1169 | +0.0123 ± 0.0021 | +0.0005 ± 0.0023 |
| 6 | MRT | 12 | 18.8048 | 18.7862 | +2.9668 ± 0.2760 | +0.0950 ± 0.3281 |
| 6 | ZF | 12 | 33.0841 | 33.0576 | +0.4035 ± 0.0478 | +0.4106 ± 0.0886 |

All entries are in bit/s/Hz. The two gain columns use paired layout differences with one standard error. The earlier grid comparator uses the same increasing site order. The table uses the prescribed largest $D$ in each panel. Larger $D$ need not yield the largest simulated mean.

* The four-antenna results and six-antenna MRT put the refined continuous solver within one paired standard error of the complete grid benchmark at those resolutions. For six-antenna ZF the grid solution has a higher mean, with wins on 29 of 50 layouts. The continuous algorithm starts from two arrays and can stop at different local solutions.
* The statistical score determines placement. Its scale can differ appreciably from physical throughput. For six-antenna ZF at $D=12$ the statistical score is 20.8203, while the achieved rate is 33.0576 on fresh channels. [The line-of-sight limit](METHOD.md) shows how such a gap arises.
* A finer **nested** grid never reduced the statistical maximum beyond $10^{-8}$ in 2,700 paired checks. Achieved rate fell beyond that tolerance in 211 checks on ten draws and 41 on a thousand. These are comparisons of layout means, with repeated layouts across different grid pairs.

## What is exhaustive

Across all 50 layouts and 26 resolutions, each statistical model represents 459,290,172,000 feasible unordered sets. Grouping translations and central inversions reduces this to 46,357,055,400 representative shapes. The largest population, at six antennas and $D=12$, has 5,042,436,754 feasible sets per layout. The shared screen assumes IEEE binary64 with the rounding and compiler conditions in [METHOD.md](METHOD.md). The final product comparisons are exact for the retained frozen operands.

Python and MATLAB inputs gave the same strictly maximizing tuple in 1,442 of 2,600 cases. The other differences were 856 translations and 302 central inversions, possibly with a shift. At the prescribed $10^{-11}$ bit/s/Hz deployment tolerance, the earliest qualifying tuple **agreed in all 2,600 cases**, including every earlier coarse result. The convention matters. Without it, the largest difference between two strict winners on the same layout reached 0.205 bit/s/Hz on fresh scatter.

MATLAB verified 19,415 retained placements using exact integer arithmetic on its own fields. It checked 3,434,000 individual Python returns and evaluated another 404,000 draws for the two order-selection controls. The largest rate discrepancy in the full replay was below $1.3\times10^{-11}$ bit/s/Hz. Its transmit power error was below $1.2\times10^{-15}$ W and its largest off-diagonal ZF amplitude below $8.6\times10^{-13}$ in noise-normalized units.

## Why hold antenna order fixed?

![Selection on ten channel draws and validation on a thousand fresh draws](ordering.svg)

At $D=3$, selecting a labeled array on the same ten draws used for evaluation increased the apparent mean by 0.191–0.600 bit/s/Hz across the four cases. Reusing those choices without reselection on a thousand new draws changed the mean by **−0.0154 to −0.0035** relative to increasing site order on the statistical set. Much of the apparent gain was available even by changing antenna labels alone. The small six-antenna ZF reordering effect displayed as −0.000 is −0.000185 before rounding.

This diagnostic uses all 3,024 four-antenna assignments and all 60,480 six-antenna assignments per layout from the [earlier ordered search](../finite.py). The main design always uses statistical information alone. For $D>3$ the full search maximizes the statistical criterion over unordered sets. No claim of finite-sample optimization over every labeling follows from that result.

## How to read the release

* [Figure 19](fig19.csv) and [Figure 20](fig20.csv) give one row per $D$ and receiver. `sets` and `shapes` count feasible unordered sets and screened shapes **per layout**. `stat` is the mean statistical objective at the chosen sites. `original` and `fresh` are the two achieved mean rates. Their `_se` columns use 50 layout means. `conditional_se` estimates fresh-scatter sampling error with the layouts fixed. The four placement controls and two earlier grid evaluations have their own columns.
* [methods.csv](methods.csv) collects all methods. `grid` is the main curve. `native` applies the same near-tie rule to the MATLAB fields. `frozen` and `frozen_native` use exact rational maxima on the respective frozen fields. `prior` preserves the earlier search's antenna order and `sorted_prior` assigns increasing indices to the same set. The `reversed` row reverses the new deployment. Rows with $D=0$ are controls evaluated once and carried unchanged across resolutions.
* `source` is the historical continuous solver in the matching aperture. `refined` uses the improved two-start continuous designs. `fixed` and `wide` are the stationary two-row lattices at pitch 0.5 and 1.6. [paired.csv](paired.csv) always subtracts the named comparator from `grid`, layout by layout. Positive and negative counts ignore magnitudes at most $10^{-8}$.
* [nested.csv](nested.csv) reports fine minus coarse changes when one grid includes every point of the other. [ordering.csv](ordering.csv) reports the independent test of antenna labels at $D=3$. It includes the original statistical set, the best labeling of that set on ten draws and the best labeled array on ten draws.
* `sets-N-DD.json` holds the canonical finalist shapes, maximum scores, product digests, exact and near-tie counts, and placements for all 50 layouts. `rates-N-DD.json` holds the 50 objective values, original and fresh layout means, power and leakage checks, and cross-language counts. Resolution 00 contains the four controls. [summary.json](summary.json) gathers panel metrics and [native.json](native.json) records the MATLAB checks.

## Reproduction

Use the tested Python 3.12 and [pinned NumPy and SciPy versions](../../../requirements.txt). Run from this directory in the repository. The neighboring `ma` code and inputs, and the sibling validation tree under `strict`, are needed. For many small matrices a single-threaded linear algebra library is efficient.

### Offline checks

```sh
python -B test_fullgrid.py
python -B fullgrid_report.py
python -B fullgrid_plot.py
python -B fullgrid_search.py 6 12 0
python -B fullgrid_rates.py --n 4 --points 3 18
```

These commands verify the recorded decisions, numerical tables, SVG files and selected rate curves. The single-layout command expands all placements of the retained shapes and recomputes the exact products. A change in the local trigonometric library can change the least significant bits of the frozen operands. The replay identifies that case and checks the scores on the retained placements.

### Repeat the enumeration

The shared C screen assumes an x86-64 CPU with AVX2. Compile the repository source locally with contraction and fast math disabled. For example on Linux with Clang, choose a new local library filename.

```sh
clang -O3 -mavx2 -ffp-contract=off -fno-fast-math -fPIC -shared ../../../strict/validation/two-timescale-ma-20261229/sets/sets.c -o sets_local.so
python -B fullgrid_search.py 6 12 0 --library ./sets_local.so
python -B rescan_fullgrid.py --n 4 --points 3 4 --library ./sets_local.so
```

On Windows use a compatible x64 toolchain with the same arithmetic flags and specify its library path. Only load a library built from trusted source. For a paired search generate fresh MATLAB operands first, then pass the folder to Python. Without the `--library` option the scan commands verify the saved finalist lists only.

```matlab
prepare_fullgrid('operands');
```

```sh
python -B rescan_fullgrid.py --library ./sets_local.so --fields operands
```

With no resolutions or layouts specified, the last command visits every grid and layout. The dense six-antenna searches can take many minutes. The paired mode carries two layouts and both numerical implementations in four independent vector lanes. If only the Python model is wanted, omit `--fields operands`.

### Portable MATLAB verification

The short check reads the released JSON only. In MATLAB R2022b run

```matlab
four = portable_fullgrid(4);
six = portable_fullgrid(6);
```

The optional second argument is a vector of resolutions, for example `portable_fullgrid(6,[3 12])`. The routine rebuilds the coordinates directly from the integer site indices, checks boundaries and separation, and uses a Cholesky factor for the statistical ZF objective and thin QR for the physical beam. It evaluates all ten original draws per layout and compares each **layout mean** to the public values. Outputs `original`, `original_se` and `stat` have one row per tested resolution and columns MRT and ZF. The field `matched` counts contributing draws, `placements` counts the compared layout means. A full quick check covers 26,000 draws and 2,600 layout means. It uses the published placements and does not rerun the C screen or rational comparison.

### Full MATLAB verification

```sh
python -B fullgrid_rates.py --export checks
```

The rate command evaluates all curves and writes numerical exchange files to a new folder. It fails if a destination file already exists. For the paired search and the rate checks together allow about 85 MB for regenerated binary data. They are not required as downloads. In MATLAB R2022b with the JVM enabled run

```matlab
four = check_fullgrid(4,'checks');
six = check_fullgrid(6,'checks');
```

A shorter replay uses `python -B fullgrid_rates.py --n 6 --points 3 12 --export example` followed by `check_fullgrid(6,'example',[0 3 12])`. MATLAB independently constructs the statistical fields and checks the exact comparisons on the expanded survivor lists. The two implementations use identical scattering samples for physical returns. MATLAB regenerates the channel, computes the beams and checks every original and fresh draw of the main grid and four controls. Full candidate coverage uses the shared C screen and the independent counts discussed in [METHOD.md](METHOD.md).
