# Can a few continuous restarts close the dense-grid gap?

[中文](GUIDE.zh.md) · [Method](METHOD.md) · [Results](methods.csv) · [Paired differences](gains.csv) · [Standalone solver](practical.py)

In the [full grid comparison](../fullgrid/README.md), six-antenna ZF with the finest grid exceeded the two-start continuous design by 0.411 ± 0.089 bit/s/Hz on 1,000 fresh channel draws per layout. A continuous array can occupy any feasible grid position, but a local optimizer may never visit its neighborhood. This experiment changes the starting positions and keeps the statistical criterion and all fast-channel rules fixed.

The four- and six-antenna panels use 50 recovered simulated layouts, one fewer user than antennas, a total power of 1 W, linear Rician factor 100 and half-wavelength minimum spacing. Each beam rule sees the same layouts, start bank and paired scatter. All array choices are locked before fast-channel evaluation. The expensive controls are kept outside the practical selection pools.

## Computational budgets

| Policy | Additional initial arrays | Continuous solves per layout and beam |
|---|---|---:|
| `base` | Two standard lattices of pitch 0.5 and 1.6 | 2 |
| `blind` | First four feasible arrays from a deterministic random bank | 6 |
| `screen1`, `screen4` | Best one or four out of 256 feasible arrays by the statistical score | 3 or 6 |
| `coarse1`, `coarse4` | Best one or four distinct shapes on the $4\times4$ grid | 3 or 6 |
| `mixed` | Four screened arrays and four coarse-grid arrays | 10 |
| `dense` | Complete statistical search with $D=18$ or $12$ | 0 |
| `polished` | One continuous solve initialized by `dense` alone | 1 |

The combined policy scores 256 feasible continuous proposals plus 1,820 four-antenna or 8,008 six-antenna coarse sets. At the finest six-antenna grid there are 5,042,436,754 feasible sets per layout before symmetry reduction. Even when the dense winner is already on disk, the cost of obtaining it belongs to that benchmark. The polished solution is a high-cost comparison with no claim of global continuous optimality.

## Six-antenna ZF catches up in the mean

With ten continuous starts the achieved mean was **33.0656 bit/s/Hz**, compared with **33.0576** for the $12\times12$ grid. The difference of **+0.0079 ± 0.0392** is small relative to its paired standard error. The continuous policy won on 36 layouts and lost on 14. The largest absolute layout difference was 0.959. The data support a reduction in the mean gap on these layouts, without establishing equivalence or uniform improvement.

![Achieved-rate differences from the dense statistical benchmark](restart.svg)

| Antennas | Beam | Two starts | Ten starts | Dense grid | One solve from dense | Ten minus two |
|---:|---|---:|---:|---:|---:|---:|
| 4 | MRT | 16.4108 | 16.4857 | 16.3838 | 16.4777 | +0.0749 ± 0.0504 |
| 4 | ZF | 21.1164 | 21.1184 | 21.1169 | 21.1200 | +0.0020 ± 0.0016 |
| 6 | MRT | 18.6912 | 20.5398 | 18.7862 | 21.0391 | +1.8486 ± 0.3034 |
| 6 | ZF | 32.6470 | 33.0656 | 33.0576 | 33.2276 | +0.4186 ± 0.0768 |

All rates use the same 1,000 fresh draws per layout, in bit/s/Hz. The columns keep the solver's antenna order. Differences use one paired standard error across the 50 layout means.

**Which extra work helps?** For six-antenna ZF, four unscreened additions gained 0.3145 over the two-start baseline. Four screened continuous additions gained 0.3111 and four coarse additions gained 0.3173. At the same six-solve budget these means are close. The screened-minus-blind paired effect was −0.0033 ± 0.0320. The combined policy used four more solves, gaining another 0.1041 ± 0.0410 over blind. It selected 14 lattice solutions, 21 screened solutions and 15 coarse starts after refinement. This supports exploring multiple basins. It gives little evidence for a special advantage from screening 256 random proposals alone.

For six-antenna MRT the coarse starts made a larger difference. Four such additions reached 20.2941, compared with 19.5791 for four blind additions. The ten-start policy reached 20.5398. For four antennas the double lattice remained the winner in 46 MRT and 47 ZF layouts. Start diversity has a different payoff across configurations.

If a dense result is already available, one continuous refinement added 0.1700 ± 0.0157 in six-antenna ZF and 2.2529 ± 0.2138 in six-antenna MRT. This additional computation uses a particularly strong starting point. The six-antenna ZF improvement over the ten-start policy was 0.1621 ± 0.0461.

## How informative is statistical ranking?

![Comparison of statistical score difference and achieved rate difference by layout](transfer.svg)

Keeping an incumbent protects the statistical score. It cannot protect every achieved rate. For example, the mixed six-antenna MRT policy improved on the two-start rate on 35 layouts, tied on 13 and lost on two despite increasing the statistical score there. Against the dense reference, four-antenna ZF recorded 18 such reversals.

![Ranking agreement and half-sample evaluation](ranking.svg)

Within the ten-start pool, agreement with the rate ordering on 1,000 fresh draws was 93.9% for four-antenna MRT, 90.2% for four-antenna ZF, 99.2% for six-antenna MRT and 98.5% for six-antenna ZF. This calculation excludes statistical ties. In six-antenna ZF, 2,146 of 2,178 eligible pairs agreed. On the descriptive subset separated by more than two paired sampling errors, 2,072 of 2,082 agreed. The latter filter uses observed outcomes and favors easier comparisons.

As a check, selecting an empirical winner on 500 draws in six-antenna ZF gained 0.00202 ± 0.00077 relative to the frozen statistical choice on those draws. Its gain on the other 500 was −0.00003 ± 0.00099 after swapping and averaging halves. These estimates concern the tested candidates on the same 50 layouts.

**Order sensitivity.** For the six-antenna ZF comparison to the dense grid, the ten original draws gave −0.0045 ± 0.0412 in solver order. Sorting both arrays by coordinates before evaluating the 1,000 fresh draws gave +0.0042 ± 0.0391, close to the raw +0.0079. A single layout can be more sensitive. On six-antenna MRT, changing labels alone changed the ten-draw mean by up to 1.279 and the fresh mean by up to 0.087 for the combined policy.

## Termination and independent checks

Of 3,000 requested continuous solves, 11 shared a start already evaluated for the same layout and beam. **2,986 of 2,989 distinct runs** met the exit, feasibility and first-order tests. The other three were feasible to the numerical tolerance, but we did not classify them as converged. None was selected by any of the policies.

| Array and layout, zero-based | Start | Iterations | Exit |
|---|---|---:|---|
| 4-antenna MRT, 24 | `blind1` | 320 | SLSQP 9, iteration cap |
| 6-antenna MRT, 31 | `sample3` | 44 | SLSQP 8, positive directional derivative |
| 6-antenna MRT, 32 | `blind2` | 47 | SLSQP 8, positive directional derivative |

There were 14,462 decreases larger than $10^{-9}$ among 71,865 solver callbacks, and 14,435 drops when the sequence was restricted to feasible observations. The log contains 208 infeasible trial points. Callbacks can precede acceptance in a line search. The final retention test accepted the feasible returned position in all 2,989 runs.

The smallest computed distance over all terminals was 0.499999999962 wavelengths, within the stated $2.5\times10^{-9}$ numerical tolerance of 0.5. No terminal left its box. The MATLAB check independently verified the 3,200 endpoint entries, including shared starts and the 200 fixed dense references. It evaluated 6,464,000 fast-channel returns and checked 1,010,000 of them individually against Python. The remaining checks use layout means, half-sample means and paired errors. The largest rate discrepancy was below $4\times10^{-12}$ bit/s/Hz. Power error was below $1.3\times10^{-15}$ W.

The geometry-only design pass took about 25 seconds on one host with the dense winners already available. Evaluating the frozen arrays in Python took 19 seconds. The portable and full MATLAB checks together took 63 seconds including startup. These measurements exclude the earlier complete grid searches and waiting time.

## Reproduce locally

Run from this folder inside the repository. Keep the neighboring MA code, input files, previous grid results, [full-grid files](../fullgrid/README.md) and the sibling `strict` validation tree. Use the tested Python 3.12 and [pinned NumPy and SciPy versions](../../../requirements.txt). A single-threaded numerical library is efficient for these small matrices.

For a direct run using only the simulated inputs and the solver code, execute `python -B practical.py 6 ZF --csv example.csv`. It solves all 50 layouts, then builds the fast channels and evaluates both label orders against the two-start baseline. Choose a new output filename. Supply `--method` to change the practical policy or `--layouts 0 17 49` for a shorter run. [The function](practical.py) `choose(n,mode,u,b,bank_id,method)` also accepts a custom direction matrix and gain vector. Neither this function nor the practical run needs stored solutions or a dense-grid search.

For the published experiment including the dense benchmark, use

```sh
python -B test_restart.py
python -B restart_report.py
python -B restart_plot.py
python -B restart_design.py 6 ZF --layouts 0 17 49
python -B restart_rates.py --n 6 --mode ZF --layouts 0 17 49
```

The first three commands check the released data and figures. The fourth solves the starts again using geometry alone. Remove `--layouts` to use all 50. SLSQP trajectories can differ across versions and platforms, so the command reports the change in the achieved statistical score. The fifth command evaluates the frozen arrays. Running `python -B restart_rates.py` checks the physical returns for every array.

The portable MATLAB R2022b check needs no exchange files.

```matlab
four = check_restart(4);
six = check_restart(6);
```

For the 1,000 fresh samples export the shared draws and individual rate witnesses into a fresh folder using `python -B restart_rates.py --export checks`. This requires about 33 MB and refuses to overwrite a file. In MATLAB use

```matlab
four = check_restart(4,'checks');
six = check_restart(6,'checks');
```

## Files and interpretation

* [methods.csv](methods.csv) lists the number of continuous solves, screened proposals, dense-grid workload, selected seed origins and mean rates. `mean_calls` counts SLSQP function evaluations, excluding proposal screens and diagnostic evaluations. `passed` counts selected continuous terminals satisfying the stop and stationarity tests. The fixed dense reference has no solver stop.
* [gains.csv](gains.csv) gives `method` minus `against`. Paired standard errors use 50 layout differences. Signs ignore magnitudes at most $10^{-8}$. `reversals` counts positive score gains paired with negative achieved-rate changes.
* [labels.csv](labels.csv) compares sorted positions minus their solver order on the same draws. [ranking.csv](ranking.csv) gives fractions of correctly ordered candidate pairs and the diagnostic using two half-samples. [layouts.csv](layouts.csv) contains the main per-layout comparisons.
* [solvers.csv](solvers.csv) shows the standalone costs by seed family. [summary.json](summary.json) counts distinct runs, avoiding double counting repeated starts. [native.json](native.json) contains the two MATLAB checks.
* `design-*.json` preserves each start identifier, retained coordinates, selection, solver exit, multiplier certificate and callback diagnostics. Layout zero also includes all callback values and minimum slacks for each solve. `scores-*.json` contains the paired results, two half-sample means and sampling errors for each endpoint. Field order is specified by `endpoints` and `ranking`. All saved layout, site and permutation indices are zero-based.
