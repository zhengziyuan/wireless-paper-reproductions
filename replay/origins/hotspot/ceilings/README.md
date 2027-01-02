# Physical rate ceilings for instantaneous hotspot service

[中文导读](GUIDE.zh.md) · [Proofs and assumptions](DERIVATION.md) · [All 35 means](means.csv) · [245 method summaries](methods.csv) · [One-hotspot brackets](single.csv)

Can the reported sum rates fit within the physical link budget on each channel draw? This supplement computes independent upper bounds before reading any method's scores. It uses the 100 W grid in [transfer.py](../transfer.py), physical coordinates and [instantaneous input bank](../instant-inputs.json) shared with the main simulation. All comparisons use the 1,000 paired channel draws in each [transferred setting](../transferred). Figures are generated from numerical tables only.

![Matched physical ceilings for the five panels](overview.svg)

## Which limit applies?

The objective is the sum of hotspot rates in bit/s/Hz. Each of 16 satellite feeds contributes to a common **100 W total** budget. The system has 16 simultaneous terminals. The protected terminals each require 3 dB SINR, and receive only the direct path. The clustered hotspots see the direct path and, when enabled, a common 25-cell surface. Noise is normalized to one after applying the link budget at 200 MHz bandwidth and combined linear gain $10^5$ applied once.

| Column | Permitted surface action on this draw | Rates tested |
|---|---|---|
| `direct_upper` | Surface path off | Direct |
| `random_upper` | Exactly this draw's random phase | Random |
| `any_upper` | Any common vector of 25 unit-modulus coefficients | Trust, AO20, Alternating, Joint, Normalized |

The third class also includes the fixed Random solution. A separate check compares it with this larger class. Direct is a distinct surface-off configuration. Adding a surface with fixed unit amplitudes can change a particular channel destructively. No numerical ordering of all three bounds is assumed.

| Case IDs | Panel | Horizontal coordinate | Fixed condition |
|---|---|---|---|
| 00–05 | 4a | 1 through 6 hotspot users | Satellite Rician K = 10 dB |
| 06–11 | 4b | 1 through 6 hotspot users | K = 20 dB |
| 12–20 | 8a | K = 0, 3, …, 24 dB | 6 hotspot users |
| 21–28 | 8b | K = 0, 3, …, 21 dB | 1 hotspot user |
| 29–34 | 9 | 4,000 to 24,000 elements **per cell**, step 4,000 | 6 hotspot users, K = 12 dB |

The 28,000-element endpoint of panel 9 is exactly case 16. Count it once among the 35 distinct settings. The plots share that endpoint. The same underlying scatter streams are used across settings.

## Reading the differences

`upper − returned rate` is the remaining space under the indicated upper bound. At a feasible returned point, the optimality gap cannot be larger than that difference. The difference also contains any looseness in the bound. The gaps here compare methods with the full class of feasible designs on that realization, regardless of their stop status.

For one hotspot, an independent beam recovery supplies a constructive lower bound with all interference included. For the free surface, we also construct the phase from the channel quadratic form. This proposal has no access to Joint, the other algorithms, or the comparison data. Its difference from the all-phase ceiling includes both possible phase suboptimality and the upper relaxation. Direct and Random use the same fixed channels for both tests.

![Single-hotspot gaps and independent feasible brackets](single.svg)


## What the tests establish

All **245,000** main comparisons passed. The smallest positive difference is $2.316\times10^{-7}$ bit/s/Hz, close to the floating-point guard. The independently implemented MATLAB verifier reconstructed all 105,000 ceilings from their channel and matrix certificates. The largest absolute Python–MATLAB difference is $1.341\times10^{-11}$ bit/s/Hz. Across the 420 retained beam replays the worst total power error is $7.11\times10^{-14}$ W and the worst protected SINR shortfall is $6.44\times10^{-15}$ in linear units. The maximum score discrepancy against the rounded source rows is $4.97\times10^{-10}$ bit/s/Hz.

**Single hotspot.** The largest upper-minus-feasible widths on fixed links are $7.961\times10^{-6}$ bit/s/Hz for Direct and $1.642\times10^{-5}$ for Random. These 20,000 fixed-channel brackets leave little room for changing beam design alone. The free-phase case has a wider range.

| Panel and K | Joint mean | Mean upper bound | Difference | 95th percentile of differences |
|---|---:|---:|---:|---:|
| 8b, 0 dB | 14.6364 | 14.7130 | 0.0767 | 0.1727 |
| 4a, 10 dB | 14.7038 | 14.8929 | 0.1891 | 0.3795 |
| 8b, 18 dB | 13.1638 | 13.5465 | 0.3827 | 0.6901 |
| 4b, 20 dB | 11.9126 | 12.7920 | 0.8794 | 2.8298 |
| 8b, 21 dB | 10.3130 | 12.2279 | 1.9149 | 6.8172 |

The coupled power bound improved on the separate tangent calculation in 3,636 of 10,000 single-hotspot draws. At 21 dB it reduced the mean bound by 0.2660 bit/s/Hz. Even so, the widest free-phase bracket on one draw spans 10.0652 bit/s/Hz. The high-K measurements leave a substantial unresolved gap. The 95th percentiles are computed across draws before any rounding.

**Multiple hotspots.** The mean difference for Joint spans 2.1296–11.6413 bit/s/Hz over 25 settings, with a median of 8.2148. The median reduction from the identity-weighted ceiling is 21.4895 bit/s/Hz across these settings. The relaxed detector still discards some of the effect of interference. In particular, the last new panel 9 input at 24,000 elements per cell has a Joint mean of 33.5265 against a ceiling of 45.1679. This does not settle global optimality.

### Can incomplete stopping explain the rankings?

![Sensitivity to arbitrary feasible replacements on flagged draws](sensitivity.svg)

Across the 35,000 returns per final method, 6,833 Alternating, 64 Joint, 48 Normalized and 3 Trust returns missed their stop checks. Direct and Random met theirs throughout. The sensitivity test lets **every flagged result** move independently between zero and its compatible upper bound, while retaining every successful return.

* Joint remains above Trust and Random remains above Direct at all 35 settings. Trust remains above Random at 34 settings. The reverse ordering survives for the smallest tested aperture, panel 9 with 4,000 elements per cell.
* The ranges for Joint and Alternating overlap at 34 settings. At the other setting, panel 9 with 8,000 elements per cell, even replacing the only flagged Alternating score by its upper bound could raise its mean by at most 0.00963 bit/s/Hz. The Joint interval stays higher.
* This is a sensitivity test on the same channel draws. It allows more freedom than a real continuation algorithm. A question mark only indicates that the bounds cannot settle that ordering. It gives no evidence that an actual continuation reverses it.

## Reading the released data

* [means.csv](means.csv) has one row per input. `factor_dB` is the satellite Rician K factor, `elements` counts elements per cell and `U` counts hotspot terminals. Each named algorithm is its arithmetic mean over all draws. `best_per_draw` takes the largest of Trust, AO20, Alternating, Joint and Normalized on each draw and averages the result. This hindsight benchmark has access to all five scores. `best_gap` is its mean difference from `any_upper`.
* [methods.csv](methods.csv) keeps each policy separate. `cap` is the applicable class, `gap` is the mean paired upper-minus-score difference, `paired_se` uses its sample standard deviation divided by $\sqrt{1000}$ and `fraction` is the ratio of the two means. `minimum`, `median`, `q95` and `maximum` summarize the 1,000 differences. These describe this sample bank. The standard error pertains to the estimated mean difference over random channels, while matrix feasibility is tested separately on every draw.
* To test stop sensitivity, `blocked` and `limited` count disjoint unsuccessful stops. Keep all stopped draws fixed and allow each other draw to range from zero to its compatible ceiling. `min_replaced` and `max_replaced` give the resulting mean interval. `max_flagged_gain` bounds any increase in the mean from revisiting those draws alone. Intervals that overlap leave the ordering unresolved.
* Each `draws-XX.csv` follows source order with zero-based `draw`. Its `METHOD_gap` fields pair the raw score in the matching `case-XX.json` with that row's applicable ceiling. `remaining_W` is the residual transformed budget $B$ after protection prices. This need not equal the radiated power of the hotspot beams. `cone_slack` is the smallest normalized Schur test margin among the protected constraints used in that row.
* With one hotspot, `direct_lower`, `random_lower` and `any_lower` are independently feasible beam scores. `proposed_fixed_width` tests the chosen phase as a fixed channel with full interference. `tangent_upper` and `coupled_upper` are the independent penalty and coupled feedback bounds in sections 5–6 of the [derivation](DERIVATION.md). The tighter one on every draw determines `any_upper`. `coupled_tighter` counts strict wins before averaging. [single.csv](single.csv) describes the three upper-minus-feasible widths, one distribution per case and channel class.
* With several hotspots, `direct_tangent` and `random_tangent` are additive corrections in bit/s/Hz for a trial power allocation in the relaxed log determinant. `identity_upper` uses the shared phase certificate with identity receive weighting. `round` identifies which of the four verified proposals was smallest, with the identity indexed by zero.
* [summary.json](summary.json) collects Python coverage and error extrema. [native.json](native.json) records the independent MATLAB checks. In each row `caps` follows Direct, Random and any phase, `margin` is the minimum rate difference across the seven outputs, `error` is the largest absolute cross-language ceiling difference, `cone` is the smallest protected Schur margin and `diagonal` the smallest eigenvalue found in the diagonal or coupled block checks. The matrix quantities are numerical diagnostics on their respective scales.

## Feasibility and scope

The certificate applies to the declared channel model. It tests necessary conditions for achievable rates. A score below the bound alone cannot prove that the beam used by a solver was feasible. To keep those checks distinct, the replay also

1. Verifies the saved maximum absolute transmit-power error and minimum protected SINR margin for all six final methods at all 35 settings. It keeps limit hits and blocked returns in the rates and reports the original `stops` counts as `stopped` in [methods.csv](methods.csv).
2. Rebuilds the full received-power matrix from the retained beams and angles for draws 0 and 17, including off-diagonal interference and unit noise. This independently checks 420 beam matrices. The other per-draw beam matrices were not retained.
3. Tests all 35,000 intermediate AO20 scores against the any-phase bound. AO20 is the alternating solver's early readout. Its source calls [physical downlink verification](../instant_solver.py) during [generation](../alternating.py). The separate final-state extrema and stored beams are unavailable for that readout, so the corresponding fields are blank in its method rows.

The checks use double precision. To include the physical return tolerances, upper tests use $100+2\times10^{-7}$ W and a linear target of $10^{0.3}-2\times10^{-8}$, then add $2\times10^{-7}$ bit/s/Hz to the evaluated rate. Feasible lower witnesses use strictly less than 100 W with protected SINR above 3 dB. This comparison excludes the statistical-CSI policies, historical configurations and alternative physical stress tests. All means here are finite-sample results.

## Recompute

Run inside this directory with Python 3.10 or later, NumPy and SciPy. Keep the neighboring source files and `transferred` data in place. The fast tests cover synthetic channel inequalities, physical draws, all stored rates and the MATLAB summary. The report and plot commands compare reconstructed content with the distributed artifacts.

```sh
python -B test_ceilings.py
python -B ceiling_report.py
python -B ceiling_plot.py
python -B rebuild_ceilings.py --cases 0 6 11 28
```

For a full certificate replay and a fresh MATLAB exchange use an empty output directory. The exchange files contain numerical witnesses computed from the public inputs and are never needed as a separate download. A full export requires about 65 MB of free space. Existing files are protected against replacement. Select a single-threaded linear algebra configuration for predictable runtime on many small matrices.

```sh
python -B rebuild_ceilings.py --all --export proofs
```

With MATLAB R2022b from the same directory, run

```matlab
result = check_ceilings(0:34, 'proofs');
```

For a smaller check export `--cases 0 11 --export example` and run `check_ceilings([0 11],'example')`. The [MATLAB implementation](check_ceilings.m) reconstructs [channels](../channel_bank.m) from coordinates and MT19937 streams, checks the protected cones as full matrices, verifies the scalar maxima and block certificate, rebuilds the single-hotspot physical downlinks, and compares every score and bound. It takes proposed prices, phases and multipliers from the Python export. It does not rerun the Python search for those proposals.

The report also checks `mt-00.json` through `mt-34.json` in the sibling `physical-native` directory. These runs use a separate MATLAB optimizer on the same channels, giving another 245,000 rate comparisons. Run `python -B ceiling_report.py --native` to print their per-method margins.
