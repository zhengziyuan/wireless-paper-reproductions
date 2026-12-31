# Figure 17 · Communication and sensing at 37 weights

[Full table](weights.csv) · [Derivation](DESIGN.md) · [Checks and aggregate results](summary.json) · [Inputs](inputs.json) · [Four reference curves](../curves/README.md)

在固定基站、关闭反射的条件下，37 档感知权重各用 100 组相同信道。Python 和 MATLAB 各有 3,645 组满足全部停止条件。只比较通过全部停止条件的解，换用同一信道上另一档权重求得的波束，按原权重重新打分，两种语言各有 2,120 组能提高效用。图 17 原图四条曲线都使用反射面，这组直达结果只用作对照。

![Rates, normalized pattern errors, stopping flags and comparison with other returned designs](results.svg)

## What changed along the sweep?

Each solver starts from the same beam for each of 100 channels at every weight. All 100 returns contribute to each mean. The 100 observations at weight 10 in each language also appear in the [30 dBm power series](../fixed/README.md), so the sweep adds 3,600 new designs per language. Rates are in bit/s/Hz. Standard errors in the [CSV](weights.csv) describe variation across channels at a single weight. Comparisons across weights are paired.

| Weight | Rate · Python | Rate · MATLAB | NMSE · Python | NMSE · MATLAB | All stops · Python | All stops · MATLAB |
|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 14.68467 | 14.68467 | 0.98204 | 0.98204 | 98 | 98 |
| 1 | 14.68430 | 14.68430 | 0.98144 | 0.98144 | 98 | 98 |
| 10 | 14.64023 | 14.64023 | 0.97383 | 0.97383 | 97 | 97 |
| 100 | 13.12394 | 13.12394 | 0.92591 | 0.92591 | 100 | 100 |
| 1000 | 10.47880 | 10.47880 | 0.90611 | 0.90611 | 100 | 100 |

| Language | All tests / 3,700 | Outer test / 3,700 | W steps | W blocks | Capped blocks | Including linked slots, all tests / 7,844 |
|---|---:|---:|---:|---:|---:|---:|
| Python | 3,645 | 3,700 | 7,208,394 | 19,305 | 55 | 7,745 |
| MATLAB | 3,645 | 3,700 | 7,208,530 | 19,305 | 55 | 7,745 |

A channel passes when every W block and the final outer iteration meet their respective tests. One block can use all 10,000 steps and miss its test even if the outer iteration later stops normally. The [saved rows](states) keep W, the field measurements, the signed changes and a record of each completed block.

Across all paired solutions the largest absolute differences are 5.99e-2 bit/s/Hz for rate and 9.18e-5 for NMSE. The two implementations agree on every stopping flag. Independent MATLAB differentiation at both sets of beams gives a maximum relative gradient discrepancy of 3.59e-12. All 7,400 scaled finite-difference discrepancies are below 10⁻⁶. The finite-difference probe is a diagnostic and is separate from the solver’s stopping rules.

Ten individual rates differ by more than 10⁻⁶ bit/s/Hz. The largest difference occurs at weight 800 on [channel 35](states/weight-34-00.json). Both solvers take 252, 303 and 1,660 steps in the first three W blocks. In the fourth, the first accepted stopping test occurs at step 877 in Python and step 1,200 in MATLAB. Both pass all original tests, but their final rates are 12.71810 and 12.65817 bit/s/Hz. Matching the stopping flags therefore does not imply the same returned beam.

At each weight we repeated the probe with the largest discrepancy in each language, for 74 comparisons. The worst scaled error in binary64 was 2.41e-7. With [independent decimal arithmetic](direction_check.py), the largest scaled difference from the analytic derivative was 1.10e-12. The 60- and 90-digit central differences used steps of 10⁻¹⁷ and 10⁻²⁶. Their largest scaled gap was 1.47e-30. [Inspect all selected probes](precision.json).

## Did changing the weight yield better feasible solutions?

For each target weight and channel, reevaluate the other 36 beams using the **target** objective. The original result stays in the table. For example, at weight 900 on channel 69, the solution from weight 1,000 gives up about 0.943 bit/s/Hz and reduces NMSE from 0.94381 to 0.90372. This raises the score at weight 900 by 35.14. The first two columns below admit any of the solver's recorded returns. The next two compare only pairs with all stopping flags and keep alternative beams strictly inside the 1 W power limit. We require a utility gain above $10^{-6}$.

| Language | Better solution exists | Weights with higher mean from one alternative / 37 | Stopped pairs with a gain, by target | Distinct channels / 100 |
|---|---:|---:|---:|---:|
| Python | 2,167 | 20 | 2,120 | 93 |
| MATLAB | 2,167 | 20 | 2,120 | 93 |

[The strongest examples](interior.json) give the alternative weight and the rate and NMSE achieved after the power check. [Details of the test](DESIGN.md) explain when a stopped run can admit another solution with a higher score. The test compares a finite set of actual beams.

## Which original points can be tested?

The fixed BS with its reflected path removed supplies a control. The four traces in the [v2 source readings](../curves/readings.json) all include a reflecting surface. None directly represents that control. For the two traces with a fixed BS, 56 of 100 channels have both reflected paths blocked at initialization. By the [zero-gradient argument](../gates/README.md), each of those 56 follows the computed trajectory under either RIS setting. This gives 4,144 additional scheme and channel combinations across weights, for 7,844 of 22,200 including the direct baseline. The remaining 14,356 have no result here.

The fixed BS has 29 visible markers with the rotating surface and 37 with the fixed surface. The following exclusions test every marker against every weight using the rate and error bounds from known channels. The last two columns drop all transfers whose stopping records are incomplete.

| Language | Fixed BS, surface motion | Excluded markers | Excluded weights | Excluded markers, full stops only | Excluded weights, full stops only |
|---|---|---:|---:|---:|---:|
| Python | Rotating | 15 | 32 | 15 | 32 |
| Python | Fixed | 36 | 36 | 36 | 36 |
| MATLAB | Rotating | 15 | 32 | 15 | 32 |
| MATLAB | Fixed | 36 | 36 | 36 | 36 |

A surviving marker only passes necessary bounds for at least one weight. Missing markers, an unknown ordering and unreported channel samples prevent a full reference comparison. The separate [comparison of all four traces](../curves/README.md) uses only source readings.

## Running the checks

Use the [replay environment](../../../../requirements.txt) in this directory. The first script checks all saved results offline. The second regenerates the full input bank from the top-level research code. The final two commands use new filenames. They run a complete single-channel optimization and prepare a separate test of both languages' gradients.

```sh
python -B test_weights.py
python -B rebuild_bank.py
python -B weighted.py 0 --channel 0 --exchange example.mat
python -B weighted.py 0 --controls controls.mat
```

In MATLAB, from this directory, use

```matlab
addpath('../fixed')
u = load('example.mat');
result = no_reflector(u.items{1}, 0.1);
v = load('controls.mat');
checks = direct_witness(v.items);
```

The zero-based weight index is in the first column of [weights.csv](weights.csv). Pass the weight value itself to MATLAB. Each control file contains four weights in sequence excluding index 18, which belongs to the [earlier power controls](../fixed/README.md). Within each weight, rows are ordered by channel 0–99. The original shared power index is 700 plus the channel number. The controls can be compared with the [first native report](witness-0.json) in this example.


For a MATLAB-only replay, run `check_direct` in this folder. The [eleven shared input banks](paths) suffice for all 5,600 distinct direct settings per language, including the first 2,000 and the 3,600 additional weights and channels. The script forms the direct and sensing responses, reevaluates each complex beam, checks each available block record and aggregates all means. Earlier endpoints whose individual block histories were unavailable keep the recorded stopping flags. Python independently regenerates the banks in [physical_inputs.py](physical_inputs.py).
