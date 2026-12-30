# Hotspot Figure 9 · Seven aperture sizes

[Summary](summary.json) · [Beam and phase checks](SOLVERS.md) · [Physical upper bounds](../../hotspot-instantaneous-20261229/BOUNDS.md) · [Independent Twister bounds](native-ceilings.json) · [Common point in Figure 8a](shared12.json) · [Earlier returns and interruptions](../README.md)

**图 9 使用瞬时信道。** 每个子阵从 4,000 到 28,000 个单元，每档 1,000 次。6 名热点用户和 10 名受保护用户合用 16 个馈源。卫星和地面 Rician 因子分别为 12 dB、0 dB，受保护用户的 SINR 门槛是 +3 dB。图 10 的统计信道模型、用户数和起点预算另列。

![Rates and disagreement with the chapter across seven panel sizes](comparison.svg)

**Python and MATLAB each returned 7,000 endpoints.** All stopping tests passed on 6,973 Python draws and 6,967 MATLAB draws. The other 27 and 33 reached the 5,000-iteration phase limit. We kept those results in every mean. In each implementation all 35 chapter readings lie above the bounds for that implementation’s reconstructed channels, even after allowing for reading uncertainty. The [paired comparison](paired.json) also shows a stable ordering. At every aperture AO100 has a higher mean than the two-stage method, even when we allow the latter any physically feasible output on each affected draw.

| Elements | Python full stops | MATLAB full stops | Python AO100 | MATLAB AO100 | Chapter AO100 | Python two-stage | MATLAB two-stage | Chapter two-stage |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4,000 | 1000 | 1000 | 6.79666 | 6.81586 | 21.48052 | 6.45079 | 6.45618 | 19.27273 |
| 8,000 | 1000 | 1000 | 8.40120 | 8.42600 | 23.22078 | 7.69926 | 7.71973 | 19.61039 |
| 12,000 | 999 | 1000 | 9.58561 | 9.61270 | 24.90909 | 8.63068 | 8.63117 | 20.36364 |
| 16,000 | 999 | 997 | 10.61605 | 10.64722 | 26.23377 | 9.46704 | 9.44817 | 22.75325 |
| 20,000 | 997 | 996 | 11.56587 | 11.59131 | 27.48052 | 10.22965 | 10.22558 | 25.32468 |
| 24,000 | 990 | 992 | 12.46014 | 12.48837 | 28.49351 | 10.95049 | 10.93811 | 26.59740 |
| 28,000 | 988 | 982 | 13.28495 | 13.30218 | 29.32468 | 11.60813 | 11.59256 | 27.40260 |

Rates are in bit/s/Hz. The largest absolute cross-stream difference over all 42 means is 1.705 independent standard errors. The [numerical table](summary.json) gives each mean, its own standard error, the paired change relative to 4,000 elements and its sampling error. Comparisons of the no-RIS mean repeat the same observation at each size.

## Experiments and pairing

The satellite power budget is 100 W. We use 25 subsurfaces. As in the earlier bank, the subsurface centers stay at the locations implied by the 200 × 140 reference aperture. The reported sizes do not specify a new shape for every point. We scale the amplitude on each RIS hop by the square root of the area ratio. Thus the reflected channel scales by the element count divided by 28,000. This assumption leaves the direct channel and ground propagation phases unchanged. Within that stream, user positions, channel draws, initial phases, and the 200 sets of 1,000 complex Gaussian rounding proposals repeat in the same order at every setting. A stopped run ignores later proposals. The no-RIS subproblem has no aperture dependence. The comparison verifies that its complete returned rate and SINRs are unchanged across the seven settings.

PCG64 and MATLAB Twister are **independent** random streams. The observed difference of sample means is assessed using the square root of the sum of their squared standard errors. This is a descriptive comparison. Matching sample indices across languages does not pair the random vectors. Within each language the `change` fields and their standard errors use paired differences from 4,000 elements.

For Twister draw 137 at 20,000 elements the first beam solve after two-stage phase selection stalled. The [failed numerical iterate](restart.json) and the [independent check of the new initialization](SOLVERS.md#a-failed-cold-start-at-20000-elements) document the recovery. The continuation used the same draw and unchanged acceptance tests.

The five chapter curves are no RIS with direct beam optimization, random RIS, AO through 20 steps, the two-stage design and AO through 100 steps. We also preserve the actual AO endpoint, with a 200-step budget. After an early exit the last accepted design is used for the later prefixes. The output columns always follow the order printed in the CSV header.

## What counts as a return

The 4,000-element Python setting contains 996 earlier returns and [four separate continuations](../completed.json). The failed records at indices 356, 398, 403 and 824 remain in the earlier bank. Two historical step-20 records preserve rate sums, solver checks and residuals without individual user SINRs. The audit uses only the available fields for these entries. At 8,000 elements the first 279 Python samples already existed. The new Python solves begin at index 279. MATLAB solves every setting independently.

The diagnostic means include all returned endpoints, including those that reached an iteration limit. The signed relative sum-rate test for AO and QT is less than $10^{-4}$ with a 200-step limit. Riemannian gradient descent uses the $10^{-6}$ norm criterion and the original limit of 5,000 iterations. A step-20 or step-100 readout alone does not certify convergence. The exact index lists by reason are in `series[].caps`. Agreement with a chart means that the absolute error lies within the allowance of the measured coordinate. Sampling uncertainty is reported separately.

The specialized [beam update](beam_equations.py) keeps the log transformed objective and the original constraints. Each accepted solution has a separate numerical bound. The phase solver checks the semidefinite relaxation before rounding. The two-stage RGD ascent uses the original Armijo decisions. [SOLVERS.md](SOLVERS.md) derives the checks and compares them with retained conic-solver runs. The tests establish subproblem accuracy under the stated tolerances. The overall alternating method can converge locally.

## What changes when the phase method changes

The following differences compare AO through 100 iterations with the two-stage design **on the same draw**. A win means AO100 is higher by more than $10^{-8}$ bit/s/Hz. Each mean uses the original 1,000 returned designs. For the interval we allow the rate of any method that failed its own stop to change to any value from zero through its channel-specific physical ceiling plus $10^{-8}$. The two-stage method requires both beam and phase convergence. Fixed iteration prefixes retain their original definition even when the later AO solve hits a limit.

| Elements | Python mean gap | Wins | Interval after replacements | MATLAB mean gap | Wins | Interval after replacements |
|---:|---:|---:|---:|---:|---:|---:|
| 4,000 | 0.3459 | 797 | [0.3458, 0.3459] | 0.3597 | 788 | [0.3596, 0.3597] |
| 8,000 | 0.7019 | 943 | [0.7019, 0.7020] | 0.7063 | 932 | [0.7062, 0.7063] |
| 12,000 | 0.9549 | 961 | [0.9475, 0.9639] | 0.9815 | 965 | [0.9815, 0.9816] |
| 16,000 | 1.1490 | 976 | [1.1419, 1.1585] | 1.1990 | 982 | [1.1774, 1.2285] |
| 20,000 | 1.3362 | 987 | [1.3096, 1.3651] | 1.3657 | 985 | [1.3322, 1.4056] |
| 24,000 | 1.5096 | 986 | [1.4115, 1.6156] | 1.5503 | 987 | [1.4792, 1.6373] |
| 28,000 | 1.6768 | 989 | [1.5542, 1.8155] | 1.7096 | 985 | [1.5395, 1.9204] |

These are sensitivity intervals, rounded outward. They hold the other rates fixed and do not estimate sampling uncertainty. The [full paired comparisons](paired.json) include the paired standard errors, within-aperture method contrasts and adjacent aperture changes, including decreases on individual draws. The comparison counts use unrounded values. Rebuild them with `python -B paired.py`.

## The common setting in Figures 8a and 9

The six-user Rician sweep at 12 dB and the last aperture setting have the same model, budgets and random streams in this reconstruction. We use the 28,000-element results once for each comparison. Sums are in bit/s/Hz.

| Curve | Figure 8a | Figure 9 | Gap after allowances | Python | MATLAB |
|---|---:|---:|---:|---:|---:|
| NoRIS | 18.89231 | 19.35065 | -0.03237 | 4.85018 | 4.85581 |
| RandRIS | 21.98681 | 22.59740 | 0.11988 | 7.62629 | 7.60643 |
| AO20 | 26.82198 | 27.58442 | 0.27173 | 12.51077 | 12.48224 |
| TwoStage | 27.69231 | 27.40260 | -0.20100 | 11.60813 | 11.59256 |
| AO100 | 28.65934 | 29.32468 | 0.17463 | 13.28495 | 13.30218 |

The gap is the absolute reading difference minus both graphical allowances. A positive value means the intervals do not overlap. Matches to Figure 8a at 12 dB are 0/5 for Python and 0/5 for MATLAB.

Intervals for the two graph readings are disjoint for three of the five curves. The original channel samples, rounding proposals and handling of capped runs in the chapter are unavailable. The comparison cannot identify which source of variation accounts for these differences.

## Independent physical bounds

The [Python-stream tables](../../hotspot-instantaneous-20261229/bounds.json) and [MATLAB-stream tables](native-ceilings.json) use the same bound derivation on their own channels. First reserve the protected users' SINR through nonnegative dual prices and check positivity of every dual matrix. At a fixed surface use a supporting plane of the log determinant. For free phases the upper bound covers every admissible phase choice. We compare the six actual rates to the corresponding bounds before averaging. A mismatch with a graphical reading therefore cannot be eliminated merely by finding a better stationary point on these exact inputs when the reading already exceeds the bound.

The `limits-` pages refer to the Twister bank. Each row starts with the draw index and the shared-input digest. It then gives the no-RIS upper bound followed by the random and free-phase bounds in increasing aperture order. The numerical margins and the smallest eigenvalue are recorded separately.

## Replay from this directory

With the [replay dependencies](../../../../README.md) installed, verify the metrics, both streams' decisions and the common point offline.

```sh
python -B test_aperture.py
python -B check_restart.py
python -B paired.py
python -B results.py
python -B twister_limits.py
python -B junction.py
```

For a fresh full-budget solve, use a checkout with the original chapter model under `strict/hotspot-satcom`. One independent example per language follows.

```sh
python -B run_sample.py 8000 279
```

```matlab
[out, q] = replay_aperture(8000, 4);
disp(out.difference)
```

The Python example supports 8,000–28,000 elements. The first Python setting has its own [recovery check](../README.md). MATLAB supports all seven settings. Set the second argument from 0 to 999. Each replay uses the appropriate stream and compares the new solution with the saved endpoint. A new math library may change an accepted step or the selected randomized phase.

The [Python checks](quality.py) consume retained solution records and independent field formulas. For newly computed endpoints the JSON rows carry index, status flags, observations, solver checks, termination records, validation diagnostics and a digest of the archived solution. A null AO prefix is a lossless back-reference to an earlier accepted stop. `results.py` verifies this convention before expanding the rows. The public archive omits full intermediate solver files and proprietary dependencies.
