# Cooperative multi-satellite and multi-RIS beamforming

[IEEE JSAC, 43(1), pp. 279–296](https://doi.org/10.1109/JSAC.2024.3460068) · [Plot data](comparison.csv) · [Maximum and average gaps](summary.json) · [Native calculation](matlab-check.json)

**数值结论**　期刊图 2–12 共 1,128 个读数。两种语言的每一个曲线值都从逐用户 SINR 重新计算。用户已确认图 4、5 使用六个用户。其余图按表 I 的两个用户保留，图 11、12 另做六用户的条件比较。原图仍有未解释的差异。图 13 的 36 个时间读数来自原图，未重演作者机器的运行时间。

![Eight methods at zero dB satellite factor](figure-05.svg)

## What the numbers mean

The **2,256** simulation ordinates come from retained Python and native MATLAB runs. Every row can be recomputed offline from [per-user values](per-user.json). Figures 2–11 take the minimum of the linear user SINRs. Figure 12 adds `log2(1 + SINR)` over the actual users and checks the state against Figure 11. This release recalculates these observables and tests the reference pairing. No optimizer was rerun for this comparison.

The last three columns give maximum absolute gaps. Units are linear SINR except for the last row, in bit/s/Hz. Figures link to separate panels for each method. Different panels use different vertical scales.

| Fig. | Sweep and satellite factor | U | Points per lane | Python vs journal | MATLAB vs journal | Between runs |
|---|---|---:|---:|---:|---:|---:|
| [2](figure-02.svg) | Power, 20 dB | 2 | 88 | 39.070 | 39.070 | 0.042796 |
| [3](figure-03.svg) | Power, 0 dB | 2 | 104 | 6.9823 | 6.9823 | 0.11990 |
| [4](figure-04.svg) | Threshold, 20 dB | 6 | 96 | 0.32258 | 0.32258 | 0.00031536 |
| [5](figure-05.svg) | Threshold, 0 dB | 6 | 96 | 0.47367 | 0.47367 | 0.000033908 |
| [6](figure-06.svg) | Subsurfaces, 20 dB | 2 | 72 | 70.620 | 70.620 | 0.13489 |
| [7](figure-07.svg) | Subsurfaces, 0 dB | 2 | 72 | 23.735 | 23.735 | 0.028472 |
| [8](figure-08.svg) | Ground factor, 0 dB | 2 | 120 | 13.971 | 13.971 | 0.12098 |
| [9](figure-09.svg) | Ground factor, 10 dB | 2 | 120 | 27.221 | 27.221 | 0.20604 |
| [10](figure-10.svg) | Ground factor, 20 dB | 2 | 120 | 30.580 | 30.580 | 0.22154 |
| [11](figure-11.svg) | Architecture, minimum | 2 | 144 | 39.664 | 39.664 | 5.0420 |
| [12](figure-12.svg) | Architecture, sum rate | 2 | 96 | 15.337 | 15.337 | 1.8831 |

### Which runs are used

- **Figures 2 and 3** use 24 corrected power settings, with both ground and satellite Rician factors 20 dB in Figure 2 and 0 dB in Figure 3. The older 10 dB ground sweep is excluded.
- **Figures 4 and 5** use U = 6, J = 3, K = 1, N = 16, M = 25 and 50 W. Ground and GEO factors are 10 and 30 dB. Python and MATLAB share 24 configuration digests. The stored noise is −94.8829479 dBm, while Table I lists −94 dBm. No rescaling has been applied. Each language falls within one full historical EPS coordinate step at **17 of 192** points. The step measures graphic precision only. Against the final article the largest gap in either language is about **0.474**, at 0 dB and 0.12, MR-TTS-TS. The largest inter-language gap is 0.0003154.
- **Figures 6–12** use the relevant part of the 183-configuration U = 2 bank. Its two TS methods use the corrected Algorithm 3 update. The six remaining methods retain their original values. At 0 dB and 0.12, multi-satellite MR-TTS-TS has minimum SINR 9.5187 in Python and 4.4767 in MATLAB. This large difference carries through to the sum rate. Independently optimized designs need not reach the same local solution.
- **Figure 13** supplies [historical bar heights](historical-timing.csv) at satellite and ground factors 10 and 9 dB. The reported setup used MATLAB R2021a on an i7-10700K with 32 GB RAM. Replaying these values checks the chart transcription only.

## A constraint across Figures 11 and 12

For one design with minimum SINR `g` and U users, `R_sum ≥ U log₂(1 + g)`. Equality requires equal user SINRs. Pairing the **96** plotted minimum and sum-rate values by method, threshold and architecture gives a striking numerical pattern. The ratio `R_sum / log₂(1 + g)` ranges from 5.99938 to 6.00470. The largest absolute difference from `6 log₂(1 + g)` is 0.001098 bit/s/Hz or less. [Inspect every pair](joint-diagnostic.csv).

The pattern supports testing a six-user or six-times-minimum interpretation. It cannot identify U on its own. A smaller population with unequal rates could also satisfy the inequality. **No U = 2 record was replaced.**

For the 48 multi-satellite entries with matching factors and threshold ordinals, [an additional calculation](conditional-msc.csv) uses the already solved six-user vectors from Figures 4 and 5. It sums all six logarithms. The other 48 points use a different architecture and are excluded. Mean absolute gaps on that subset are shown below.

| Implementation | Fig. 11, U = 2 | Fig. 11, U = 6 | Fig. 12, U = 2 | Fig. 12, U = 6 |
|---|---:|---:|---:|---:|
| Python | 9.42290 | 0.09648 | 7.63248 | 0.17133 |
| MATLAB | 9.31789 | 0.09649 | 7.67173 | 0.17134 |

The published multi-satellite readings themselves differ by as much as 0.02998 between Figures 4/5 and 11. [Further cross-sections](cross-sections.csv) use 0.06, 25 subsurfaces and the three no-RIS baselines. The 12 non-TS readings at M = 25 agree within 0.000091, while the four TS readings differ by up to 0.09496. These comparisons test consistency of the graphics, with no search for a better abscissa.

## Physical checks and limits

[Exact scalar checks](identities.py) use integer complex pairs and rational weights. The quadrature matches every mixed moment through degree two in the variable and its conjugate, sufficient here. It exhibits four discrepancies between the paper's own channel definitions and the printed formulas.

| Equation | Check | From the signal model | Printed limit |
|---|---|---:|---:|
| 11c | Unit direct and cascaded amplitudes with phases +1 and −1, variance 4 | 8, 4 | 6, 6 |
| 12 | Scalar direct amplitude 2 and scatter amplitude 3 | 13 | 5 |
| 30d | Unit mean, unit complex variance, power weight 3/4 | 3/4 | 3/2 |
| 45c | Direct-only fourth moment with unit mean and complex variance | 7 | 5 |

The coherent sum in 11c changes with relative phase. In 12 both amplitude factors must be squared. In 30d the transmitter power uses the norm squared of the mean channel. In 45c the coefficient of variance times squared mean norm is `2(N+1)` in the direct-only case. These checks establish counterexamples under the stated model. They do not identify which implementation generated the original curves.

The historical 1,000 samples test channel moments. They are insufficient to establish how many independently optimized designs were averaged by the authors. Private beamformer caches, initial phases, averaging population and the W versus normalized-INR mapping remain unresolved. No physical-unit conversion was inferred from agreement.

## Reproduce the comparison

From this directory with Python 3.12, the first four checks use the standard library. The last command creates a new directory.

```sh
python -B identities.py
python -B compare.py
python -B links.py
python -B test_cooperative.py
python -B figures.py new-charts
```

In MATLAB, run `check_cooperative` here. R2022b independently recalculated all 2,256 ordinates, 192 conditional scalars, the 96 reference ratios and 36 bar readings. The largest arithmetic discrepancy against the table was 3.56 × 10⁻¹⁵ or less.

To check [the archive](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation) independently, run `python -B from_archive.py PATH_TO_ARCHIVE_CHECKOUT` at that revision. The 11 necessary files and their SHA-256 digests are listed in `per-user.json`. The [original simulation implementation](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/cooperative-satcom) is versioned separately.

Optional source verification uses `python -B read_vector.py PATH_TO_LOCAL_ARTICLE.pdf` with pypdf 6.21.4. The reader checks all 12 Form digests and rejects changed streams. It uses a vertex where present and a linear segment otherwise. It was checked against the matching edition. The public [measurements](journal.json) contain numbers and source identifiers only. The paper and graphical objects are excluded.
