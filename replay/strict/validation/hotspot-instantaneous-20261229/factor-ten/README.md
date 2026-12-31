# Hotspot satellite · Six users at 10 and 20 dB

[Paired comparison](summary.json) · [Python endpoints at 10 dB](py.csv) · [MATLAB endpoints](mt.csv) · [20 dB results](../README.md) · [Chapter readings](../user-readings.json) · [Signal and solver checks](../../hotspot-fig9-20261229/aperture/SOLVERS.md)

卫星 Rician 因子取 10 dB 时，双语言各返回 1,000 组，Python 有 988 组、MATLAB 有 979 组满足全部停止条件。图 4a 六用户点的五个读数，两种语言都未落入容差。图 7 的文件名与子图说明互相矛盾，两套对应关系都列入比较。用同一方法的用户均值乘以六，对照图 4 的总速率，按文件名标注有六项相符，按图注则为零项。每个信道的六名用户共享随机输入，计算置信界时按信道计数。

![Six-user distributions by Rician factor, language and method](comparison.svg)

## Figure 4a at six hotspot users

Each of the 1,000 draws serves six hotspot users and ten protected users. The latter have +3 dB SINR targets. We keep 16 feeds, a 100 W budget, a 0 dB ground link and 25 subsurfaces of 28,000 elements each. The satellite Rician factor is 10 dB. We independently solve the direct, random-phase, alternating and two-stage designs. The AO20 and AO100 columns use prefixes of the alternating method. If it stops earlier we hold the final solution. All returned endpoints count, including any failed stopping test. Rates are in bit/s/Hz.

| Figure 4a | Chapter | Python | MATLAB | Python change | MATLAB change |
|---|---:|---:|---:|---:|---:|
| NoRIS | 19.46552 | 5.31532 | 5.31662 | +0.03113 | +0.03349 |
| RandRIS | 22.87931 | 8.30220 | 8.26863 | +0.48644 | +0.46205 |
| AO20 | 28.25862 | 13.38801 | 13.37334 | +2.51390 | +2.56916 |
| TwoStage | 28.15517 | 12.29873 | 12.29083 | +2.08251 | +2.07338 |
| AO100 | 30.22414 | 14.20721 | 14.24714 | +3.20124 | +3.24080 |
| AO | Unmarked | 14.23488 | 14.27789 | +3.22891 | +3.27155 |

The last two columns show the difference between 10 and 20 dB in that order. Within each language the channels use the same underlying random inputs and each accepted pre- and post-draw generator state is checked. This pairing permits a standard error calculated from 1,000 differences. Each language uses its own stream. The [saved comparisons](summary.json) report `paired_se` separately from `standard_error` for the 10 dB sample means. The [PCG64 physical limits](../axes/limits-6-10.json) also apply to every individual 10 dB result in the Python bank.

We keep the original 200-step limits for alternating optimization and the fixed-phase quadratic transform. The reported convergence threshold is a signed relative improvement below $10^{-4}$. Riemannian gradient descent has 5,000 steps and a norm threshold of $10^{-6}$. Each randomization round draws 1,000 complex proposals. The new 10 dB data use the [numerical beam and lift certificates](../../hotspot-fig9-20261229/aperture/SOLVERS.md). See `misses` for each failed stop, `failed` for their union and `checks` for the largest measured residuals and gaps.

## Which label agrees with the sum rates?

**The numbers support the file labels.** This check uses only readings, before any simulation. If two panels report the same sample and method, six times the pooled user mean equals the mean sum rate. We match the No RIS, random RIS and two-stage methods. We set aside the AO curve because Figure 4 uses 20 and 100 steps and Figure 7 has a single AO series.

| Source | No RIS | Random RIS | Two-stage |
|---|---:|---:|---:|
| Figure 4b, 20 dB, six users | 8.8485 | 10.6970 | 17.2424 |
| Figure 7a, six times the legend | 8.8200 | 10.6800 | 17.2800 |
| Figure 4a, 10 dB, six users | 19.4655 | 22.8793 | 28.1552 |
| Figure 7b, six times the legend | 19.4400 | 22.9200 | 28.1400 |

After including the Figure 4 reading allowances and $6\times0.005$ for rounding each legend mean, all six intervals overlap with the filename assignment and none do with the subcaptions. As a sensitivity check the AO means are also compatible with the 100-step marks in Figure 4 under the file assignment. The 20-step marks are disjoint. These comparisons do not establish that the original samples were identical or determine the actual stopping rule.

There is a second discrepancy. The six two-stage bars in Figure 6 add to 18.22246 bit/s/Hz. The four-pixel allowance on each bar gives a combined uncertainty of 0.28510. The Figure 4b reading is 17.24242 with an allowance of 0.12122, leaving a separation of 0.57373 after both allowances. The Figure 6 legend implies 18.18. It is consistent with those bars and differs from Figure 4b by 0.78636 after allowances. The other four bar sums overlap their corresponding Figure 4b intervals.

[Python interval comparisons](labels.json) and the [MATLAB calculation](native-source.json) cover 35 tests. MATLAB divides the sum rates by six and uses interval endpoints. It also checks the tail decisions for 96 quantiles from their below- and through-interval counts. The largest difference in reconstructed separations is below $3.56\times10^{-15}$. The axes, method names and graphical tolerances come from the [chapter readings](../reference.json).

## Figure 7 and the panel labels

The filenames assign 20 dB to 7a and 10 dB to 7b. The subcaptions give the opposite assignment. We compare both possibilities. For each method the empirical distribution pools six rates per draw, with the 10th, 50th and 90th percentiles defined by the smallest value at or above the required cumulative fraction. Four methods give 12 comparisons in each row. The horizontal reading allowance is six pixels, or 0.13229 bit/s/Hz rounded up. A separate test compares the four legend means within 0.005 bit/s/Hz.

| Panel | Label | Factor | Language | Overlap / 12 | Legend means / 4 | Excluded / 12 | After caps / 12 |
|---|---|---:|---|---:|---:|---:|---:|
| 7a | caption | 10 dB | Python | 6 | 0 | 5 | 5 |
| 7a | caption | 10 dB | MATLAB | 5 | 0 | 5 | 5 |
| 7a | file | 20 dB | Python | 5 | 0 | 7 | 5 |
| 7a | file | 20 dB | MATLAB | 5 | 0 | 7 | 5 |
| 7b | file | 10 dB | Python | 2 | 0 | 9 | 8 |
| 7b | file | 10 dB | MATLAB | 2 | 0 | 9 | 8 |
| 7b | caption | 20 dB | Python | 2 | 0 | 8 | 6 |
| 7b | caption | 20 dB | MATLAB | 2 | 0 | 8 | 6 |

“Overlap” counts observed quantiles in the reading intervals. “Excluded” counts population quantiles that fall outside under the sampling assumptions below. “After caps” counts those exclusions still supported if all six rates on every failed channel can change arbitrarily. A missing exclusion leaves the comparison undecided. A smaller count of differences cannot identify the intended labels.

### Sampling uncertainty with six users on a channel

Let $[a,b]$ be a fixed reading interval for probability $p$. For each channel take the fraction of its six rates strictly below $a$, and separately the fraction at or below $b$. Each fraction lies in $[0,1]$. The six users may depend on each other. We assume 1,000 independent channel draws for each bank under the reconstructed model and the specified numerical procedures. The target is the average distribution over those draw procedures, including the historical solver choices at 20 dB.

For any $X\in[0,1]$, the second derivative of $\log E\exp(tX)$ is a variance under exponential reweighting. It is at most $1/4$ since $E(X-\frac12)^2\le1/4$ under any such weighting. Integrating twice gives $\log E\exp(t(X-E X))\le t^2/8$. Independence and the exponential Markov bound with $t=4r$ give a one-sided tail at most $\exp(-2nr^2)$ for a sample mean. Apply this to each fraction in the required direction and sum the probabilities over both panels, both factors, both languages, all four methods, three probabilities and two tails. Thus $r=\sqrt{\ln(192/0.05)/(2\,000)}$ covers every tested tail jointly with probability at least 95%. The tests need no independence between methods, factors or panels.

The reported exclusion is below the interval if the observed fraction strictly below $a$ minus $r$ exceeds $p$. It is above the interval if the observed fraction through $b$ plus $r$ falls short of $p$. These rules include ties and zero rates. As a sensitivity check, widen both sides by the number of failed channels divided by 1,000. This handles any replacement of the failed observations in the empirical comparison. The bound does not include uncertainty in the authors' channel model, the label assignment or unreported simulation inputs.

## Same-input numerical checks

Each [native draw](mt.csv) supplies two minimum-power initialization problems and three distinct first beam updates for [independent Python checks](first_beams.py). The first AO and random-phase beam updates use identical matrices. The two-stage method uses the phase after gradient descent, and the direct channel uses its own initializer. The replay starts each update at the saved MATLAB beam. It does not feed the Python solution back to MATLAB.

Across 2,000 initializations the maximum absolute entry difference is below $1.80\times10^{-13}$ and the power difference is below $2.85\times10^{-14}$ W. Across 3,000 distinct updates the largest surrogate and true rate differences are below $5.27\times10^{-13}$ and $2.58\times10^{-12}$ bit/s/Hz respectively. No first native update required a second initialization. Later iterations rejected 39 warm starts in AO, 5 in two-stage, none in the direct method and 2 with a random RIS. These retries use the same acceptance conditions. At the level of complete runs, two MATLAB AO runs reached the 200-step limit on draws 57 and 734. The other 19 MATLAB failures and all 12 Python failures were phase runs at the 5,000-step cap.

The [control summary](controls.json) comes from ten ordered pages named `controls-`. A row contains the draw index, trajectory digest, two initialization records, three update records and the four warm retry counts in AO, two-stage, no RIS, random RIS order. Each initialization gives the maximum entry difference, power difference, Python gap and Python feasibility residual. Each update pairs MATLAB and Python for the surrogate value, true rate, gap and feasibility residual, followed by the native retry indicator and Python rejections. [One input](example.json) is included to rerun the checks in full.

## Replay

With the [replay dependencies](../../../../README.md), run these commands here.

```sh
python -B test_ten.py
python -B effect.py
python -B first_beams.py
python -B label_check.py
python -B contrast.py
```

From a complete checkout with the original hotspot propagation model, a single channel can also be regenerated in each language.

```sh
python -B run_ten.py 4
```

```matlab
check_readings()
[out, q] = replay_ten(4);
disp(out.difference)
```

Choose a zero-based index from 0 to 999. A different numerical library can change the optimization path. Files named `py-` and `mt-` contain groups of 50 verified endpoints. They use the [same expansion rule](../../hotspot-fig9-20261229/aperture/results.py) as the aperture sweep, with a separately solved direct beam for this setting. All four end states retain their channel power, sum rate and SINRs. The two alternating prefixes can point to their earlier stopped endpoint.
