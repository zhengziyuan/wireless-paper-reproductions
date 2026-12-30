# MIS sensing · A check against the first preprint

[Source, arXiv v1](https://arxiv.org/pdf/2509.15627v1#page=10) · [Numerical readings](v1.json) · [212 comparisons](comparisons.csv) · [All checks](check.json) · [Revised settings](../README.md)

**Two plotted values need a different explanation even if the noise power changes.** In Figures 8 and 9 of the preprint, the first and second layers can have the same size. There is then a single spatial configuration for four targets. Under the simultaneous-echo model of Equation (9) the weakest target can reach at most −4.7712 dB even with no noise. The two plotted values are −1.2921 and −1.7571 dB. This observation concerns the preprint with its stated default target count and shared pattern.

![Printed sensing ratios, bounds derived from printed gains and separate recomputed designs](readings.svg)

All other bounds in this chart use one pulse repetition interval (PRI), the reference factor −73.88 dB per watt and the stated transmit powers. The green markers also use information printed in each beam panel. The dark points are different designs with their own normalized gains. They have their own bounds.

[A sharper bound using common positions](../pairs/README.md) adds five discrepancies to the 140 identified below. It uses the same single-PRI reference.

## A version-specific comparison

The [first public version](https://arxiv.org/abs/2509.15627v1) has eleven figures. The revised catalogue has sixteen. The numbers below come from v1. A matching input is useful for testing the code. It does not transfer a reading from one version to another.

| v1 | Sweep variable | Method | Readings | Same input in revised catalogue | Above conditional bound |
|---|---|---|---:|---:|---:|
| 4 | Power | RALM | 24 | 24 in Figure 7 | 24 |
| 5 | Power | Closed | 64 | 24 in Figure 8 | 32 |
| 6 | Layer size, fixed shift count per curve | RALM | 20 | 20 in Figure 9 | 20 |
| 7 | Layer size, fixed shift count per curve | Closed | 20 | 20 in Figure 10 | 12 |
| 8 | Larger second layers | RALM | 18 | 18 in Figure 11 | 18 |
| 9 | Smaller second layers | RALM | 18 | 18 in Figure 12 | 18 |
| 10 | Number of elevation directions | RALM | 24 | 6 in Figure 13 | 15 |
| 11 | Number of elevation directions | Closed | 24 | 6 in Figure 14 | 1 |
| **Total** | | | **212** | **136** | **140** |

- These 212 rows use 126 distinct inputs. The three extra RALM curves in Figures 5, 7 and 11 repeat the pointwise minima of the companion plots. All 17 repeated coordinates agree within 0.000192 dB. These bring the number of curve readings to 229.
- Figures 10 and 11 in v1 fix the azimuth count at two or three and vary the elevation count from two to seven. The revised input inventory varies azimuth instead. The code compares both counts explicitly, along with aperture dimensions and power. Six inputs per panel overlap. Figure 9 of v1 has an RALM caption, even though the revised inventory also evaluates closed forms at those inputs.
- The two implementations reuse 50 earlier closed evaluations and add [58 settings](additional.json), including 40 intermediate powers from Figure 5 and 18 elevation grids from Figure 11. The [independent MATLAB field sums](native.json) and the Python separable calculation differ by less than $1.89\times10^{-13}$ after scaling by one plus the absolute MATLAB value. All 108 closed comparisons miss the source coordinate by more than 0.001 dB. The largest discrepancies in Figures 5, 7 and 11 are 19.523, 19.138 and 31.157 dB.
- The conditional bounds cover all 104 RALM readings too. They require no fitted parameters or optimizer outputs. Only the selected Figure 3 designs are used for optimized-beam comparisons here. [Their original stopping failures](../../mis-sensing-fig3-20261229/README.md) still apply.
## Why the SINR limits follow

Write $M$ for the number of first-layer elements, $U$ for the available shifts and $K$ for the target count. With unit-modulus illumination, the coherent field magnitude is at most $M$. The reciprocal round trip contributes four field factors to the echo power. With $P$ in watts, $L=1$ and reference ratio $\rho=10^{-73.88/10}$, each signal divided by noise is at most $T=P\rho M^4$.

For a hard assignment, at least $r=\lceil K/U\rceil$ targets share one shift. This also applies to a row-stochastic schedule when one selects the largest SINR available in each row, since each weighted row average is bounded by its largest entry. In such a group the weakest echo $s$ has at least $r-1$ interferers of strength at least $s$. Therefore

$$
\min_k\mathrm{SINR}_k \le \frac{s}{1+(r-1)s} \le \frac{T}{1+(r-1)T}.
$$

For $U=1$ and $K=4$ this is below $1/3$ at positive noise. The two equal-size points exceed the noise-free ceiling by 3.4791 and 3.0141 dB. This is a physical test of the one available pattern. The chirp formula is independently singular there. A different treatment of target separation, per-target phases or interference could change the test.

For one of the plotted beams let $a_j$ be the power gain in direction $j$ normalized by that beam's peak. The effective signal ratios are then $t a_j^2$, where $0\le t\le T$. The target $k$ is bounded by

$$
\mathrm{SINR}_{k}\le \frac{a_k^2}{T^{-1}+\sum_{j\ne k}a_j^2}.
$$

For each two-decimal label we raise the intended gain by 0.005 dB, clip at 0 dB, lower every unwanted gain by 0.005 dB and lower the printed SINR by 0.005 dB. Even these favorable endpoints leave gaps of 0.52–7.25 dB across the nine printed Figure 2 labels and 1.93–3.12 dB in Figure 3. If only the interference is retained, none of the 18 labels violates that weaker bound. Hence the echo and noise normalization still matters here.

The new [MATLAB check](preprint_bounds.m) computes the ratios in linear units, with maximum discrepancy $1.43\times10^{-14}$ dB or less from Python. [Its output](linear-check.json) also checks the three repeated comparison curves. The image readings were never used as optimizer inputs.

## Beam comparisons

| Selection | Minimum SINR in v1 | Minimum recomputed SINR | Largest discrepancy across nine targets |
|---|---:|---:|---:|
| Closed form | 18.89 | 0.8050 | 18.0850 |
| Python start 851 | 32.02 | 18.1276 | 13.8924 |
| MATLAB start 3072 | 32.02 | 18.1408 | 13.8792 |

All entries are in dB. Figure 2 uses a common reference origin for the two quadratic phases and the nearest permitted displacement. Figure 3 uses the recorded binary schedules. The MATLAB selection reached a cap in the first inner solve. The [beam records](check.json) include the full nine-by-nine target gain comparisons. We normalize each reconstructed beam over a one-degree hemisphere. The original normalization grid and unrounded aperture settings remain unknown.

## Repeat the checks

From this directory in the [Python environment](../../../../README.md) run

```sh
python -B v1_summary.py
python -B test_v1.py
python -B show_readings.py
```

In MATLAB, run `preprint_closed()` for all additional settings and `preprint_bounds()` for the physical tests. To repeat coordinate extraction, install `pypdf` and run `python -B coordinates.py /path/to/2509.15627v1.pdf` using a local copy of the exact version linked above. The script checks the SHA-256 digest, axis frames, path counts and abscissae. Figure 2 consists of raster tiles, so its labels in [coordinates.py](coordinates.py) require visual verification. Figure 3 contains embedded text. The 0.001 dB tolerance covers serialized PDF path rounding and the repeated curves. It is not a confidence interval.

**中文。** 预印本 v1 和修订版图号、角度网格不同。这里从 v1 读出 229 个折线坐标，17 个重复对照单列。双语言核了 108 个闭式读数，另对 104 个优化读数检查物理上界。单 PRI 假设下共 140 个读数超过上界。尤其是 v1 图 8、9 层面尺寸相等时，四个目标共用一个波束，按式 (9) 即使去掉噪声，最弱目标也不可能超过 −4.77 dB。需要核实原实验的干扰处理和实际目标数。预印本的读数不替代修订版原图。

