# Figures 13 and 14 · Eight antennas, five users

**每种语言完成 300 个设置、133,424 个位置的双信道核验。** 在同一位置计算，Python 与 MATLAB 的样本平均速率最多相差 1.82 × 10⁻¹³ bit/s/Hz。两边各自优化后，三组 ZF 终态有单次抽样相差超过 10⁻⁶。最大差异出现在 5 dB 的第 58 号几何。另用原标量方法核查了三组，所有偏差都保留在结果里。

[Method and input generator](../SCATTERING.md) · [Results](summary.json) · [Preprint v2 readings](../vectors.json) · [Six antennas](../pair16/README.md)

## How much does the model change the rate?

The differences below are correlated minus independent scattering, in bit/s/Hz. Each design uses the same 1,000 Gaussian draws in both models. The source value at tick 600 and the reconstructed difference at the actual stopping point are separate statistics. The paired standard error uses 100 per-geometry differences. The last column gives the peak absolute separation between reconstructed means over completed sweeps 1 through 600. Both implementations agree to the precision shown.

| Receiver | κ in dB | v2 at 600 | At the actual stop | Paired SE | Cases with increase | Peak absolute change |
|---|---:|---:|---:|---:|---:|---:|
| MRT | 5 | −0.0413 | −0.6064 | 0.0432 | 9 | 0.6672 |
| MRT | 10 | −0.0139 | −0.4835 | 0.0417 | 10 | 0.4837 |
| MRT | 15 | −0.0357 | −0.3609 | 0.0368 | 13 | 0.3832 |
| ZF | 5 | −0.1749 | −0.8374 | 0.0895 | 5 | 1.1928 |
| ZF | 10 | −0.1210 | −0.4303 | 0.0753 | 10 | 0.7348 |
| ZF | 15 | −0.0827 | −0.2335 | 0.0554 | 12 | 0.4325 |

![Independent, correlated and power-moment rates for MRT](mrt.svg)

The MRT approximation based on power moments is below the correlated terminal sample mean by 0.34095, 0.44568 and 0.36507 bit/s/Hz. These are different statistics. [The model note](../SCATTERING.md#what-changes) gives their definitions and the unresolved analytical ZF dimensions.

![Independent and correlated ZF rates](zf.svg)

## Which trajectories were checked?

| Per language | Visited states | Element updates | Rate evaluations | Longest run | Reached sweep 600 |
|---|---:|---:|---:|---:|---:|
| MRT | 46,996 | 373,568 | 93,992,000 | 1,722 | 11 |
| ZF | 86,428 | 689,024 | 172,856,000 | 1,418 | 40 |

Both receivers use the 10,000-sweep configuration. Every trajectory stops on its first signed fractional increase below 0.00005. A stopped design remains fixed for later display ticks. We also evaluate accepted sweeps beyond the plot. The three Rician factors share the same 100 geometry indices. The chart uses completed sweep 1 as the first tick. The largest deviations from the v2 curves are on the 15 dB correlated traces, under either indexing convention.

| Figure | Tick 1 at initialization | Tick 1 after one sweep |
|---|---:|---:|
| 13 · MRT | 4.877048 at tick 8 | 4.697059 at tick 8 |
| 14 · ZF | 3.537023 at tick 45 | 3.512741 at tick 46 |

## What averaging conceals

The largest difference between the reconstructed ensemble mean curves is 8.253 × 10⁻⁷ bit/s/Hz. At the individual geometry level, three independent ZF optimizer pairs exceed 10⁻⁶ on at least one terminal draw. Geometry and draw numbers are zero-based. The last two columns count observations above that threshold.

| κ in dB | Geometry | Sweeps | Peak absolute gap | Draw | Independent | Correlated |
|---|---:|---:|---:|---:|---:|---:|
| 5 | 58 | 182 | 0.002681571 | 39 | 998 | 999 |
| 5 | 94 | 135 | 0.000006789 | 175 | 244 | 386 |
| 15 | 58 | 248 | 0.000002349 | 130 | 180 | 211 |

At 5 dB and geometry 58 the trajectories first separate by more than 10⁻⁸ wavelengths at sweep 18. The largest terminal coordinate gap is 0.00006689 wavelengths. On the independent-scattering draws the scalar Python check differs from MATLAB by up to 0.00008582 and from the batched Python result by up to 0.00276739. The scalar variant did not replace either result. [Recompute the sample discrepancies](../differences.py) directly from the terminal positions.

| κ | Curves | Per-geometry evidence | Complete example | Extra scalar checks |
|---|---|---|---|---|
| 5 dB | [Means](curves-5.json) | [100 cases](checks-5.json) | [Paths](example-5.json) | [Two](differences-5.json) |
| 10 dB | [Means](curves-10.json) | [100 cases](checks-10.json) | [Paths](example-10.json) | [None](differences-10.json) |
| 15 dB | [Means](curves-15.json) | [100 cases](checks-15.json) | [Paths](example-15.json) | [One](differences-15.json) |

## Run from the models directory

The final command uses the original implementation in a full repository checkout. The first three work with the compact replay.

```sh
python -B test_models.py
python -B differences.py
python -B trajectory_example.py 14 5 --mat eight.mat
python -B vector_example.py 14 0 58 94 --scalar
```

For a fresh MATLAB design, point `base` to the repository's `strict/two-timescale-ma` folder. The reference path and the fresh optimization use identical inputs. Numerical differences may depend on the MATLAB build.

```matlab
base = fullfile('..','..','..','..','..','strict','two-timescale-ma');
addpath(base)
a = load('eight.mat');
cfg = jsondecode(fileread(fullfile(base,'configs','full-ao10000-fig03-18-v2.json')));
design = mobile_pair(a.job,cfg);
check = correlated_means(a.job,a.paths);
for key = string(fieldnames(a.expected))'
    assert(max(abs(check.(key)-a.expected.(key))) < 1e-8)
end
```
