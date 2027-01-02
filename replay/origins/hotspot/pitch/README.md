# Case 13 · Change the satellite feed spacing alone

[Case 13](../CASE13.md) · [Derivation and limits](METHOD.md) · [Grid](pitch.csv) · [Interval test](intervals.csv) · [Pair test](screen.csv) · [Service](rates.csv) · [中文推导](../theory/README.md)

**Does more space always make it easier to protect the other users?** With all fifteen ground coordinates held fixed, a 500 mm spacing passes the +3 dB common SINR test. A 600 mm spacing fails, and 625 mm passes again. This explains two different failure mechanisms. It does not establish the spacing of the actual satellite.

![Common SINR across spacings and rates at two eligible designs](pitch.svg)

## Admission, with the hotspot muted

Start with Cartesian layout B. Use the 4 × 4 array, 550 km altitude, 25 mm wavelength, 20 dB satellite Rician factor, unit normalized noise, 100 W and a common boresight. The element voltage pattern retains a 500 mm effective diameter. Changing the **centre spacing** varies the phases and the ranges. All links are reconstructed. There is no change of gain parameter, user position, threshold or power.

At each pitch, first mute the hotspot completely. Compute a lower bound on the attainable minimum of fifteen ratios of mean powers using feasible beams. Test an upper bound on this value over every transmit matrix with a positive price vector. The upper and lower curves would be indistinguishable on this scale. Each of the 37 files named `bound-*.json` includes both witnesses. In total 29 pass and 8 fail. A blank power entry indicates failure at the given budget.

| Pitch in mm | Aperture span in m | Common SINR in dB | Power for +3 dB in W |
|---:|---:|---:|---:|
| 200, nominal | 0.600 | 1.15055 | infeasible |
| 250 | 0.750 | 2.85327 | infeasible |
| 275 | 0.825 | 3.67632 | 41.382 |
| 500 | 1.500 | 9.20202 | 6.621 |
| 600 | 1.800 | 0.37251 | infeasible |
| 625 | 1.875 | 6.05288 | 9.236 |
| 950 | 2.850 | 9.22453 | 4.848 |

**Two reasons for failure.** At 200 mm, every one of the [105 pairs](pairs.csv) can pass when served alone. The joint load still defeats the array. At 600 mm, users 5 and 11 alone have a common ceiling of 1.11356 dB. The squared overlap of their normalized direct means is 0.999557. The relative phase along one grid axis advances by nearly a full cycle from one feed to the next. A [plane-wave prediction](alias.csv) places their alias at 598.208 mm. The actual spherical-range test at the predicted spacing gives about −0.00449 dB for this pair. The dip is present before choosing any RIS phase or optimizing the hotspot.

### What about intermediate spacings?

The [continuous calculation](intervals.py) holds downlink beams or exclusion prices fixed on a small interval, bounds variations between its endpoints and subdivides inconclusive cases. Separate intervals may use different controls. Interpolation of the graph plays no role. The following endpoints in mm have been rounded **inward** to three decimals. Use the [full table](intervals.csv) for boundary decisions.

| +3 dB decision | First interval in mm | Second interval in mm |
|---|---|---|
| Excluded | [100, 254.409] | [588.801, 607.067] |
| Feasible | [254.419, 588.793] | [607.074, 1000] |

There are three narrow unresolved bands, totaling 0.021363 mm or less before this display rounding. The procedure checks explicit inequalities with margins in double precision. It gives no hardware tolerance guarantee. In particular a pitch below the effective diameter may be unsuitable for non-overlapping physical apertures. Packing, sidelobe masks, mutual coupling and calibration would need hardware-specific tests.

## Then allocate power and phases

Select examples **before** inspecting hotspot rates. Test the effective diameter if admitted. Among centres of at least 500 mm with both grid neighbors available, maximize the lowest of three sampled protected-user lower bounds. This picks 950 mm. The rule compares three points per centre. It does not maximize hotspot rate or the continuous worst case.

In each example, optimize three strategies using the ratios of mean powers. Use 50 initializations per method. Without a surface the 50 attempts reduce to the same phase-independent solution. Pick the best statistical score, freeze the controls, and evaluate 1,000 paired channel draws. The gain is the mean difference against no RIS on each *same* draw. All entries in the middle columns are in bit/s/Hz.

| Pitch | Method | Design score | Average instantaneous rate | Paired gain ± SE | Largest individual protected outage |
|---:|---|---:|---:|---:|---:|
| 500 | No RIS | 3.23059 | 3.22384 | 0 | 50.4% |
| 500 | Two-stage | 8.87509 | 8.88372 | 5.65988 ± 0.02343 | 49.3% |
| 500 | Alternating | 8.87509 | 8.88372 | 5.65988 ± 0.02343 | 49.3% |
| 950 | No RIS | 4.96547 | 4.98075 | 0 | 49.6% |
| 950 | Two-stage | 7.76798 | 7.78855 | 2.80780 ± 0.01755 | 50.1% |
| 950 | Alternating | 7.76798 | 7.78855 | 2.80780 ± 0.01755 | 50.1% |

The two phase designs nearly agree here. The 950 mm array protects the fifteen users using less power, yet the resulting RIS-assisted rate is lower. Many individual draws miss the protected target because its constraint applies to a ratio of mean powers. The last column is the largest empirical outage among individual users. For frame-level reliability see [the separate experiment](../RELIABILITY.md).

## Recompute

Use Python, NumPy and SciPy in this directory with one BLAS thread and fresh directory names. The commands use the geometry and parameters in [instant-inputs.json](../instant-inputs.json). The interval run and the two optimizations can take several minutes.

```sh
python -B spacing.py --output new-bounds
python -B intervals.py --output new-cells
python -B grating.py --output new-pairs
python -B delivery.py --bounds new-bounds --output new-designs
python -B pitch_report.py --bounds new-bounds --cells new-cells --layouts new-designs --output new-chart
```

Omit all options to audit the released records. The interval and pair calculations work directly with the physical model. The chart reads numerical witnesses and designs. `new-pairs` holds the separate pairwise diagnostics.

For MATLAB run `check_pitch` and `check_intervals` in this directory. For new records use `check_pitch('new-chart','new-bounds','new-designs')` and `check_intervals('new-cells')`. The [first check](native.json) rebuilds 37 bounds, confirms the two selections and evaluates all 6,000 rate samples. All 300 attempts met their stopping tests. The maximum discrepancy across the sampled service checks was below $5.79\times10^{-11}$. The [interval check](native-intervals.json) classifies 91 feasible, 38 infeasible and 7 unresolved subdivisions. It verifies the same coverage with 591 chord segments. No original EPS, PDF, SVG or digitized point is read by either solver.

## 中文速读

200 mm 时，105 对用户分开测试全部能通过，15 人一起就达不到 +3 dB。600 mm 时，第 5 和第 11 人的空间响应几乎重合，单给这两人 100 W 也不够。第一个问题涉及总负载，第二个问题可以定位到两个具体方向。两种情况下都还没给热点发送任何数据。增加相位搜索次数无法改变这个准入结论。

500 和 950 mm 是两个改变几何之后的对照。前者的反射辅助平均速率更高，后者只需要约 4.85 W 就能达到保护用户统计门限。给每个人平均功率比设下限也没有保证逐次达标。三种策略须在同一几何下分别比较，不能拿更好的样本替换最初场景。

