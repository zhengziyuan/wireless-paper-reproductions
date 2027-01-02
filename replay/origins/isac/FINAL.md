# Rotatable-array ISAC · Figures 2–17 after the second comparison

[Combined figures](../isac-kkt/receiving/final/README.md) · [First joint selection](../isac-kkt/README.md) · [Checks on that selection](../isac-kkt/selected/README.md)

[All 706 plotted points](rescanned.csv) · [The earlier 16 charts](REVISED.md) · [Independent search](RESULTS.md) · [Physical model](METHOD.md) · [Paired differences](../isac-polish/rescan-pairs.csv) · [All checks](../isac-polish/RESULTS.md)

**本页只列第四阶段对照。后续的联合二阶搜索和接收档补算另列。** 先单独求解，在同一信道上比较满足当前功率、转角、方向性和可见性条件的已有方案。若采用其他设置的解，再从它出发联合调整发射波束、相位和机械角度。最后把新方案也纳入同一批相容候选，重新比较一次。不同设置得到的额外搜索次数不同。研究相同搜索规则下的架构效果时，同时查看独立求解。各步都没有使用原图纵坐标。

## What is selected?

One physical solution supplies utility, sum rate and beampattern NMSE at each setting and channel. Its utility is $U=R-\rho\,\mathrm{NMSE}$. We compare only eligible designs for the same channel and use the target's power and weight. A higher utility can include lower throughput. For example, at 30 dBm with both arrays rotating, $b=2$ and $\rho=10$, the last comparison lowers mean rate from 9.3097 to 9.2185 bit/s/Hz, lowers mean NMSE from 0.2340 to 0.2201, and increases utility from 6.9701 to 7.0178.

| Setting at that point | Mean utility | Sum rate | NMSE | Utility advantage of both rotating ± paired SE |
|---|---:|---:|---:|---:|
| Both rotate | 7.0178 | 9.2185 | 0.2201 | — |
| BS rotates, RIS fixed | 2.9298 | 8.3285 | 0.5399 | 4.0880 ± 0.2853 |
| Rotating BS only | 0.6022 | 8.8875 | 0.8285 | 6.4155 ± 0.3178 |
| BS fixed, RIS rotates | 1.2088 | 5.7455 | 0.4537 | 5.8089 ± 0.4540 |
| Both fixed | −2.3743 | 4.9828 | 0.7357 | 9.3920 ± 0.4013 |
| Fixed BS only | −4.3926 | 5.3082 | 0.9701 | 11.4103 ± 0.3602 |

All means include 100 channels. A fixed surface can optimize its phases. A BS-only design lacks both reflected paths. Nested feasible sets and the reuse of candidates explain part of the ordering. In the example, the extra search for two rotating arrays can also choose an eligible design with the RIS locked. This comparison alone does not isolate the causal effect of adding a motor.

There are 390 distinct settings. The 16 figures use 318 distinct setting IDs, with multiple plotted quantities or repeated controls. Figure 17 shows the four RIS schemes. The other 72 settings are two no-RIS controls at 36 additional weights each. In Figures 14–16 each limit bounds the absolute value of an individual Euler angle. The tilt of the array normal can be greater than that limit. The 16,210 extra solves include 15,609 small-change stops, 393 step limits and 208 stalls. The last comparison of 1,086,151 candidates performs no gradient steps. The [independent physical checks](../isac-polish/rescan-native.json) include every one of the 7,121 additional cross-setting selections. Feasible endpoints can still have nonzero gradients. There is no claim of global optimality.

## Read the table

`x` and `y` reproduce the coordinates. `utility`, `rate` and `nmse` are the unrounded means from the last comparison. Columns with the prefixes `independent`, `inherited` and `refined` retain the three earlier budgets. The `*_se` columns give channel-sample standard errors. For method comparisons use [differences computed within each channel](../isac-polish/rescan-pairs.csv).

- `reselected` counts winners different from the original independent solver output at the receiving setting, including refinements there. `rescaled` counts selected designs from other power levels.
- `refined_wins` counts winners from the extra searches. `refined_from_other` counts the subset refined at a different setting.
- `refinements` and the three solver status columns describe the extra searches performed at the receiving setting. They are separate from the last comparison.

To check simulation states and the candidate comparison, run `python -B replay/origins/isac-polish/test_polish_origin.py` from the repository root. To regenerate all charts, run `python -B replay/origins/isac/rescanned.py --output new-isac` with a fresh destination. With no arguments the [plot script](rescanned.py) compares every cell and chart to the stored files.

## Figures

Panels 2–7 vary power at $b=0$ and $b=2$. Panels 8–10 vary antenna count. Panels 11–13 vary user count. In 14–16 the first array named in the legend scans its rotation limit. The other array's limit stays fixed. Panel 17 follows four configurations across 37 weights. Its error axis decreases to the right.

### 2. Weighted utility at b = 0

![Weighted utility at b = 0 after a finite candidate comparison](charts/final-02.svg)

### 3. Weighted utility at b = 2

![Weighted utility at b = 2 after a finite candidate comparison](charts/final-03.svg)

### 4. Sum rate at b = 0

![Sum rate at b = 0 after a finite candidate comparison](charts/final-04.svg)

### 5. Sum rate at b = 2

![Sum rate at b = 2 after a finite candidate comparison](charts/final-05.svg)

### 6. Beampattern NMSE at b = 0

![Beampattern NMSE at b = 0 after a finite candidate comparison](charts/final-06.svg)

### 7. Beampattern NMSE at b = 2

![Beampattern NMSE at b = 2 after a finite candidate comparison](charts/final-07.svg)

### 8. Weighted utility by antenna count

![Weighted utility by antenna count after a finite candidate comparison](charts/final-08.svg)

### 9. Sum rate by antenna count

![Sum rate by antenna count after a finite candidate comparison](charts/final-09.svg)

### 10. Beampattern NMSE by antenna count

![Beampattern NMSE by antenna count after a finite candidate comparison](charts/final-10.svg)

### 11. Weighted utility by user count

![Weighted utility by user count after a finite candidate comparison](charts/final-11.svg)

### 12. Sum rate by user count

![Sum rate by user count after a finite candidate comparison](charts/final-12.svg)

### 13. Beampattern NMSE by user count

![Beampattern NMSE by user count after a finite candidate comparison](charts/final-13.svg)

### 14. Weighted utility by angle limit

![Weighted utility by angle limit after a finite candidate comparison](charts/final-14.svg)

### 15. Sum rate by angle limit

![Sum rate by angle limit after a finite candidate comparison](charts/final-15.svg)

### 16. Beampattern NMSE by angle limit

![Beampattern NMSE by angle limit after a finite candidate comparison](charts/final-16.svg)

### 17. Sensing and communication trade-off

![Sensing and communication trade-off after a finite candidate comparison](charts/final-17.svg)
