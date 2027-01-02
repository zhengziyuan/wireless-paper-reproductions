# Historical and independent comparisons

For the [combined simulations](../isac-kkt/receiving/final/README.md), use the corresponding [plot data](../isac-kkt/receiving/final/coordinates.csv). 本页保留历史对照。新结果详见[合并后的图 2–17](../isac-kkt/receiving/final/README.md)，另有[首次联合选择](../isac-kkt/README.md)可比较搜索预算。

Each left-hand panel redraws numerical readings from [v2](https://arxiv.org/abs/2512.20987v2). The right-hand panel uses the corrected independent solver on 100 channels. All panels are newly drawn. The x coordinates, default geometry and weights match the panel families. The channel scaling, front-side gate and baseline conventions are detailed in [the parameter notes](PROVENANCE.md).

每张图的左侧从预印本向量坐标重新绘制，右侧汇总重新计算的独立结果。左右共用坐标范围。下方链接可继续检查同一信道内复用设计的影响，以及 b = 0 时双面与单面的区别。所有结果均保留有限预算下的独立返回。

[All 558 scalar associations](panels.csv) · [Paired differences](paired.csv) · [Weights](weights.csv) · [Other controls and diagnostics](#additional-figures)

## Transmit power

Figures 2–7 use a 2 × 2 BS, 36 RIS elements, two users and ρ = 10. The b = 0 controls separate the explicit front hemisphere from the earlier two-sided response. See also the [tap-only experiment](charts/user-taps.svg).

### 2. Weighted utility at b = 0

![Weighted utility at b = 0](charts/paper-02.svg)

[After feasible candidate sharing](charts/reuse-02.svg) · [Gain-law sensitivity](charts/rear-02.svg)

### 3. Weighted utility at b = 2

![Weighted utility at b = 2](charts/paper-03.svg)

[After feasible candidate sharing](charts/reuse-03.svg)

### 4. Sum rate at b = 0

![Sum rate at b = 0](charts/paper-04.svg)

[After feasible candidate sharing](charts/reuse-04.svg) · [Gain-law sensitivity](charts/rear-04.svg)

### 5. Sum rate at b = 2

![Sum rate at b = 2](charts/paper-05.svg)

[After feasible candidate sharing](charts/reuse-05.svg)

### 6. Beampattern NMSE at b = 0

![Beampattern NMSE at b = 0](charts/paper-06.svg)

[After feasible candidate sharing](charts/reuse-06.svg) · [Gain-law sensitivity](charts/rear-06.svg)

### 7. Beampattern NMSE at b = 2

![Beampattern NMSE at b = 2](charts/paper-07.svg)

[After feasible candidate sharing](charts/reuse-07.svg)

## Base-station aperture

Figures 8–10 use a 1 × M array with M = 4,…,8 and three users. The fixed-pose reference has a direct numerical match in the [saved means](PROVENANCE.md). The [gain-law comparison](charts/archive.svg) uses these means alongside two new solver variants.

### 8. Utility by aperture size

![Utility by aperture size](charts/paper-08.svg)

[After feasible candidate sharing](charts/reuse-08.svg) · [Gain-law sensitivity](charts/rear-08.svg)

### 9. Sum rate by aperture size

![Sum rate by aperture size](charts/paper-09.svg)

[After feasible candidate sharing](charts/reuse-09.svg) · [Gain-law sensitivity](charts/rear-09.svg)

### 10. NMSE by aperture size

![NMSE by aperture size](charts/paper-10.svg)

[After feasible candidate sharing](charts/reuse-10.svg) · [Gain-law sensitivity](charts/rear-10.svg)

## Number of users

Figures 11–13 use a 2 × 4 BS. All methods share a channel for each K. Changing K changes the original random-stream alignment. The [matched-path control](charts/matched.svg) instead holds each user’s propagation paths fixed when adding another user.

### 11. Utility by number of users

![Utility by number of users](charts/paper-11.svg)

[After feasible candidate sharing](charts/reuse-11.svg)

### 12. Sum rate by number of users

![Sum rate by number of users](charts/paper-12.svg)

[After feasible candidate sharing](charts/reuse-12.svg)

### 13. NMSE by number of users

![NMSE by number of users](charts/paper-13.svg)

[After feasible candidate sharing](charts/reuse-13.svg)

## Rotation limits

The first named array sweeps the horizontal axis. The second has a fixed mechanical limit. The six displayed paths and the article’s prose about common limits can both be examined. See [both arrays moving within the same range](charts/common.svg) and the [numerical records](equal.json).

### 14. Utility by rotation range

![Utility by rotation range](charts/paper-14.svg)

[After feasible candidate sharing](charts/reuse-14.svg)

### 15. Sum rate by rotation range

![Sum rate by rotation range](charts/paper-15.svg)

[After feasible candidate sharing](charts/reuse-15.svg)

### 16. NMSE by rotation range

![NMSE by rotation range](charts/paper-16.svg)

[After feasible candidate sharing](charts/reuse-16.svg)

## Rate and sensing trade-off

The horizontal axis decreases to the right, matching the interpretation of improved sensing. The v2 paths have different marker counts. The new curves use all 37 stated weights each. The [weight table](weights.csv) also contains two surface-absent baselines.

### 17. Achievable rate and sensing error

![Achievable rate and sensing error](charts/paper-17.svg)

[After feasible candidate sharing](charts/reuse-17.svg)

## Additional figures

| Question | Figure |
|---|---|
| What happens on the particular channel used for the public examples? | [First-channel beampatterns and final orientations](charts/pattern.svg) |
| How large is the estimated benefit over each alternative? | [Paired utility effects at 30 dBm](charts/paired.svg) |
| Can one identify a plotted mean directly in the original results? | [Five saved means per quantity and the corrected solver](charts/archive.svg) |
| Which links remain when the user-facing gains are zero? | [Power, array-size and user-count controls](charts/user-taps.svg) |
| Does the random-stream alignment affect trends with system size? | [Matched propagation](charts/matched.svg) |
| What if both arrays share one angular limit? | [Equal half-widths](charts/common.svg) |
| What do the scale schedule and joint steps change? | [Objective histories for b = 0 and 2](charts/progress.svg) |
| What happens when only the two recovered beam coefficients change? | [Matched fixed-pose experiment](charts/legacy.svg) |
| What if each primary return that missed its stop gets another bounded pass? | [All 2,149 continuations](charts/extension.svg) |
