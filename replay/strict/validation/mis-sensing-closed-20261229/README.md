# MIS sensing · Closed form, directional maps and a normalization check

**图 2 的完整角域已复算。** 两种语言分别运行了 92 组输入，90 组闭式解有定义。图 11 和图 12 的第 3 个配置两层尺寸相等，位移公式分母为零。图 15 的 24 个读图值全部高于当前单位约定下的相干上界。结论取决于单个脉冲重复间隔（PRI）、以瓦计的功率和参考回波增益。没有借助读图值调参。

[Independent RIS phase optima](ris/README.md) · [Common placement limits and 145 preprint discrepancies](pairs/README.md) · [First preprint, Figures 2–11](preprint/README.md) · [Settings](settings.json) · [All 189 labels](index.csv) · [Numerical results](verification.json) · [Figure 15 ordinates](figure15.json) · [Optimized designs and stopping tests](../mis-sensing-fig3-20261229/README.md)

![Figure 2. Nine independently recomputed SINR maps](panel-closed.svg)

The worst target in the 20 × 20 and 16 × 16 design has SINR 1.203651 in linear units, or 0.81 dB. All nine maps use the same color scale. Shift the view to the optimized designs for [Python start 851](panel-851.svg) and [MATLAB start 3072](panel-3072.svg). The latter reached the inner iteration limit in its first solve. The maps retain the original selections.

## Recompute

With the dependencies listed in [replay](../../../README.md), run these commands here.

```sh
python -B test_closed.py
python -B panels.py
```

`analytic.py` is a standalone separable implementation. It sums the illuminated square, subtracts the covered rectangle and adds the two-layer field for that rectangle. Its placement rule uses the positive projected displacement rounded independently along each axis. The original solvers use [Python](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/mis-sensing/run.py) and [MATLAB](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/mis-sensing/mis_sensing_strict_engine.m). To run the native closed-form calculation directly, enter `result = sensing_closed_form();` in MATLAB from this directory. Each entry in `result.matlab` includes its zero-based key. Defined entries also retain the unrounded, linear arrays of all candidate gains and SINRs.

- The [CSV](index.csv) counts positions in the figure catalogue. Different figures reuse identical inputs. One row identifies a setting and the associated closed-form baseline, regardless of which algorithm the figure compares. Figures 3–6 share the first input. Repeated keys incur no extra numerical credit. The PSLR figures require their own objective.
- On all 90 nonsingular settings the independent calculation checked 11,060 target and displacement combinations per language. The maximum absolute discrepancy was 1.61 × 10⁻¹⁰ or less for the squared field and 1.11 × 10⁻¹² or less for linear SINR. The two stored solutions choose the same positions. At 88 target occurrences per implementation a direction lies on a rounding boundary within 5 × 10⁻¹³ spacing units. The check accepts an equally near index for a fresh solve and replays the original recorded choices for comparison.
- The two equal-size configurations are explicitly singular for this closed form. The single physical placement still exists. A separate optimizer could be evaluated there.
- Figure 2 uses 91 elevations and 361 azimuths at one-degree steps, nine positions, two arrays (normalized gain and linear SINR) and two languages. All 1,182,636 previous entries were checked. Each denominator uses the other target echoes at that chosen displacement. A plotted lobe can peak away from the requested direction.
- The Figure 4 diagnostic evaluates the **closed-form design** against all other targets and a 60 × 60 clutter grid. The rectangular guard admits offsets up to 22.5° in azimuth and 10° in elevation. The minimum exact peak-to-sidelobe ratio is 0.793604 in linear units. The smoothed endpoints use μ = 10 and 0.001 with ε = 10⁻¹². The [initial phase study](pslr/README.md) evaluates all 6,000 starts on the original 14-level schedule, then chooses the best positions with the phases held fixed. The phase iterations and optimized sweep curves remain open.

## Why the plotted powers require further evidence

![Figure 15. Conditional coherent ceiling against four original curves](figure15.svg)

For an illuminated 10 × 10 surface and passive unit-modulus coefficients the field magnitude is at most 100. Under the shared monostatic model the echo scales as the fourth power of that magnitude. The denominator is at least one. With the provisional −73.88 dB inverse-watt reference, one raw PRI, and unity additional gain, the upper limit in dB is

```text
−73.88 + (P_dBm − 30) + 40 log10(100).
```

At 30 dBm this gives 6.12 dB even with perfectly coherent phases and zero interference. The four sets of [source readings](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/figure-reference/mis-sensing-fig15.json), limited by EPS precision, exceed the bound by 11.54–19.91 dB across 15–30 dBm. The colored curves are transcribed reference readings. Interpreting the same number per milliwatt instead would shift the bound up 30 dB. An integration gain or a different aperture convention would also change the conclusion. The calculation keeps the provisional convention until the units, aperture and processing gain can be resolved from independent evidence.
