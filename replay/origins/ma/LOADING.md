# Separating placement from instantaneous power allocation

[Figures 11–12](plots/users.svg) · [All policies](plots/loading.svg) · [Before the last power check](loading.csv) · [After the last power check](loading-checked.csv) · [Four corrections](loading-repairs.json) · [Derivation](MATH.md#active-streams-and-a-stronger-mrt-baseline)

**同样的天线位置改进，在不同功率对照下会得出不同判断。** 位置在慢时标确定。若移动阵列沿用一种快时标功率规则，而固定阵列使用更好的功率分配，直接相减包含了两种变化。图 11 和图 12 现在把固定阵列基线和功率扫描的公共点统一。要量化单独移动位置的作用，可以让两套阵列都按信道范数平方分配功率，或允许两者都逐次优化非负功率。这里给出这两个对照。

## One example where the sign changes

Consider six antennas, five users, linear Rician factor 6 and total transmit power 1 W. The array is fixed within a group of ten fast slots. All rates use the same 50 layouts and fading samples. A positive difference favours the movable array. The unit is bit/s/Hz.

| Mobile power rule | Fixed power rule | Mobile | Fixed | Difference ± paired SE |
|---|---|---:|---:|---:|
| Proportional | Amplitude quadratic transform | 12.4777 | 11.9115 | +0.5661 ± 0.2376 |
| Proportional | Adaptive power | 12.4777 | 12.6760 | −0.1983 ± 0.2545 |
| Proportional | Proportional | 12.4777 | 5.9012 | +6.5764 ± 0.2531 |
| Adaptive power | Adaptive power | 15.5568 | 12.6760 | +2.8808 ± 0.1817 |

The first row describes the earlier open reproduction of the user panels. The second is the revised main-figure convention, which keeps the article's mobile MRT rule and provides a strong stationary control. Its small negative estimate includes zero within 1.96 paired standard errors. For the placement effect compare like with like in the last two rows. Decisions on mobile positions are identical throughout the four rows. The improved digital method treats those positions as input.

![Matched and unmatched rates, by loading](plots/loading.svg)

## What changed across the full grid?

The two fixed MRT baselines gave different answers even at a shared operating point. The new code tests identity at each of the 50 layouts for both common points in Figures 5–6 and 11–12. This correction concerns our earlier public comparison. It does not establish which endpoint was used to draw a historical curve.

* With the amplitude-only control 23 of 24 estimated mobile advantages were positive. With the stronger fixed baseline 20 were positive. Four means became or remained negative, all at linear factor 6. The largest deficit was $1.2990\pm0.186$ at eight antennas and seven users.
* Under either matched policy all 20 multiuser differences were positive by more than 1.96 paired standard errors. For the adaptive rule their range was 0.787 to 11.824. These are pointwise, descriptive comparisons over 50 layouts. There is no simultaneous confidence claim over the sweep.
* With one user the slow objective is independent of position in this model. All four single-user differences lie within 1.96 standard errors of zero. No single-user gain is inferred from their sign.

A layout average of ten rates is one observation for uncertainty estimation. The standard error uses the sample standard deviation of the 50 paired differences divided by $\sqrt{50}$. Treating the 500 slots as independent would ignore shared user positions.

## How to reproduce the control

For MRT, normalize each instantaneous channel $h_i$ and transmit in direction $h_i/\|h_i\|$. The proportional policy assigns $p_i=\|h_i\|^2/\sum_j\|h_j\|^2$. The adaptive policy retains the better of the [amplitude quadratic transform](qtransform.py) and an alternative [search over active streams](power_challenge.py), independently on the current channel. No position is selected on those ten fading samples. An amplitude of zero has zero derivative through $p_i=x_i^2$ even if assigning a positive power to that user would help. The additional search starts on every nonempty subset of streams, takes 48 weighted updates and checks the largest feasible directional derivative $\max_i g_i - p^Tg$ for $g=\nabla_p R$. This also tests streams that ended at zero. It is a local check.

Four of 24,000 selected power vectors needed further attention. All were at mobile locations. A face Newton step, with full-simplex constrained optimization available if necessary, brought their gaps below $2.4\times10^{-10}$. The largest individual rate change was 0.00279 bit/s/Hz. These steps have no effect on the fixed control or the main panels. All 24,000 final checks satisfy the $10^{-5}$ power tolerance.

~~~sh
python -B user_policy.py
python -B loading_controls.py
python -B user_policy.py --case p-6-30
python -B loading_controls.py --solve
~~~

The first two commands read the stored powers and calculate the rates, gaps, tables and control plot. The third re-solves both locations in the example. The last repeats all four improvements. MATLAB `check_loading()` rebuilds the fields, compares the two candidates, checks power transfer derivatives and verifies each correction.
