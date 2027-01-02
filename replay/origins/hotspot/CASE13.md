# Case 13 · Why do two reconstructions of Figure 10 differ?

**先看门限。** 这页的 A 和 B 都使用 +3 dB、地面因子 0 dB。B 的保护上限约为 1.151 dB，高于表 I 的 LoS 门限 −3 dB，低于通用门限 +3 dB。只看这一上限可以判断普通用户能否接入，热点能分到多少功率还要重新求解。见[图 10 三版对照](../../../fig10/README.md)。

[Archive](HISTORY.md) · [Earlier numerical experiment](../../strict/validation/hotspot-fig10-case13-20261229/README.md) · [Common physical model](INSTANT.md) · [Protection test](SERVICE.md) · [Feed spacing](pitch/README.md) · [Scheduled service](frame-rates.csv) · [Outage](RELIABILITY.md) · [推导与独立重算](theory/README.md)

**同一组标称参数，为什么有时算得出波束，有时连保护用户都无法全部接入？** 卫星功率、莱斯因子、用户数和门限相同，还需知道每根馈源对不同终端的指向性增益、相对相位和传播距离。这里固定 1 个热点、15 个受保护终端、16 根馈源、16 条流和 25 个子面。先解释旧数值，再比较两套完整的信道重建，最后交换各项参数定位差异。求解与选择起点都不读取期刊图的纵坐标。

**单因素核验。** 在下文 B 的坐标下，只改变 4 × 4 馈源相邻中心距离。15 人的共同上限在 200、500 和 600 mm 时分别约为 1.151、9.202 和 0.373 dB。[间距试验](pitch/README.md)把 600 mm 处的失败定位到两名用户，又在两个准入点重新设计并复核热点波束。所有这些都另外列出，原始的 200 mm 点保持原值。

**还能再提高多少？** 对通过保护检验的单热点设置，在任意反射相位与任意发射波束下建立[上界](theory/README.md)，用实际可行波束给出下界。[十组区间](theory/bounds/bounds.csv)包含五个带 RIS 场景。最大区间宽度约 0.00025 bit/s/Hz。这些数值分别使用公共门限或者不同馈源间距。原来的 200 mm、15 名保护用户与 +3 dB 组合仍没有合规解。

## Three different questions

1. **Can the historical scores be accounted for?** The [historical returns](statistical.csv) at 20 dB satellite factor are 3.658807, 7.546246 and 6.839598 bit/s/Hz for direct, two-stage and alternating service. They explain the three printed values to within 0.00014. The historical profile uses 25 W, linear terrestrial factor 100 (20 dB), linear protection parameter 0.5 (about −3.0103 dB), a restricted protection test and a late score omitting receiver noise. Adding just the unit noise to the saved two-stage moment evaluation gives 7.20917. Its weakest actual protected ratio is only 0.20045. The stored phase belongs to a different update from that beam. These values identify how the score was obtained.
2. **What happens in the stricter +3 dB control?** Both reconstructions below use 100 W total, satellite factor 20 dB, ground factor 0 dB, normalized noise 1 and a required SINR of $10^{3/10}$ at each protected receiver. We count all other streams as interference. The constraints use a ratio of mean powers, with one beam matrix fixed across fading realizations.
3. **How can the service be made reliable?** Satisfying a ratio of mean powers does not specify the probability of a miss. We also solve for [explicit outage requirements](RELIABILITY.md) and report how much time each receiver actually gets.

## Two physical assumptions

**A · Separate beam centres.** The [first reconstruction](../../strict/hotspot-satcom/scenario_geometry.py) uses a 4 × 4 grid with a 50 km spacing of the beam centres on the ground. Protected terminals sit at separate centres, the hotspot is at the origin and feed-dependent amplitudes are calculated from offsets to the centres. The line-of-sight phase is common across feeds for a given receiver. The spacing is a reconstruction assumption.

**B · Cartesian array.** The [second reconstruction](transfer.py) uses the recovered array of feeds spaced 0.2 m apart, a common downward boresight and the recovered protected-terminal coordinates. Amplitudes and phases use the 3D distance from each feed. The hotspot lies 400 m horizontally from the centre of the tilted surface. Both instantaneous and statistical experiments now use the same law. The two reconstructions also differ in wavelength and reflection paths. A uses $299792458/(12\times10^9)$ m, an equivalent square grid, a common incoming mean and a linear outgoing phase. B uses 0.025 m, a tilted rectangular grid and explicit distances to each centre. The eight substitutions isolate **protected direct links** and the admission decision. They do not assign the entire hotspot rate difference to a 50 km spacing. These reconstructed settings do not establish which law generated every original panel.

### A · Simultaneous +3 dB is feasible

The protected-only problem needs 15.218812 W. The selected designs below pass the requested threshold. A moment score uses mean powers. The sample column averages 1,000 instantaneous log rates. SE measures uncertainty for those channels conditional on the geometry and selected design. All rates are in bit/s/Hz.

| Method | Earlier Python sample mean | New moment score | New sample mean | SE | New starts passing |
|---|---:|---:|---:|---:|---:|
| Direct | 3.857015 | 3.859757 | 3.857011 | 0.004349 | 50/50 |
| Two-stage | 8.754267 | 8.795155 | 8.754299 | 0.010510 | 50/50 |
| Alternating | 8.754266 | 8.795155 | 8.754299 | 0.010510 | 50/50 |

In the first experiment Python and MATLAB optimized two starts per method independently at this point. Across 18 points that budget is $3\times3\times\sum_{U=1}^6(U+1)=243$ per language. The [reduced solver](focused_feeds.py) on these same inputs uses 50 starts per method, 2,700 total. It selects by moment score and uses the same Gaussian evaluation draws as before. Additional starts, different search directions and stopping tests all affect the comparison. See the [54 paired differences](focused.csv), including both earlier baselines. The two surface methods are essentially tied for this one-hotspot case.

![Separate beam centres, paired comparison with the earlier solver](focused.svg)

### B · Simultaneous +3 dB is infeasible under this channel law

Silence the hotspot and allow the other fifteen receivers to take all the power. A feasible beam matrix gives a lower bound on their largest common statistical SINR. A positive price vector and fifteen positive semidefinite tests give an [upper bound](SERVICE.md). At 50 and 100 W, respectively, the two endpoints of each interval round to **0.700923 and 1.150553 dB**. Even without thermal noise the limit is **1.868075 dB**. [The stored witnesses](common-limit-20.json) allow independent checks. No reflector update can bridge the gap in this model, because the protected users only receive direct signals.

| Operating change in B | Result for case 13 |
|---|---|
| Keep all 15 active and require +3 dB | No compliant sum rate. A blank is different from zero throughput. |
| Use a common level feasible with 50 W across all 18 layouts | At −4.119948 dB the 1,000-draw means are 10.373673, 15.073894 and 15.073894. |
| Keep +3 dB and serve subsets in different slots | Compare [hotspot rates, duty fractions and active-link performance](frame-rates.csv). |
| Set maximum failure probabilities | Compare [per-link and whole-frame policies](network.csv) with the slot schedule and statistical constraints. |

At the common level, the largest empirical outage of a protected user with alternating optimization is 48.7%. That rate is consistent with the difference between a mean-power constraint and a reliability target. Only one of the 18 B profiles permits all protected users to reach +3 dB simultaneously in this experiment, at 20 dB with six hotspot users.

## Isolating the cause

For each protected terminal write its line-of-sight row as $h=s\,a\odot t$ where $s=\|h\|_2$, $a=|h|/s$ and $t=h/|h|$ entrywise. The diffuse variance of feed $j$ is $s^2a_j^2/100$. For the control labelled `ABA`, for example, take row norms from A, normalized amplitudes from B and phases from A. Pair rows and columns in their stored order. Identifiers have no implied geographical correspondence between models. Six mixed cases are numerical controls, with no claim that each can be built as a single antenna.

| Control | Mean squared overlap | Largest squared overlap | Maximum common SINR in dB at 100 W | +3 dB possible? |
|---|---:|---:|---:|---|
| AAA | 0.000151 | 0.000536 | 11.1737 | Yes |
| AAB | 0.000103 | 0.000524 | 11.1758 | Yes |
| ABA | ≈1 | ≈1 | −11.4851 | No |
| ABB | 0.182045 | 0.767361 | −0.9001 | No |
| BAA | 0.000151 | 0.000536 | 21.0437 | Yes |
| BAB | 0.000103 | 0.000524 | 21.0459 | Yes |
| BBA | ≈1 | ≈1 | −11.4637 | No |
| BBB | 0.182045 | 0.767361 | 1.1506 | No |

Overlap is the squared absolute inner product between two unit-normalized line-of-sight rows, averaged or maximized across all 105 pairs. In these eight tests, the **normalized amplitude pattern** separates the two outcomes. Case B has stronger individual channels, yet its protected receivers are harder to separate spatially. Changing only the phases helps appreciably with B's nearly uniform amplitudes but still leaves a gap to +3 dB. Other geometries or different pairings could give different sensitivities.

[All eight controls](case13-geometry.csv) · [Primal and dual witnesses](case13-geometry.json) · [Python verification](geometry_control.py) · [MATLAB check](check_geometry.m)

The bounds use floating point, with a maximum interval width below $5.01\times10^{-8}$ in **linear SINR**. The tabulated decimal endpoints are rounded. Use the JSON for numerical verification. Comparing fractions $f=\gamma/(1+\gamma)$ directly with a fixed padding of $10^{-11}$ initially gave intervals too wide at high $\gamma$. We retained the $10^{-7}$ SINR-width requirement and limited that padding to $2.5\times10^{-8}(1-f)^2$ per side. Both the achieved margin and dual slack must remain positive.

## Recheck the designs

In this directory, `python -B geometry_control.py` checks all eight bound witnesses. `python -B focused_report.py` verifies the 54 selected designs, the earlier baselines and the paired figure. To optimize the example from scratch, use `python -B focused_feeds.py 13 --starts 50 --output point-13.json`. A base-MATLAB check with `check_geometry()` verifies the bounds by directly computing downlink powers and generalized eigenvalues. `check_focused()` checks mean powers and restart records. To add all shared channel realizations use [the common normal draws](../../strict/validation/hotspot-fig10-grid-20261229/METHODS.md). From this folder run `python -B ../../strict/validation/hotspot-fig10-grid-20261229/shared_normals.py 1 normal-1` and repeat for 2 through 6, changing both arguments each time. Each destination must be new. Each directory contains both halves of its user's batch. In MATLAB from this folder use

~~~matlab
d = arrayfun(@(u) fullfile(pwd,sprintf('normal-%d',u)), (1:6)', 'UniformOutput', false);
report = check_focused([], [d d]);
~~~

The two columns locate draws 1–500 and 501–1000, respectively. Row $u$ refers to the number of hotspot users.


[MATLAB verification record](focused-matlab.json) · [Stopping tests and paired comparison summary](focused-summary.json)

Across A, the reduced solver passed all 2,700 configured restart checks. The largest absolute change in paired AO means from the earlier Python experiment was 0.000249 bit/s/Hz. Two-stage changes ranged from −0.080484 to +0.091280. The MATLAB beam-domain calculation for the reduced designs used the actual evaluation draws and reproduced all 54,000 sample rates within $5.1\times10^{-11}$ bit/s/Hz. It also verified all eight protected-only upper and lower bounds with strictly positive margins. MATLAB's independent optimization refers to the earlier budget. The new 50-start calculations were optimized in Python.
