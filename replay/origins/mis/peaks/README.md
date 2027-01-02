# Figure 4 · Can sidelobe suppression preserve all nine echoes?

[中文结论](#中文结论) · [Run and verify](REPRODUCE.md) · [Model and solver](METHODS.md) · [Per-target data](targets.csv) · [All designs](summary.csv)

A 16 × 16 layer slides over a 20 × 20 layer. One phase pair must serve nine steering directions. Moving the second layer changes the effective phase at overlapping cells. This experiment holds all nine displacements fixed and refines the 656 shared phase angles. It starts from [the parent study](../ECHO_MODEL.md). Every value here comes from complex fields or a bound evaluated on those fields.

The main design protects the useful echo in **each** direction at its own starting power. This is an added engineering constraint. Maximizing a peak ratio alone can improve that ratio by weakening both the useful echo and the largest sidelobe. The cost of a better search and the change in constraints matter when interpreting the comparison.

![Per-target maps from the selected protected phases](beam-patterns.svg)

The square is an admissible limiting rival. Several distinct rivals can tie. The triangle is the desired direction. The dashed box is the excluded main-beam neighborhood. Each color map samples 61 azimuths and 41 polar angles. The reported angular result covers the full specified sector.

## Which design the main figure uses

The [protected phase pair](floor851-fixed.json) uses the [SINR 851 schedule](../contrast/path-sinr-851-70-2.json). The 60 × 60 scan and the 121 × 121 scan both give 33.12869 dB for the weakest desired-to-peak ratio. The independent continuous calculation agrees at that precision. The weakest desired power is 4.025007 times noise power. The minimum signal-to-interference-plus-noise ratio over all nine targets is 6.003158 dB. In this design both minima occur at the eighth target (CSV target 7), azimuth 45°, polar angle 70°, displacement 9. Target numbers in the CSV start at zero.

The design is stored as **floor851_fixed** in the tables. The nine rows have **schedule** equal to **sinr851**, **selected** equal to 1 and a populated **floor_log_slack**. The separate phase record contains each complex coefficient as a pair of real numbers. The [numerical enclosures](enclosures.json) include all angular witnesses, bounds, derivatives and same-slot interference checks for local designs. The [control records](controls.json) cover the two starts and the earlier exchange design.

![Peak ratio and useful SINR at two fixed schedules](tradeoff.svg)

![Change in each desired echo relative to its own baseline](echo-change.svg)

## What the controls show

The continuous intervals below are rounded outward. All powers are normalized by noise. All five numerical columns are evaluated at the same saved phases and positions for a given row.

| Schedule and search | 60 × 60 dB | 121 × 121 dB | Continuous dB | Minimum power | Minimum SINR, dB |
|---|---:|---:|---:|---:|---:|
| Analytic start | 28.14883 | 26.38877 | [23.4075, 23.4083] | 2.53972 | 3.97608 |
| Analytic, grid-only phase search | 46.28214 | 42.28944 | [36.7713, 36.7714] | 0.000279 | −35.53652 |
| Analytic, moving-peak pilot | 29.08352 | 29.08990 | [29.0757, 29.0768] | 2.08911 | 3.13544 |
| Analytic, protected phase search | 32.55726 | 32.55726 | [32.55725, 32.55726] | 3.10056 | 4.87624 |
| SINR 851 start | 28.92093 | 27.07079 | [23.9497, 23.9505] | 4.02501 | 5.98338 |
| SINR 851, exchange | 32.70141 | 32.65028 | [32.6404, 32.6415] | 0.21437 | −6.68995 |
| SINR 851, protected phase search | 33.12869 | 33.12869 | [33.12869, 33.12870] | 4.02501 | 6.00316 |

The analytical schedule's grid-only result is a useful warning. Its largest displayed ratio comes with a desired power far below the noise level. At the other schedule, the unprotected exchange result suppresses sidelobes effectively but also reduces the weakest power from 4.025 to 0.214. For a figure intended to show usable target echoes, we therefore retain the beam pattern with individual power floors.

The analytical and SINR 851 schedules have different positions and different power thresholds. The methods also use different search budgets. Compare each protected row with its own start. The [summary](summary.csv) gives step counts and exits, including failures, for each recorded endpoint.

### Solver diagnostics

- All 28 inner subproblems of each finite-scan start hit the 70-iteration limit. All 17 earlier exchange stages used 115 steps. Each starting record is retained.
- On the analytic schedule, a locally tracked search accepted 1,000 updates and repeatedly lost ground when additional rivals appeared. The retained checkpoint failed the stationarity test. Rechecking a broader set of angular rivals **before** each update allowed the method to reach a protected design with 199 positive ratio weights and seven active power constraints.
- On the SINR 851 schedule, the protected local solve followed by an active-equation update gives 181 positive ratio weights and eight active power constraints. Only the first target has surplus power, approximately 30% above its initial level.
- The angular subdivision checks the whole specified sector for **each saved design**. The [fine subdivision](TIGHT_BOUND.md) retains the initial upper estimate of linear complementarity and repeats the calculation on a narrower angular interval. [Local improvement bounds](LOCAL_BOUND.md) use the actual shared layers, fixed displacements and the individual thresholds.

![Upper bounds on possible local improvements at both protected endpoints](local-gain.svg)

At the primary design, the bound on further gain is 0.007968 dB for any feasible joint phase displacement of Euclidean norm at most 0.05 radians, about 0.112° RMS. This result leaves open larger phase moves and changes of schedule. Neither a local first-order test nor the angular enclosure establishes the global optimum over all positions and phases.

## Same starting phases, same power limits, different angular objective

Starting at [the primary phase pair](floor851-fixed.json), we gave [a second design](mesh851-warm.json) 94 additional accepted updates for the 60 × 60 objective. Both kept the SINR 851 positions, original nine power floors and the same main-beam guard. [The matched table](mesh-contrast.csv) separates the weakest value from the nine target-specific changes.

| Measurement | Before retuning | After retuning | Change |
|---|---:|---:|---:|
| 60 × 60 peak ratio, dB | 33.128691 | 35.757541 | +2.628850 |
| 121 × 121 peak ratio, dB | 33.128691 | 33.099020 | −0.029671 |
| Continuous peak ratio, dB | 33.128691 | [28.996809, 28.997665] | [−4.131881, −4.131026] |
| Minimum power | 4.025007 | 4.025007 | Within numerical tolerance |
| Minimum SINR, dB | 6.003158 | 6.017818 | +0.014660 |

![Finite-grid tuning and the full-sector changes for each direction](mesh-change.svg)

Target 5 at azimuth 45°, polar angle 50°, slot 4 explains the continuous loss. The grid-tuned design has a strong rival near (44.99717°, 39.99992°), just outside the guard. The 121 × 121 scan samples 40° exactly, where the guard excludes that direction. At azimuth 45° the next admissible polar sample below 40° is 39⅔°. Subdivision finds the larger rival between these samples.

The finite solver stopped on its residual with 278 positive ratio weights, a log-gradient norm of approximately $2.62\times10^{-12}$ and a linear-gradient norm of $9.86\times10^{-9}$. An optional polish was declined. The largest roundoff-sized floor deficit in log units was below $8\times10^{-13}$. This separates convergence on the requested scan from coverage of the physical sector. The discrete result remains a valid measurement on its own domain. The continuous result determines the main pattern.

## 中文结论

图 4 要同时看旁瓣、有用回波和噪声。这里用一对共享相位服务九个目标，固定各自的位移。主图增加了逐目标回波功率保底，保底值来自同一套初始设计。这个约束和额外搜索预算属于复现中的改进，不能直接归入原论文的运行条件。

- **主图方案**采用 [floor851-fixed.json](floor851-fixed.json)。在 60 × 60 和 121 × 121 扫描中，最弱目标峰旁瓣比均为 33.12869 dB。连续角域细分也支持这个读数。第一个目标的有用功率提高约 30%，其余八个都达到各自的保底值。
- **最弱功率和最小 SINR 分别求取**。在主方案里，两者都出现在第 8 个目标，方位角 45°、极角 70°，位移编号 9。该位置的有用回波为噪声的 4.025007 倍，另外八个目标的干扰和为 0.010301 倍，故最小 SINR 为 6.003158 dB。若只改为旧程序的链路系数，最小 SINR 为 22.90017 dB，限制方向改为第 5 个目标。两套读数分列保存。
- **网格与连续角域要分开报告**。从同一组主相位出发，维持位移和功率约束，只对 60 × 60 再优化，格点结果提高 2.63 dB，但连续结果降低约 4.13 dB。这次网格优化本身已满足一阶检验。第 5 个目标的强旁瓣紧贴保护区外侧，121 × 121 的加密扫描仍会漏峰。
- **未达到停止条件的结果也保留**。早期搜索和两种位置初值的阶段记录见[汇总表](summary.csv)。解析位置的第一轮局部跟踪曾多次漏掉新峰。改为先复查较宽角域、再决定是否接受更新，最后达到 32.55726 dB，最小 SINR 为 4.87624 dB。

[逐目标数据](targets.csv)使用从 0 开始的目标和位移编号。完整数值可由[复算指南](REPRODUCE.md)重建。连续区间是给定相位、位移和角域下带浮点裕量的数值界。局部残差、局部增益界与全局最优是不同结论。
