# Locating the experiment behind the curves

## 先确认是哪一套仿真

本文针对 [《Low-Altitude ISAC with Rotatable Active and Passive Arrays》预印本 v2](https://arxiv.org/abs/2512.20987v2)。图 2–17 采用和速率减去加权归一化均方误差的效用。旧工程中同时保留了带门限的均方误差版、加权 NMSE 版和若干中间结果。这里按实际调用关系、保存变量、量纲和图上坐标分组。旧源码、工作区和论文图件保留在本地。

在加权 NMSE 版找到三张 200 × 5 数值表，分别记录效用、和速率和 NMSE。参数表明确写出基站为 1 × 4 至 1 × 8，RIS 为 6 × 6，用户数为 3，指向指数为 0，功率为 30 dBm，权重为 10。两端固定，RIS 开启。1000 组都返回有限值，逐项满足效用恒等式。旧状态位只说明流程有返回，无法据此验证全部内层停止条件。

| 保存记录 | 图 8 效用 | 图 9 和速率 | 图 10 NMSE |
|---|---:|---:|---:|
| 前 100 个信道，按论文样本数 | 5/5 | 5/5 | 5/5 |
| 后 100 个信道，独立列出 | 0/5 | 0/5 | 0/5 |
| 200 个信道全体 | 0/5 | 0/5 | 0/5 |

每项比较都采用已提取的 v2 图形坐标与纵轴跨度的 0.00002 倍作为读图余量。前三条线给出的 15 个历史读数可以直接解释。旧文件中没有这些点的最终波束、相位、旋转轨迹与迭代日志。重新计算改进方法时不使用旧表中的任何性能值。

[分组均值与标准误](historical.json) · [可选的旧表读取器](archive.py) · [逐图读数](../../strict/validation/rotatable-isac-20261229/curves/readings.json)

## Parameter lineage

The reference is the [v2 simulation section](https://arxiv.org/pdf/2512.20987v2#page=12). The historical association above applies to one fixed configuration family. Applying its input generator to the other sweeps is a stated reconstruction. Neither the article nor the saved fixed-array grid identifies all the other original channel banks.

| Quantity | Value used | Evidence |
|---|---|---|
| BS and RIS centers | (0, 0, 0) m and (10, 0, 0) m | v2 and both code families |
| Spacing and wavelength | 0.05 m and 0.1 m | v2 and both code families |
| Path angles | Independent azimuth on [−π, π] and elevation on [−π/3, π/3] | v2 and NMSE generator |
| Paths | Two per link, independent BS and RIS directions for each bridge tap | v2 and NMSE generator |
| Total expected channel-tap power per link, before steering gains | 0.01 for BS–user, 0.01 for BS–RIS, 0.0001 for RIS–user | NMSE generator |
| Receiver noise power | 0.001 per user | NMSE generator |
| BS and RIS peak power gain | 2(b+1) | NMSE driver, unit spherical mean with the paper's visible half-space |
| Local boresight | +z, Euler order Rx Ry Rz, positive dot product means visible | v2 Eqs. 10–11 and the NMSE optimization path |
| Sensing samples | 11 azimuths from −180° to 180° and 6 elevations from −45° to 45°, inclusive | v2 and NMSE generator |
| Target rectangles in degrees | [18,36] × [18,36] and [126,144] × [0,18] | NMSE generator and earlier masks |
| Seed and random generator | Twister with seed 20251021 + s for s = 1,…,100 | NMSE driver and matched historical means |
| Fixed RIS | Phase optimization stays enabled, rotation fixed at zero | Scheme definition |
| Absent RIS | Remove the bridge in communication and sensing | Physical removal in the main comparison |
| User taps off | Set both reflected taps of each user to zero and keep the sensing bridge | Literal user-side operation in v2 §IV.A and an earlier code branch |
| Shared controls | Both array exponents equal. Each of three Euler angles uses its own symmetric bound. Default power 1 W, default weight 10 | v2 and plot axes |

The earlier tap-only experiments paired two free arrays or two fixed arrays. We retain this pairing for [the additional baseline](link_control.py). In the range scan, the panel labels and §IV.E describe different comparisons. We evaluate both the six legend paths and [the equal bounds](equal_bounds.py) from the prose. At a common half-width r we run both arrays with each of their three Euler coordinates in [−r, r], with and without the user taps. Exact duplicates reuse the existing terminal designs. See the [control summaries](equal.json).

With two rays per link, the BS–user and BS–RIS coefficients have the form 0.05(X + iY), and the RIS–user coefficients have the form 0.005(X + iY). Both X and Y are independent standard normal draws. These are the actual coefficients in the recovered NMSE branch. The prior [unit-variance reconstruction](../../strict/validation/rotatable-isac-20261229/README.md) remains useful as a separate stress test, including its high-precision cases 014 and 045. The recovered scales substantially change the receiver SNR and the relative strength of direct and reflected links.

The two spotlight rectangles occupy exactly two grid nodes, (36°, 27°) and (144°, 9°). The end azimuths represent the same direction. We retain both because removing a column changes the 66-entry objective. Finer grids and angular quadrature weights would define different experiments. The pattern error here measures fidelity on the specified grid. It does not measure localization accuracy or detection probability.

## Reconstructing the random stream

[make_paths.m](make_paths.m) recreates the original order of random draws using base MATLAB. It first forms the communication subspace from a complex normal M × K matrix. Drawing this matrix consumes random variates. It next draws both user-link families followed by the two bridge paths. The released [numerical inputs](draws/summary.json) were generated independently with R2022b.

Each headerless CSV row contains a seed index, real then imaginary parts of the orthogonal columns in column-major order, 2K groups of eight numbers and a 12-number bridge record. An eight-number group contains two pairs of uniform angle draws, two real and two imaginary standard normals. The bridge uses two pairs of angles per tap. Within each M,K bank all methods, bounds, weights and power levels share the same draws. Changing M or K changes the number of initial Gaussian samples consumed. The 4 × 2 entries in the filenames refer to **four BS antennas and two users**, independent of the physical factorization of the array.

Twenty saved four-antenna, two-user initialization snapshots from the earlier branch supply an independent alignment check. Matching the branch-specific amplitude scale gives identical gains and orthogonal columns. All direction components agree within 4.45 × 10⁻¹⁶. The desired masks and array coordinates agree exactly. The 20 records provide evidence about stream order and geometry, with no assumption that a matching integer seed suffices across software libraries.

## Earlier MSE experiments

The earlier generator used a different scale, 10⁻⁶ receiver noise, a negative front-side convention and a threshold of 0.1 on unnormalized MSE. The power tables span 0 to 10 dBm in 2 dB increments. Three of the seven retained tables have only some finite rows. One early no-user-reflection mode sets the RIS–user taps to zero while leaving a sensing bridge available. These results are kept apart from weighted NMSE.

There is a simple check on the apparent zero-rate rows. In the earlier negative-front convention, both direct paths of both users are invisible at seeds 5 and 10 in the initial pose. At seed 10 the bridge is also blocked. This explains how a zero can be a physical outcome in a fixed pose. Zeros and missing entries are tracked separately. A distinct 140-run angle sweep has 26 returns at the 400-iteration limit and 26 MSE values above 0.1. The [coverage masks](historical.json) preserve the counts by angle.

## Interpreting the historical b = 0 case

The archived gain routine clips the cosine at zero before taking a power. MATLAB defines zero to the zeroth power as one, which enables both hemispheres at b = 0. For a fixed pair of coplanar arrays in this branch, targets at (azimuth, +elevation) and (azimuth, −elevation) give identical steering vectors. The bridge is common to the pair. If a desired unit sample and its undesired mirror share one normalized value t, their squared errors sum to

$$
(t-1)^2+t^2=2(t-1/2)^2+1/2.
$$

The two pairs in this mask and the desired energy of two give a fixed-array NMSE floor of 0.5 under that historical convention. All five first-100 means are compatible with this necessary bound. The paper’s explicit half-space model removes the mirror constraint. This is why the release includes both models and labels them separately.

For b = 2, the two visibility conventions agree after clipping. The initial diagnostics in the older scripts can also use a different sign than the subsequent optimization. Here the pose, the power constraint and the channel convention are identical in the initial score, every block update and final checks.

## 参数字段对照

复算配置见 [run.json](run.json) 的 `settings`。数组行号从 0 开始。下面每一列都可以在 [plan.py](plan.py) 的 `Point` 找到。横轴重复处复用完全相同的配置编号，避免将同一点当作两组独立实验。

| 配置列 | 历史加权 NMSE 分支 | 本次处理 |
|---|---|---|
| 1、2 | Mx，My | 基站平面两边阵元数。线阵使用 1 × M，不能换成 M × 1 再保留同一姿态 |
| 3 | K | 通信用户数。波束矩阵另外保留 M 列感知流 |
| 4 | pB，pR | 两端取同一指数。峰值功率增益按 2(b+1) 计算 |
| 5 | PB_dBm | 先用 10^((PB_dBm−30)/10) 换到瓦，初始化和后续迭代共享这一上限 |
| 6 | rho | 感知误差的权重。旧版未归一化 MSE 的门限不参与加权计算 |
| 7、8 | rotB_deg，rotR_deg | 每个欧拉角的对称范围。第八列 −1 专指物理移除 RIS，0 仍优化 36 个反射相位 |
| 9 | 历史方向图实现 | 0 执行公式 11 的正面条件。1 仅用于复核指数为零时旧实现的双面响应 |

针对同一批输入，图 8–10 的固定基站、固定 RIS 分支有以下归档均值。参数检查和绘图均保留更多有效数字。

| M | 历史效用 | 历史和速率 | 历史 NMSE |
|---:|---:|---:|---:|
| 4 | 5.58618 | 11.53622 | 0.595004 |
| 5 | 6.77364 | 12.75866 | 0.598502 |
| 6 | 8.08879 | 13.96698 | 0.587818 |
| 7 | 9.06925 | 14.94521 | 0.587596 |
| 8 | 9.70066 | 15.48844 | 0.578778 |

早期七张功率表按保存分组 6 到 12，分别只有 10/10、6/20、3/20、20/20、20/20、20/20 和 10/20 行具有六档完整读数。第 8 和 11 组的用户侧反射系数为零。早期另一张转角表在每个角度有 20 项，共 140 项。0°、15°、30°、45°、60°、75° 和 90° 下触及 400 次上限的数量依次为 4、5、4、3、3、4、3。报告保留这些覆盖率和偏差，固定样本数的新曲线单独运行。

## Which observations can be compared?

The archived table supplies 15 direct mean checks. The [earlier panel audit](../../strict/validation/rotatable-isac-20261229/curves/README.md) found 16 readings across Figs. 14–16 whose utility, rate and NMSE disagree beyond plot precision when associated by the legend. Retain those coordinates, then recompute all three new quantities from a common terminal design. The new simulation changes update rules and boundary handling. Its numerical deltas from the v2 readings describe different experiments and cannot be interpreted as pure solver gains.

For Fig. 17, the v2 vector paths contain 18, 22, 29 and 37 recorded markers. Individual marker weights cannot be recovered uniquely from shorter paths. The [new table](weights.csv) always uses all 37 stated weights. Its four RIS-assisted curves are compared in the rate–NMSE plane, without assigning guessed historical weights to the shorter paths.
