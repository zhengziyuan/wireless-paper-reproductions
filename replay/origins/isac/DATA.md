# Reading the numerical evidence

The experimental unit is a channel realization. Pair only equal seed indices within a shared propagation bank. A larger number of parameter settings gives more solves on the same channels. It does not by itself increase the independent sample size for a method comparison.

## Which figures to use

For the extended search budget, use the [combined Figures 2–17](../isac-kkt/receiving/final/README.md) and the corresponding [706 plot rows](../isac-kkt/receiving/final/coordinates.csv). The gallery opens the [first joint selection](../isac-kkt/README.md) for comparison. For Figure 3 at setting 42, mean utility progresses from 3.97942 for the independent joint solve to 6.69668 after the first reuse, 7.01776 for the first joint selection and 7.20461 for the combined design. All four values average the same 100 channels.

## First reuse budget

[revised.csv](revised.csv) contains 558 points across Figs. 2–16 and 148 across the four 37-point paths of Fig. 17. Columns `x` and `y` are in plotting units. In the first 15 figures `x` is a prescribed setting and its standard error is zero by definition. In the last figure `coordinate` holds the weight, `x` is mean NMSE and `y` is mean rate. The file includes the utility, rate and NMSE of each point, their standard errors, the number of changed selections and the subset that change transmit power. The `id` links to [run.json](run.json) and the per-seed [selections](selection/).

## Three scores on the same channel

| Column family | Question | Appropriate comparison |
|---|---|---|
| `block` | What does the revised alternating solver achieve in its own budget? | Same input, same geometry constraints |
| `joint` | How much does the joint improvement add? | Compare with the same `block` row. This is the independent joint baseline |
| `reuse` | Can a previously computed state with compatible bounds do better under this utility? | Same underlying channel, compatible feasibility set, explicit power and weight adjustment |

[panels.csv](panels.csv) contains 558 scalar associations for Figs. 2–16. The published coordinates are in `paper`. The reconstruction columns share the plotted coordinates and scheme names. They use the conventions in [PROVENANCE.md](PROVENANCE.md). The historical reference uses “no RIS” as a label for zero user-side taps. Here that label on the primary curves denotes physical absence. Use [gates.json](gates.json) and [equal.json](equal.json) for the tap-only results. [agreement.json](agreement.json) supplies reading tolerances, mean absolute differences and point counts in block, joint and reuse order.

[weights.csv](weights.csv) is the Fig. 17 sweep across all 37 stated weights. It also records the two surface-absent variants. [paired.csv](paired.csv) gives the mean joint-rotation minus baseline difference, its paired standard error, and counts strictly above and below a numerical tie band of ±10⁻⁸. A negative NMSE difference represents improved sensing fidelity. The rotation-range sweep has different labels and is handled in [equal.json](equal.json).

[statistics.json](statistics.json) contains means and standard errors on the 450 unique main-grid configurations. The last dimension uses utility, rate and NMSE in that order. `stops.main` covers IDs 0–389, `stops.rear` covers 390–449 and `stops.all` is their union. `median_upper` gives the median, ninetieth percentile and maximum residual for W, phase and rotation in order. The corresponding standard errors use sample variance across 100 channel indices, with the 99-degree-of-freedom correction.

## Raw score tables

The [score batches](scores/) have one row per configuration and channel. Columns `id` and `seed` use zero-based configuration IDs and one-based channel indices respectively. Batches contain up to 12 configurations. Every randomized comparison keeps all 100 finite-budget rows, including objective-stop misses, blocked links and exact zero rates.

| Columns | Interpretation |
|---|---|
| initial, seeded | Utility at the feasible orthogonal initialization and after trying the deterministic candidate set |
| outer, block_stop | Completed passes and the alternating objective stop indicator |
| w_calls, phase_calls, angle_calls | Trials of the beam majorizer, phase line search and orientation line search |
| phase_misses, angle_misses, restarts | Unsuccessful line searches by block and tangent direction restarts |
| block_rate, block_nmse | Terminal block-pass metrics before joint refinement |
| iterations, joint_stop, last | Joint steps, objective stop indicator and last relative gain |
| calls, misses, restricted | Joint trials, failed searches and retries with orientation held fixed |
| rate, nmse | Independent terminal sum rate in bit/s/Hz and normalized pattern mismatch |
| w_residual, phase_residual, rotation_residual | Projected or tangent diagnostics evaluated together at the final design |
| overlap | Dot product of the target mask with the 66 nonnegative sensing powers before normalization |
| power_error, modulus, box | Absolute error relative to full power in watts, largest unit-modulus error and positive angle-bound excess in radians |
| signal_1, signal_2, interference_1, interference_2 | Wanted power and interference without thermal noise. Stored for the two-user 2 × 2 BS configurations that share designs across powers |

An exit with `joint_stop=0` and `iterations=360` is counted at the cap. Earlier exits with the flag clear are stalls. No flag certifies first-order optimality. The beam residual is the Euclidean norm of the beam gradient after fitting a nonnegative power multiplier, multiplied by the square root of the power budget. The phase diagnostic is the root mean square of the 36 phase-angle derivatives. The rotation diagnostic is the norm of the gradient projected into the feasible cone of the six angle coordinates. See [model.py](model.py).

The primary per-realization rates, NMSEs, sensing overlaps and power-transfer components are stored with 17 significant decimal digits. The other continuous score-table fields use eight significant digits. Integer counters are exact. Earlier block utilities recomputed from compressed metrics can differ in the last digits from an unrounded trace. [selection](selection/) stores the selected configuration ID separately for each seed, with no transfer between channel indices.

In [effects.json](effects.json), the ordinary-start comparisons for the initial and alternating stages use a tie band of ±2 × 10⁻⁶ because they involve eight-digit fields. The initial difference uses the two identically compressed columns. Comparing an eight-digit starting score with a full-precision copy of the same score could otherwise produce a spurious tiny loss. The joint-stage comparisons retain the ±10⁻⁸ tie band.

## Supplementary records

| File or folder | Units and coverage |
|---|---|
| [run.json](run.json) | Settings, axes, recorded-state columns and optimizer budgets |
| [samples](samples/) | One predeclared seed-1 terminal example per main setting. Split complex arrays are real then imaginary, in row-major order. The full record follows `run.json` |
| [controls](controls/) | Bridge presence at the zero pose and terminal pose plus selected AO and joint histories. `positive` counts user-stream signal powers above 10⁻¹², `zero` counts zero total rates |
| [matched](matched/) | 48 new 100-channel configurations using matched paths. The two largest endpoints reuse primary computations. IDs refer to the original array or user axis |
| [gates](gates/) | 60 configurations with reflected user taps off and a sensing surface present. IDs 0–59 index [link_control.py](link_control.py) |
| [equal](equal/) | 17 non-repeated settings for the common half-width. IDs 0–16 index [equal_bounds.py](equal_bounds.py) |
| [budgets](budgets/) | 17 once-per-cycle scale experiments and 18 additional continuation experiments, 100 channels each. Filenames use primary setting IDs |
| [matlab.json](matlab.json) | Independent terminal checks. IDs 0–449 cover the main and two-sided experiments, 450–497 matched propagation, 500–559 tap-only, 600–616 equal widths, 700–716 once-per-cycle scaling, and 750–767 continuations |
| [checks](checks/) | 1,700 ordinary starts retaining the primary update routine and 1,000 fixed-pose old-versus-corrected coefficient trials |
| [restart](restart/) | Every one of the 2,149 missed primary stops, with the original seed, previous utility and prior step count |
| [matlab-extension.json](matlab-extension.json) | Independent checks of 4,849 extra terminals. IDs 800–816 denote ordinary starts, 820–829 coefficient controls and 1,000 plus the primary ID denotes a nonempty continuation subset |
| [parameters.json](parameters.json) | Fixed-design reevaluations at the earlier assumed per-path variance and with the two-sided b = 0 response. Includes the first seed and 100-seed means |
| [interventions.csv](interventions.csv) | 558 aligned scalar comparisons under the stated parameter and solver interventions |
| [effects.json](effects.json) | Groupwise mean errors, controlled updates and continuation outcomes without changing the principal tables |
| [coordinate-check.json](coordinate-check.json) | One terminal rotation at the numerical overlap guard and four trial-floor checks |
| [angular_grid.json](angular_grid.json) | Eight released first-channel terminal designs rescored on two solid-angle quadratures. These add no new optimizations |
| [inspection.json](inspection.json) | Diagnostic statistics regenerated by [inspect_results.py](inspect_results.py) |

Within the MATLAB tables `means` uses **rate, NMSE and utility**. Its order differs from the plotting tables. The eleven entries in `err` follow each group’s `keys` and use maximum absolute differences divided by max(1, magnitude of the Python quantity), calculated per realization before taking the maximum. The compact Python tests link these native means to all five supplementary tables as well as the main data.

## 中文速查

比较一条曲线时，先从 [panels.csv](panels.csv) 取图号、横坐标和方案，再用对应的 `id` 找逐信道数值。独立求解结果取 `joint`。查询同一信道换用另一可行设计后的表现取 `reuse`，用 [selection](selection/) 核查具体来源。天线数或用户数改变时，初始矩阵大小影响伪随机数消耗顺序，跨规模比较请同时查看 [matched.json](matched.json)。

每个指标的样本数为 100。不同方案、功率、权重、角度之间会复用相同信道，计算差值应逐种子配对。主表及常规对照包含 61,000 个求解终态。初值、历史系数和未过项补测另有 4,849 个终态。65,849 是累计复核的终态数，实际独立信道数须按同一个输入流和种子去重。原始表中 0 是合法结果，未通过停止判据的状态保留在均值中。波束、相位和旋转的可行性、目标变化停止、梯度残差是各自独立的检查。
