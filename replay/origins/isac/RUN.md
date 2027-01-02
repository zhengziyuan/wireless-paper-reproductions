# Reproduce the experiment

All commands start in this directory. Use CPython 3.12 with NumPy 2.3.5 and SciPy 1.18.1. The [offline requirements](../../requirements.txt) list both. Base MATLAB R2022b is sufficient for the independent checks. The public implementation does not require the original workspace or a commercial solver.

## Export the 16 figures

For the [combined study](../isac-kkt/receiving/final/README.md), the first command checks the published selections and reconstructions. The second re-solves the **last merge stage** and writes the 706 rows and 16 plots to a fresh directory. It uses the published earlier rounds and angular-limit results. Choose a directory that does not exist.

```sh
python -B ../isac-kkt/receiving/final/settle.py
python -B ../isac-kkt/receiving/final/settle.py --solve new-combined
```

For the **first joint selection** alone, use `python -B ../isac-kkt/joint_figures.py --output new-joint-figures` to redraw from records. The [input-only reconstruction](../isac-kkt/regeneration/README.md) recomputes the search through that first selection. Later [receiving-setting runs](../isac-kkt/receiving/README.md) have separate inputs and commands.

## Rebuild the earlier stages

```sh
python -B rescanned.py
python -B rescanned.py --output new-main-figures
```

These commands check the charts after the second comparison and write a new copy, respectively. The renderer uses [run.json](run.json) and the settings and selected source IDs from [the additional optimization](../isac-polish/README.md). It reads no paper ordinates. To check the first transfer alone, run `python -B revised.py`. To export just that earlier stage use `python -B revised.py --output first-transfer`. The rest of this chapter covers both budgets and historical comparisons.

## Check released results

```sh
python -B test_isac_origin.py
python -B test_isac_origin.py --deep
python -B comparison.py
python -B changes.py
python -B dual_timing.py
python -B figures.py
python -B sensitivity.py
python -B inspect_results.py
python -B coplanar.py
```

The first command checks the historical means, the seed fingerprints, every score-table entry, the additional controls and a distinct physical calculation on 450 representative states. The deeper check also verifies selection decisions for every seed, checks derivatives against centered differences and performs a short live optimization. The comparison command rebuilds the tables from numerical records. The changes command solves all 100,000 QT/MM update variants and verifies the ablation counts. The timing command compares the two dual solvers after identical eigendecompositions. Compare its numerical checks with [timing.json](timing.json). Runtime varies with hardware. The two figure commands in this block check 38 comparison charts and nine supplementary figures. Use the `settle.py` commands at the top for the 16 combined panels. Use `python -B figures.py --output new-charts` and `python -B sensitivity.py --output new-charts` to save new copies. The final two commands recompute the [diagnostics](inspection.json) from the numerical evidence and isolate the fixed-array projection check.

```matlab
q = native_review();
disp(q.peak)
[changes,err] = verify_beam();
disp(err)
selection = verify_sharing();
fixedParameters = verify_parameters();
```

MATLAB recomputes the first seed in every configuration, checks all 1,000 regenerated input rows across the ten matrix sizes and compares derivatives from explicit rotation matrices with the stored residual norms. This compact check covers the 450 public examples. The second routine independently solves 100,000 beam subproblems for the [common initial conditions](changes.json) and compares counts and changes with Python. The third routine rescales and compares all compatible sources, checks each of the 45,000 selected IDs and reproduces the selected means. The final routine independently verifies four fixed-state parameter conventions on the first channel in each of the 390 main settings. The [larger native checks](matlab.json) also evaluated all remaining states before compression. A repeated command using this sample set does not independently rerun the other seeds.

## Optimize a single setting

```sh
python -B plan.py
python -B experiments.py 42 --seeds 1 10 --exchange demo.mat
```

The first command lists every axis coordinate and its numerical IDs. ID 42 has two users, a 2 × 2 BS, a 6 × 6 RIS, b = 2, 30 dBm, ρ = 10 and ±90° mechanical bounds at both arrays. The second command runs two fresh designs and writes one new exchange file. Omit `--seeds` for the complete 100. In MATLAB, run

```matlab
q = verify_states('demo.mat');
disp(q.cases)
```

[experiments.py](experiments.py) prints the objective history and solver diagnostics. Remove `--exchange` if only the numerical summary is needed. The MAT file holds local beam matrices, phases, rotations and metrics. Keep individual design files locally.

## Rebuild a family or all 16 figures

```sh
python -B rebuild.py power2 new-power
python -B rebuild.py all new-study --mat
python -B rebuild_controls.py new-study new-controls --mat
python -B rebuild_controls.py new-study new-controls --check
```

The first three commands create their own output directories. The last checks the relationship of the two fresh study trees. The full run needs substantial time. Use a fresh directory for each run. The power, array, user, range and weight families also write their independent panel plots under `charts`. A single historical family writes mean tables. The full study writes all score tables, design transfers, compact witnesses and secondary controls. Optional MAT files contain terminal designs for a new MATLAB check. Pass a cell array of these file paths to `verify_states`. For comparable timing and repeatability, run single-threaded linear algebra. The archived input bytes are fixed across machines. Optimizer histories can differ across numerical libraries, especially at visibility and stopping thresholds.

| Family | Figures | Configuration IDs |
|---|---|---|
| power0 | 2, 4, 6 | 0–29 |
| power2 | 3, 5, 7 | 30–59 |
| array | 8–10 | 60–89 |
| users | 11–13 | 90–119 |
| range | 14–16 | 120–173 plus repeated directional points |
| weights | 17 | 174–389 plus repeated directional points |
| rear-power | Two-sided sensitivity alongside 2, 4, 6 | 390–419 |
| rear-array | Two-sided sensitivity alongside 8–10 | 420–449 |

Each regular point has six designs in order of the [plan](plan.py). In the weight sweep the published trade-off plot contains four RIS-present schemes. The two absent-RIS controls are also computed, and remain in [weights.csv](weights.csv). The range sweep instead follows its six displayed legend labels. The [machine-readable plan](run.json) gives every association, including exact repeats.

## Examine the additional controls

```sh
python -B matched.py 0 --seeds 1 5 10
python -B link_control.py 0 --seeds 1 5 10
python -B equal_bounds.py 0 --seeds 1 5 10
```

The first command varies the array size or number of users while **holding propagation paths common**. The second disables only the user-side reflected channel and leaves RIS-assisted sensing available. The third covers the [common-limit experiment](equal.json). Each has a separate zero-based index, defined in [matched.py](matched.py), [link_control.py](link_control.py) and [equal_bounds.py](equal_bounds.py). The input tables in [matched](matched/) use original setting IDs. [gates](gates/) and [equal](equal/) use zero-based indices for their own settings. The supplemental [draw table](matched.json) and [reflection comparison](gates.json) label both explicitly.

## Solver budgets and sampling

```sh
python -B frozen.py 42 --seeds 1 10
python -B budget.py frozen --id 42 --seeds 1 10
python -B budget.py longer --id 42 --seeds 1 10
python -B angular_grid.py
python -B angular_grid.py --full
```

The first two commands both use the scale frozen for a complete cycle. The first prints the utility at each block boundary. The second writes the control summary to the console. The third rebuilds the independent design from the same seeds before starting the tighter continuation. The last two commands verify the archived angular-integral arithmetic and recalculate the two dense quadratures. The latter is more expensive.

```sh
python -B budget.py all --output new-budgets
```

This last command repeats both supplementary experiments on their complete, predeclared lists with 100 realizations per setting. It creates CSV, JSON and MATLAB exchange files. The released data append an extra summary to each JSON file after comparing to the released primary solve. [budget.py](budget.py) provides the `summarize` routine used for that step. The two budget controls are separate from `rebuild.py all`, which produces the primary and alternate propagation data. To repeat the full supplementary study on your own resulting states, use `rebuild_controls.py` as shown above. It recomputes ordinary starts, controlled coefficients, the two budget controls, all missed-stop continuations and the parameter tables. The identities of missed stops follow that fresh run. Use `python -B rebuild_controls.py --check` to check the archived tables directly.

For matching release checks, keep a consistent sample list and batch size. The two-seed commands check the algorithm and the file interface. The archived experiments ran each 100-seed configuration together. A small floating-point difference in the batched operations may change a later search path. Use the public [state records](samples/) to test replay separately from optimization.

## Additional attribution and continuation checks

```sh
python -B attribution.py cold 6 --seeds 1 36
python -B attribution.py legacy 0 --seeds 1 36
python -B attribution.py legacy 5 --seeds 1 36
python -B restart.py
python -B restart.py --solve 42 --output new-extension
python -B adjustments.py
```

The first command removes the geometric candidate screen for the directional 30 dBm point. The next two hold the fixed-pose aperture, draw bank and block budgets constant and change the historical W coefficients together. The first restart command verifies the complete continuation table. The second optimizes all 100 examples in setting 42, then offers the same bounded extension only to its missed objective stops. The original rows remain available. Finally, the adjustments command recalculates the fixed-design evaluations on 390 released examples and checks the parameter and supplemental tables.

For complete per-setting reruns omit `--seeds`. The function `attribution.assess(family,index)` returns the CSV scores, diagnostics and MATLAB packet. Its supported indices are 0–16 for `cold` and 0–9 for `legacy`. Use `budget.export(new_path, [packet])` to write a fresh MATLAB exchange file for `verify_states`. The 390 primary ID values and the axis association are independent of the supplemental indices.

After obtaining the full primary state files with `rebuild.py all`, pass their paths to `python -B adjustments.py --states` to recalculate all fixed-design parameter scores. The script expects a full 100-seed primary state file and reports the unaltered and unit-tap scores plus the two-sided response at each of two gain normalizations. The precomputed results in [parameters.json](parameters.json) use IDs 0–389. Running every primary setting again can take substantial time.

## 从哪里开始

先执行上面的离线检查，再用编号 42 跑两个种子。若要复算整张图，可先用 `power2` 单独生成 3、5、7 三个子任务共用的数据。使用 `all` 时会重算整套主实验、共同信道对照、仅关闭用户反射的基线和双端共用角度上限的测试。按需新增输出目录。原始数据、重新求解和候选复用的含义见[方法说明](METHOD.md)。

每行的种子编号从 1 开始，设置编号从 0 开始。端点满足物理约束和优化达到停止条件是两项独立检查。复现实验时保留迭代触顶和线搜索停滞项，避免只汇总表现较好的返回值。
