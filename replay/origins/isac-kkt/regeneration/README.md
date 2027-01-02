# Rebuilding the ISAC figures from the joint solver outputs

[Solver](../README.md) · [Rebuild script](rebuild.py) · [Base and transfer studies](../../isac-polish/RUN.md) · [Selected-state checks](../selected/README.md)

Start in **`replay/origins/isac-kkt`**, one directory above this file. Use the Python environment in [requirements.txt](../../../requirements.txt). The small check and the complete reconstruction from distributed records both run offline. They need no MATLAB installation or author files. Set the BLAS thread count to one for close comparisons across fresh solver runs.

**Scope.** Here the last output is the [first joint selection](../coordinates.csv) and its 16 charts. The [isolated run](independent/README.md) starts with 450 settings, performs destination refinement and the coupled search on the 390 front-side settings, and ends with 33,180 ordinary residual passes among 39,000 selected states. The [combined results](../receiving/final/README.md) include more optimization and 34,465 passes. Those later runs begin at explicitly saved controls, with distinct [replay instructions](../receiving/README.md).

[From the isolated run to the combined figures](combined/README.md) continues that same computation. The final audit recomputes the physical metrics from all 39,000 decisions.

## Small check

```sh
python -B -m regeneration.rebuild --smoke 42 43 45 46
```

This checks four settings on the same 100 channels. Each has a 2 × 2 BS, a 6 × 6 RIS, two users, 30 dBm, a directional exponent of 2 and a sensing weight of 10. They allow both rotations, BS rotation, RIS rotation or neither, respectively. Rotation limits of zero still permit reflecting phase changes. The fixed design can be used at all four settings. A design requiring free rotations cannot fill the fixed slot.

The incoming study is validated in full. Only the final candidate pool is restricted to these four IDs. The smoke test cannot reproduce the full study's winners when a better compatible design is available outside the subset. It writes nothing by default. With `--output small-check` the outputs are `smoke.csv`, `smoke-selection.csv` and `regeneration.json`. A single setting such as `--smoke 42` also works.

## Complete reconstruction using the released data

```sh
python -B -m regeneration.rebuild --output rebuilt --compare .
```

This reads the primary scores and the subsequent transfer study to reconstruct the initial state identifiers and metrics for 390 settings. It then reads the [joint solver records](../results/). The script verifies 100 rows per setting, numerical stopping conditions, transmit power, phase magnitudes, angle bounds and objective identities. It evaluates the provided complex input, terminal and selected states for seed 1 of every setting. For all 100 seeds it compares individual simulated values at the receiving power and weight.

The script checks the final assignments with an independent pass over the candidates. A full result includes the following files.

| File | Contents |
|---|---|
| `selection.csv` | One row per target setting. Columns `s1` through `s100` hold the winning local setting ID on each channel. |
| `settings.csv` | Previous, local and selected means, sample standard errors and paired changes. The stop counts describe the local search. |
| `witnesses.csv` | Metrics from the complex states for the first draw, before search, after search and after selection. |
| `coordinates.csv` | 706 plotted coordinates. Each rate, error and utility comes from the same winner on a draw. |
| `charts/joint-02.svg` through `charts/joint-17.svg` | The 16 first-selection plots, including four 37-weight curves in Figure 17. |
| `protocol.json`, `audit.json`, `regeneration.json` | Algorithm settings, local diagnostics, order checks, input hashes and the number of physical re-evaluations. Native MATLAB results belong to the original calculation and are never copied into a new report. |
| `differences.csv` | Optional comparison by setting. Changes are new values minus the specified reference. |

The comparison reads reference tables and charts **after** recomputing and writing the new results. `regeneration.json` reports the total number of changed source IDs, the largest absolute changes in the three means and all byte differences in the four numeric tables and 16 plots. Use `--exact` with `--compare` to make any such byte difference an error. Different numerical libraries can alter the last digits of a witness or select a different feasible solution. The original files remain unchanged.

## Fresh optimization from the public channel draws

These are separate, substantial computations. Use new output directories. Keep the standard solver settings throughout.

```sh
python -B -m regeneration.primary ../primary-run
python -B ../isac-polish/run_refinement.py study ../primary-run ../target-run --mat
python -B rolling.py ../primary-run ../target-run new-bank --start 0 --stop 390 --mat
python -B -m regeneration.rebuild --primary ../primary-run --extended ../target-run --source new-bank --check-mat --output fresh-joint
```

For this route the non-code inputs are the ten [channel tables and their hash manifest](../../isac/draws/) and the [joint search settings](../protocol.json). Keep the sibling Python source trees intact. No earlier solutions, article readings, published selections or figures are needed. To compare with the distributed gallery when it is present, append `--compare .` to the final command.

[The first command](primary.py) solves all 450 settings including the separate 60 rear-side controls, verifies the terminal states, and writes the scores, per-draw choices and MAT files needed by the second command. It also exports 16 first-stage `revised-*.svg` plots. This route deliberately omits comparisons with article readings and auxiliary controls unrelated to initializing the joint solve. The broader command `python -B ../isac/rebuild.py all ../primary-run --mat` also works with the complete checkout. It reads `isac/reference-v2.json` for historical comparison panels before exporting its choices.

The first two commands generate the complex matrices needed to initialize the joint solver. The third produces a JSON record and an optional MAT exchange per setting. The fourth consumes the files in place. It validates incoming IDs and scores using the supplied primary and transfer banks, leaving their directories intact. The MAT exchange uses SciPy. The `--check-mat` option recomputes the full local states, component powers where relevant, and all 39,000 selected physical states from the complex matrices. It can be omitted for the more compact check using the JSON files and the first-draw witnesses.

To try a smaller joint run after preparing the primary and transfer banks, use `--start 0 --stop 6` and a fresh local output folder. This solves IDs 42–47 inclusive as specified in [the work order](../checkpoint.py). Use that folder as `--source` and add `--smoke 42 43 44 45 46 47` to the reconstruction command. Omit `--compare` for this restricted test. The two no-RIS variants have their own physical model. They may exchange candidates with one another when bounds permit.

For a complete run split over disjoint intervals, repeat `--source` with one directory per interval. File numbers are actual setting IDs. Duplicate IDs and incomplete full banks are rejected. Keep the default 140-step cap. The compact record can verify whether exits and step counts are consistent with this policy. For a trajectory stopping early it cannot identify an unused cap. Keep `--primary` and `--extended` paired with the local run that consumed them.

For signed rotation perturbations on a newly generated contiguous bank run

```sh
python -B selected/grazing.py new-bank fresh-probes --selection fresh-joint
```

This command needs the complete set of `angular-*.mat` exchanges in `new-bank`. See [the probe descriptions](../selected/README.md).

## Interpretation

The pairing key includes the exact rectangular BS geometry, user count, directivity, visibility convention, presence of the RIS and the draw number. A given seed can consume different random variates when the number of antennas or users changes. The selection also checks that both angle boxes include the source box. There is no padding of smaller arrays, dropping of users or transfer between a fixed and an absent RIS.

Changing transmit power multiplies the complex beam by the square root of the power ratio. Desired and interfering stream powers scale by the power ratio. Receiver noise stays fixed. The profiled normalized pattern error remains invariant under this positive scaling. The target overlap guard is checked again. The script compares rate minus the destination weight times that error. The local design is considered first, other eligible IDs in increasing order. Only a strictly better utility replaces the incumbent.

The measurements and stop reasons of the original local solver remain in the result. A transferred design can have a different gradient in its receiving problem. `ordinary_residual_passes` in `regeneration.json` counts the selected states passing the physical first-order test among the stated number of physical re-evaluations. Only `--check-mat` covers every selected channel. These are feasible finite-budget comparisons. They provide no certificate of global optimality.

## 中文说明

从 `replay/origins/isac-kkt` 运行。第一条命令只在指定设置之间重选，用来检查入口。完整重建命令可直接使用仓库中的公开结果。要从公开信道重新优化到首次联合选择，依次运行四条完整命令，保留三个阶段生成的矩阵。后续接收档重算和限位合并另用分阶段保存的输入。第一条 `regeneration.primary` 直接生成求解所需文件，不读取论文坐标或以前的解。只有选择 `--compare .` 才需要已发布的首次联合选择图表。终端的 `--check-mat` 由 SciPy 读取矩阵，逐项重算全部 39,000 个本地终态和重选后的物理解。它不能替代 MATLAB 独立实现的复核。

发射功率改变时，有用信号和干扰功率一起缩放，噪声保持原值。仅在相同阵面、用户数、方向增益、反射面模型、同一个信道样本且角度范围兼容时复用。图 17 横轴为归一化方向图均方误差，向右递减，纵轴为和速率。权重决定曲线上各点的顺序。参考图只参与最后可选的差异检查。
