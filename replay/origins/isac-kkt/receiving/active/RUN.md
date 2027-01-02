# Replaying the direct-channel checks

[中文结论与方法](README.md) · [Channel inputs](../../../isac/draws/) · [Selected-state bank](../../selected/README.md) · [Supplemental output](comparison.csv)

The 65 rotating BS configurations without a RIS cover 6,500 accepted controls. Rebuilding the aperture with just the user paths and the illumination grid removes six spurious switch counts. The scores, pass/fail decisions and best prescribed gains stay unchanged. An extra rotation start can still help. The matched old-mask comparison gives no systematic benefit from removing the unused directions alone. The supplemental solutions are separate from the main figures.

## Check the bundled data

Work in this directory with the [repository Python environment](../../../../RUN.md). Use one BLAS thread for close numerical comparisons. No MATLAB exchange files or network access are required for the Python checks.

```sh
python -B positions.py
python -B self_test.py
```

The first command re-evaluates the physical scores from the supplied beam checkpoints. The second also reruns the aperture checks, the interval scoring, and the measurement of every supplied endpoint. It checks the two cone calculations, finite probes, chart coordinates, paired accounting and recorded MATLAB summaries. It does not rerun the extra joint optimization. File comparisons in the full regression use exact text. A different numerical stack can change low digits or select a different branch near a threshold.

In MATLAB R2022b, the native entry points need only the public settings, draw files and local CSVs.

```matlab
accepted = check_active();
additional = check_starts();
```

Both accept zero-based setting ranges with an exclusive upper endpoint. For example, `check_active(0,3)` evaluates setting 2. The full native summaries [accepted](native-0-390.json) and [additional](paired-0-390.json) repeat the smaller validation ranges. Count each sample only once. In `per_arm` the rows are `band`, `neighbor`, `legacy` and `physical`. Columns count runs, side/probe passes, improvements over $10^{-7}$, retained improvements, retention disputes, nominal guard violations, retained guard violations and side/probe disputes. In `conflicts` the first five columns identify setting, seed, arm number, retention flag and one-based probe, with zero denoting the unperturbed pose.

## Re-solve the extra starts

Use new output directories. The rank comparison never reads plotted values.

```sh
python -B audit_direct.py --output fresh-check
python -B obstruction.py --output fresh-zeros
python -B follow.py --output fresh-solves
python -B outcomes.py --endpoints fresh-solves --output fresh-tables
```

The commands use the published controls and recorded zero locations by default. To feed the newly generated zero list into the solver, put the `controls/` folder alongside `fresh-zeros/tests/` and add `--inputs fresh-zeros` to both `follow.py` and `outcomes.py`. For a short solver trial use `--first 0 --stop 3` on `follow.py`. The full table command requires all ten binary-mask settings. Each arm can make up to 140 joint updates per available start. `outcomes.py` independently recomputes the zero and interval seeds and checks the physical control for every trial endpoint before applying the retention rule.

The upstream [joint study](../../README.md) and [selection step](../../selected/README.md) can generate `selected-*.mat` files. With the same preceding solutions, `python -B positions.py --selected path-to-selection --output recovered` reconstructs the CSVs by applying the published receiving, transfer and final replacement records. This is a replay of the accepted controls. Different upstream labels or different local solutions require consistent replacement records.

## 数据列

- `controls/bs-*.csv` 按信道编号排列。`stage` 为 0 表示最初选择，1 为接收端改选，100 加轮次为后续迁移，200 加轮次为最终合并。`source` 与 `ratio` 记录来源和目的功率比。文件中的波束已按目的瓦数缩放，实部和虚部分块，各块按行展开，不能再乘功率比。`x,y,z` 为弧度。
- `tests/bs-*.csv` 中 `T1,T2` 是两个目标方向的功率，`A` 是二者之和，`B` 为全图样功率向量的平方范数。`w, rotation, ordinary` 是数字、转角和普通残差。`branch, slack, side` 对应角梯度拟合残差、松弛代价和同侧综合量。`fit, charge` 由独立锥投影得到。`old_` 表示包含未连接路径的对照。
- `moved, valid, switch, guard, weak, retired` 都用 12 位整数编码。低 6 位依次是微扰 $+x,-x,+y,-y,+z,-z$，高 6 位为角度 $0.01^\circ$ 的相同顺序。`best_axis` 从 0 起算，−1 表示没有正收益。`tests/walls-*.csv` 的 `axis` 从 1 开始。
- `results/` 保存所有独立重启的实际控制。`exit` 为 0、1、2、3 分别对应普通残差达到阈值、找不到可接受步、迭代用尽和终态舍入复评有差异。`clear` 是同侧与两尺度试探通过，`independent` 为独立投影通过，`safe` 为近门限项完成高精度筛查后的安全标识。只有 `promote=1` 才按该行替换原解。`comparison.csv` 的增量按每个设置的 100 个配对样本计算。`paired.csv` 的差一律为 `a` 减 `b`。
