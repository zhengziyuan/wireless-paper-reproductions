# 复算指南 · Reproduction

[数值结果 / Results](README.md) · [推导](METHODS.zh.md) · [共享环境 / Environment](../../../../RUN.md)

所有命令从本目录运行，保留仓库的相对目录结构。需要 Python 3.12、NumPy、SciPy，原生复核另用 MATLAB。生成命令使用未占用的新路径。建议和共享环境一样将 BLAS 与 OpenMP 的线程数设为 1，比较靠近门槛的数值时保留版本信息。

PowerShell 环境可在本窗口先设置

~~~powershell
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
~~~

Run here, with the rest of the repository in place. The Python steps need NumPy and SciPy. No MATLAB is needed to repeat the optimization. MATLAB can independently check fields and physical decisions. Use a single thread for BLAS and OpenMP and start each command in a fresh Python process. Different chapters have modules of the same name. The published values are checked at the stated tolerances. Optimizer tie choices can differ across numerical stacks.

## 快速检查 · Short checks

~~~sh
python -B verify.py
matlab -batch "short_native()"
~~~

The first command recomputes the 39,000-row ledger, both sets of summaries, the plots and a deterministic physical subset. It also checks the completeness and tolerances of the distributed [MATLAB result](native.json). That last step reads evidence. The second command actually runs MATLAB on the standalone [compact input](sample/). It includes the original seven, difficult contacts, small and full improvements, a weak profile, controls and examples without a RIS. This purposeful sample has no prevalence interpretation. On the test machine Python took about 30 seconds for [154 starting samples](quick.json), including 130 adopted controls and 284 alternative linear comparisons at old or new centers. The [MATLAB R2022b check](sample/check.json) took about 17 seconds including startup.

Python 快检重建 39,000 条基准记录，对照两档汇总和九张图，再抽核真实控制、同侧判定、两档单轴试探和线性界。另检查 [MATLAB 数值摘要](native.json)及附表的一致性。快速 MATLAB 命令使用 [28 个输入](sample/)，重新传播并比较 79 条跨阶段记录。

## 完整计算 · Full Python replay

~~~sh
python -B verify.py --full
python -B redo.py fresh
python -B verify.py --root fresh
~~~

The full check revisits every archived starting row in the tested set and all selected controls. It recalculates the field, independent transmit-side scores, angular probes, linear decisions and local stops. It also rechecks the substituted components at all adopted controls and recalculates both alternative linear bounds on the same diagnostic subset as the short check. The [separate full bound comparison](why_guard.py) covers the rest.

The second command solves the additional optimization again. It reads the frozen **upstream** ledger and its original physical checkpoints, with no input from the stored additional optimization. It creates new first-pass rows, changes, complete accepted controls, post-step diagnostics, paired tables and figures. The seven earlier identities and scores are read only for the comparison table at the end.

The last command checks the newly produced files against their own physical inputs. For all regenerated endpoint checks, add `--full`. A new `--root` directory does not include or check the optional MATLAB and sensitivity comparisons.

To compare two runs, use (id, seed) in [selected.csv](selected.csv) and compare [settings.csv](settings.csv), [coordinates.csv](coordinates.csv) and [summary.json](summary.json) with their counterparts under the new directory. Compare decision counts first, then paired increments, side residuals and test margins. Tiny changes in singular-value decompositions or active faces can change a trial or trigger another attempt. A different floating-point path should be reported, even if both pass. An output directory is never resumed.

从零重算这里的附加试验，请运行 `python -B redo.py fresh`。起点取自原始已选控制和冻结信道。本命令不会读取本章新增的校正记录或新控制。下文三项补充检验使用发布的数值结果，可独立运行。完整物理检查与重新优化耗时见[同机重算](#replay-record)。

The individual stages also work separately.

~~~sh
python -B search.py one-slice --first 0 --stop 24
python -B second_pass.py retry-run
python -B residuals.py after-run
python -B simultaneous.py simultaneous-run
python -B small.py small-run
python -B report.py report-run
~~~

With no source argument, these commands consume the **released** upstream stage tables. The first command exercises a single slice, with the stop index excluded. It does not feed the subsequent commands. For a connected fresh computation use [redo.py](redo.py). It uses one Python process and pure function calls.

## 保护带与近门槛检验 · Guard sensitivity

~~~sh
python -B safety_margin.py measured-input
python -B safety_margin.py measured-output --after
python -B why_guard.py compared-bands
python -B components.py comparison-by-component
~~~

The first two commands regenerate the [measured power and exact-threshold probes](margins/) for the initial bank and every accepted update in the lower-threshold bank. The third recomputes [two alternative linear models](bounds/) at those same points. The guarded endpoints and their bounds are read from this chapter. The last command substitutes the final changes one axis, one angular vector, or one electronic control block at a time. It reconstructs [the component tables](parts/). Use `--first 0 --stop 24` with each script for a short check. The `before`, `main` and `lower` groups refer to 4,535 receiver draws each, with the 255 controls in a separate group. The full bounds CSVs store every original index once, followed by one line for each final and lower-threshold change. The same index and `source = 0` denote its original control.

`safety_margin.py` 重做高精度门槛及功率舍入检查。`why_guard.py` 比较原 E2 的行选取规则、补齐约束的无保护带模型和最终的带保护模型。`components.py` 将终态拆成单轴、全角和电子控制三类反事实对照。三项默认使用本目录存储的校正结果，独立于 `redo.py`。不将替代线性模型的预测作为实际候选。

## 输入来源与重建 · Upstream boundary

The question is whether a small additional move improves a particular already-selected control. Reproducing that question requires its original draw and terminal control. It does not require redoing earlier optimizations. [records.py](records.py) rebuilds the destination ledger at each invocation from [selected draws](../../selected/results/), [exchange decisions](../exchange/), [eight rounds](../rounds/) and [final decisions](../final/). [Public channel draws](../../../isac/draws/) and [model settings](../../../isac/run.json) complete the inputs.

The [starts](starts/) directory contains just the 3,097 required surface-enabled controls that were never subsequently promoted. If the [upstream selected-state replay](../../selected/README.md) has produced all 390 selected MAT files, rebuild this subset and the independent disabled-surface bank as follows. These two commands are optional checks on the checkpoint boundary. Both use the original choice labels. If a different upstream run changes those choices, its bank cannot be mixed with these archived labels.

~~~sh
python -B records.py ../../selected/new-choice-run fresh-starts
python -B ../active/positions.py --selected ../../selected/new-choice-run --output fresh-direct
~~~

Compare `fresh-starts` to [starts](starts/) and `fresh-direct/controls` to [active/controls](../active/controls/). The other transferred states are read from the earlier public candidate tables by their actual winning stage and label. The scalar power ratio is applied once to squared beam power.

## 原生重算 · Native reconstruction

~~~sh
python -B native.py --export controls-packet
matlab -batch "coupled_values('controls-packet','fresh-scores.mat')"
python -B native.py --read fresh-scores.mat
python -B sample_inputs.py controls-packet fresh-sample
~~~

The exchange contains beam and phase entries, Euler angles, setup indices, raw proposal angles and high-precision near-contact cosines. No claimed improvement or objective value is in the MAT inputs. MATLAB reads the common random draws and the setup table itself, drops inactive bridge paths before forming fields, computes the gradients, calls an [independent cone projection](../corners/independent/face_projection.m) and checks both coordinate distances. At tiny cosines the marked sign resolves the derivative on the selected side. Raw native signs and any probe-count differences are tracked separately. The final command reconstructs the standalone sample. After computing the native outputs, the following Python lines can also save a new [comparison](native.json) and a [record of discrepancies](native-details.csv).

~~~python
from pathlib import Path
from native import analyse, validate
from records import write_new
from angle_review import table, encode
stats, detail = analyse([Path('fresh-scores.mat')])
validate(stats)
out = {'native.json': encode(stats)}
if detail:
    out['native-details.csv'] = table(detail)
write_new(Path('fresh-comparison'), out)
~~~

Use `coupled_values('controls-packet','partial.mat',0,100)` and `python -B native.py --read partial.mat --first 0 --stop 100` for a contiguous subset. The full checker also accepts multiple MAT results in a single `--read` call when their intervals partition the test indices exactly. No private workspace or external software service is used.

## 数据索引 · Index and units

| Field | Meaning |
|---|---|
| `id` | Zero-based receiver setting, from 0 through 389. |
| `seed` | One-based draw within the same antenna/user family. |
| `index` | 0 through 4,534 for exceptions, then 255 deterministic controls. |
| `stage` | 0 for the first choice, 1 for exchange, 101–108 for receiver rounds, 201–204 for the final rounds. |
| `source` in the new update tables | 1 for initial correction, 2 for a second-pass winner, 3 for a better simultaneous step, 4 for the separate lower-threshold sensitivity. |
| `kind` in native data | 0 for frozen input, 1 for best admissible raw angle test, 2 for the first merged improved bank, 3 for a replacement in that bank, 4 for a smaller gain. |
| `method` | −1 marks no admissible angular trial, 0 adds angles, 1 uses the lifted normal, 2 solves the simultaneous constrained step. |
| `gain` | Actual trial utility minus freshly evaluated input utility. A negative value is retained. If no trial is admissible, both count and recorded gain are zero. |
| `lo, hi` | Bounds on the specified same-side linear score only. For the three open cases use `second/second.csv` as well. |
| `clear` in correction logs | Includes the material improvement threshold. In MATLAB it omits the gain test, and `kind = 1` receives no stopping decision. Power, angle box, step and modulus are checked separately. |
| `old_*, delta_*` | Frozen means and paired changes, based on 100 draws per setting. `*_se` denotes the sample standard error. |

A draw's final entry comes from the last applicable change. For `source` 1, 2, 3 and 4 the corresponding vectors are in [accepted](accepted/), [second/accepted](second/accepted/), [joint/accepted](joint/accepted/) and [small/accepted](small/accepted/). [selected.csv](selected.csv) contains the first three final categories only. Join it to [small/additional.csv](small/additional.csv) by **appending** rows to obtain the 1,843 changes under the smaller threshold. The first and joint banks may contain the same key. Use only its winning source when quoting outcomes.

In [the component comparison](parts/), `utility` is the total gain relative to the starting point. The first two axes control the panel normal. In that table `axis` is one-based in BS then RIS order, with 0 for no improving admissible axis. `beam`, `phase` and `angle_norm` are the scaled block lengths and `step` is their Euclidean combination.

The phase bank uses 36 unit-modulus entries when present. The serialized numeric control in the CSVs lists the real and imaginary parts of the row-major precoder, real and imaginary parts of the surface phases, then six Euler components in radians. A disabled surface has no physical contribution from its pose or unused phase entries. Raw MAT files are optional interchange artifacts.

## Replay record

On a single-threaded numerical stack, the [full physical check](verified.json) took about 230 seconds. It examined 4,790 inputs, 1,843 changed controls, and 26 earlier alternatives superseded in the last comparison. The maximum absolute differences against the separately programmed transmit-side calculation were $1.66\times10^{-11}$ in utility, $1.22\times10^{-13}$ in rate and $2.79\times10^{-14}$ in NMSE or less. Two ordinary residual values changed by more than $10^{-6}$ at near-zero cosines. Their pass/fail classifications stayed the same.

The [fresh calculation](replay.json) took about 269 seconds and regenerated 44 files, including all nine charts. All 44 matched the released files byte for byte on this machine. The [fresh-root verification](fresh.json) then checked the diagnostic sample in the newly generated directory without loading the optional comparison tables.

全量检查独立复评选定的 4,790 个输入，含 255 条对照，复评全部 1,843 个变化后的设计和 26 个随后被替换的候选。完整重算还从冻结的原始终点重新启动额外优化。44 份文件按字节一致，范围包括两档成对比较、进入补充方案的控制和九张 SVG 图。高精度余量、额外线性模型、分量替换和 MATLAB 核验单独运行，不计入这 44 份文件。

Lengths, counter checks, branch changes and maximum physical discrepancies refer to the stated test population. The local optimization imposes no extra service constraint. The only claim about the linear models is a bound for the explicitly rounded coefficients and radius.
