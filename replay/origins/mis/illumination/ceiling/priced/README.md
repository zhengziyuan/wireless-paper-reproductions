# Interference-aware ceiling for the six-target sensing comparison

[中文推导与取整规则](DERIVATION.zh.md) · [Main controls](attained.csv) · [Original words](limits.csv) · [Assignment coverage](coverage.csv) · [Per-assignment bounds](bounds.json)

This is a supplementary analysis of the archived gain in Fig. 16 at six targets. Each receives a separate evaluation using all five competing echoes at its own offset. The two MIS phase maps stay fixed across offsets. The two-bit electronic surface may switch its entire word between target slots. SINRs are linear unless labeled dB.

**A feasible two-bit word per target beats every MIS control in the last previously unresolved setting.** In the planar comparison, the two achieved values are 20.7260 and 18.0247 dB. Reoptimizing the MIS could reduce the observed 2.7014 dB difference. The guaranteed advantage over the best possible MIS is at least 0.083619300 dB.

| Propagation | MIS feasible floor, dB | MIS global ceiling, dB | Two-bit feasible floor, dB |
|---|---:|---:|---:|
| Planar | 18.024656626 | 20.642407877 | 20.726027177 |
| 10 m phase only | 18.027042067 | 20.684493281 | 20.731824948 |
| 10 m phase and spreading | 18.028274992 | 20.696680970 | 20.729312815 |

Adding this case to the [earlier 19 forward and four reverse comparisons](../README.md) gives 20 two-bit wins and four MIS wins for each propagation model. The two reverse wins per gain are at one and two targets.

## Why the new bound helps

The [earlier comparison](../README.md) discarded interference when the assigned offsets were all different. Here a weighted subtraction of the five competing fields gives a necessary residual amplitude at each assigned offset by Hölder's inequality. The resulting directions have unequal cell amplitudes. The upper bound accounts for their shared aperture, repeated translations, angle-dependent cancellation, and interference simultaneously. If any two targets share an offset, the weaker target has SINR below one.

The calculation uses all 60,480 injections into the nine offsets. The planar geometry partitions them into 15,144 representatives by reversal and transposition. Both physical 10 m checks explicitly account for all four orientations. A single disk factor per cell transfers all six priced fields together. None of the arguments assumes geometric symmetry of the physical two-leg paths.

The complex prices are reproducible rounded suggestions from earlier continuous controls. Any fixed prices give valid necessary conditions. For the proof in `prove.py`, only the six two-bit commands in [archived-11.json](../../stops/archived-11.json) are needed as external numerical input. Their achieved values, the MIS optimization results, and old plot coordinates play no role. The 10 m rows in [limits.csv](limits.csv) keep these same hardware commands. These earlier commands already suffice to separate the bounds. [attained.csv](attained.csv) separately evaluates the final controls behind the main comparison.

## Reproduce offline

Use Python 3.12 and NumPy from this directory. Keep the parent [ceiling](../) modules and the command file above in their repository locations. For long runs, use one BLAS thread to avoid contention among many small matrix factorizations. In PowerShell, for example, set `$env:OPENBLAS_NUM_THREADS='1'` and `$env:MKL_NUM_THREADS='1'` before launching Python.

```sh
python prove.py
python prove.py list
python prove.py one 012356
python prove.py make new-results
python prove.py replay
python actual.py
python actual.py --write new-attained.csv
```

- The default quick check reads the per-assignment integer bounds and rebuilds `coverage.csv` and `limits.csv`, validates branch accounting and hashes, and runs [independent tests](crosscheck.py). It does not regenerate the full search.
- `list` shows the canonical six-offset sets. `one` works from the geometry and prices alone. It recomputes one set before printing its summary and digest.
- `make` computes all bounds from scratch, then evaluates the two-bit commands and writes the three data files to a **new** directory. Existing directories are refused.
- `replay` does the same computation in memory before checking all three stored files byte for byte after normalizing line endings. A different BLAS implementation may suggest different factors. Only integer re-evaluation decides the inequalities. A digest difference warrants comparing a fresh build with the record.
- `actual.py` reuses the checked assignment record and reconstructs the final hardware controls, then verifies [attained.csv](attained.csv). With `--write`, it produces that table at a new path. This additional comparison needs [the planar MIS commands](../../polish/group-6.json), [the planar words](../../search/part-060.json), [their final updates](../../last.json), [phase-only controls](../../distances/field-11.json), [spreading controls](../../distances/field-35.json), and [the last 10 m word updates](../../sphere-last.json). It never uses their stored objective values.

The first full calculation took four parts totaling about 125 s. Another complete run, including small checks, matched the three proof files in 119.47 s. The quick checks of the proof and the final hardware table took 3.40 s and 2.18 s respectively. Times are from one host. The [Chinese derivation](DERIVATION.zh.md) lists the run sizes, integer error allowances and coverage.

## Reading the record

- In [attained.csv](attained.csv), `mis_lower` and `ris2_lower` evaluate explicit commands. `mis_ceiling` covers all phases and offsets. `attained_dB_lo` and `attained_dB_hi` enclose the gap between the commands. `guaranteed_dB_floor` subtracts the global MIS ceiling from the feasible electronic result. Differences are enclosed before display rounding. The `held_` columns re-evaluate the final planar commands at the stated geometry. The six `offsets` digits follow target order. Each `words` character selects a final planar word (P) or a word for the new geometry (R).
- In [limits.csv](limits.csv), `transfer_upper` is a weighted field error. The next three upper bounds are in SINR units. `first_upper` uses a Fourier coefficient sum, `lift_upper` adds a quadratic phase lift, and `mis_upper` includes the reference-angle stage. `ris2_floor` rounds a feasible electronic control down. `gap_floor` subtracts the final upper bound from that floor.
- [coverage.csv](coverage.csv) stores weighted residual **amplitude** caps in units of $2^{-20}$. The offset digits are in increasing row-major order. Each digit of `witness_targets` identifies the target assigned to the corresponding offset at a largest reported cap. The six-digit identifiers may start with zero. Read them as strings.
- `pending` counts representatives sent to the sixth-root test. `grid` counts all their reference tuples. `conditional`, `disk`, `factor`, and `factor_192` count the successive work sets. `missed` counts tuples still above the requested cap at the end of this grid. `additional_grid` counts any higher-order tuples. `remaining` counts assignments whose final valid bound still exceeds the request. Any such bounds remain in the maximum.
- In [bounds.json](bounds.json), `sizes` counts orbits of size 1, 2, and 4. `bounds` follows the target permutations returned by [representatives](classes.py) in lexicographic order. Each SHA-256 digest covers the six zero-based target bytes followed by one four-byte big-endian upper amplitude integer for each representative. Early acceptance records the request or a tighter previously available cap. Equal caps do not imply equal physical optima.

This analysis concerns the stated echo model with no coherent combining between offsets, switching penalties, or channel uncertainty. The new field bound is a global exclusion test. It does not identify either device's exact optimum.

## 中文结论

图 16 的六目标存档系数下，最弱目标的平面线性 SINR 上界从 223.870570121 收紧到 115.942。即使沿用早期二比特指令，其可行下界仍有 117.693927421。同一指令带到两种 10 米传播模型后也都高于相应的 MIS 上界。这里补齐了上层分析中仅剩的一项排序。

主比较采用后续优化的指令。平面二比特的可行下界为 118.195983219，MIS 的可行下界为 63.454972849。两条具体指令相差约 2.7014 dB。对所有可能的 MIS 设计，平面、10 米仅相位、10 米相位加扩散三档分别能保证二比特至少领先 0.083619300、0.047331668、0.032631846 dB。上界与可行解之间仍有较大间隙。

`python prove.py` 读取记录做快速复核。`python prove.py replay` 从头重算全部 15,144 个代表和 81,274,752 组参考角，覆盖全部 60,480 个互异指派。另有解析界排除重复停点。`python actual.py` 回代主图所用的最终硬件指令，含分贝区间的向外取整。
