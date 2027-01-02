# Reusing an RIS phase when the budget increases

[Primary figures](../updated/README.md) · [Adjacent-budget trials](../updated/continuation.csv) · [Fresh solves and all six user SINRs](../updated/curves.csv)

**Only the minimum linear SINR across six users is shown.** Each plot covers all eight policies. The fresh designs in the [primary study](../updated/README.md) remain unchanged. Their six SINRs are checked against the minimum. The continuation ledger retains one minimum per trial, so the plots do not imply equal gains for individual users.

| Panel | Horizontal axis | Reused phase selected / trials | Largest gain | Method at the peak |
|---|---|---:|---:|---|
| [2](figure-02.svg) | Power per satellite, 0–15 dBW | 21 / 120 | 0.313956 | MR-S-TS at 14 dBW |
| [3](figure-03.svg) | Power per satellite, 0–18 dBW | 6 / 144 | 0.007066 | MR-S-TS at 16 dBW |
| [4](figure-04.svg) | Interference limit in noise units, 0.01–0.12 | 37 / 88 | 0.316755 | MR-S-TS at 0.12 |
| [5](figure-05.svg) | Interference limit in noise units, 0.01–0.12 | 20 / 88 | 0.109690 | MR-TTS-PA at 0.07 |

![Six-user minimum and gains as the interference limit increases](figure-04.svg)

## How to read the charts

The first point uses the fresh design. At each larger budget, [the original continuation experiment](../updated/continuation.py) takes the last selected phase, recomputes power for the new constraint, and checks every user's physical SINR. A carried phase can therefore come from several points earlier. If the trial exceeds the fresh minimum $s$ by more than $10^{-9}\max(1,s)$ it is retained. Direct-link controls repeat the solve without a surface. Each trial has a fixed-phase power certificate. The comparison offers no guarantee of globally optimal phases.

The left column uses a common vertical scale within each panel. Open circles denote the fresh minimum. The green line and small filled circles show the retained minimum. The orange chart magnifies the **difference in linear SINR** with a separate vertical scale for each policy. A dot identifies a selected trial even if its gain is too small to resolve as a bar. Opening an SVG directly exposes per-point values in the hover titles.

In Figure 4 the minimum at 0.12 goes from 9.170642 to 9.487397 for statistical matched beams with two-stage phase design. A local solve at a relaxed constraint can land on a different phase. Retaining a feasible competitor checks this sensitivity and costs additional power solves. Of 440 trials, 84 were retained.

## Offline check

Run `python -B plot_continuation.py` in this folder. It uses only the Python standard library. It checks 472 paired rows, axis settings, power and interference limits, prior phase IDs, trial certificates, selection decisions and the retained sequence. It then checks every plotted cell and compares the regenerated SVG bytes. Use `python -B plot_continuation.py --write new-plots` for a fresh copy in a new directory. This replot neither calls the optimizer nor changes either input table.

## 中文说明

**四幅图都只展示六名用户中最小的线性 SINR。** 主图的[原始数据表](../updated/curves.csv)有六名用户各自的数值，绘图时逐行核对最小值。[相邻预算表](../updated/continuation.csv)只保存重算后的最小值，无法据此恢复六条新曲线，也不能认为每名用户都提高了同样的量。

每个方案在横轴第一点使用原解。预算放宽时，拿上一次保留的相位，按新约束重新分配功率并复算六个用户的 SINR。若最小值相对本点独立求解有足够增益，就沿用这一相位。无 RIS 对照也按新预算重算功率。440 次额外候选中有 84 次入选。最大增益出现在[图 4](figure-04.svg)，当地面站干扰门限为噪声功率的 0.12 倍时，MR-S-TS 的最小 SINR 从 9.170642 升至 9.487397。

左列用统一纵轴展示独立求解和保留候选后的最小 SINR。右列用每行各自的刻度放大两者之差，橙点标出选用候选的预算点。功率证书只针对给定相位。这组结果属于追加求解后的对照，原始主图和两份台账都保留原值。

在本目录运行 `python -B plot_continuation.py` 即可离线复核全部配对记录和 SVG 文件。程序只读两份公开表，使用 Python 标准库，无需重跑数值优化。
