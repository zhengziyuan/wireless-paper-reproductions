# Concentrating a satellite beam on a hotspot

[图 10 三版对照](../../../fig10/README.md) · **图 10 的参数分两组。** 表 I 的 LoS 栏给出普通用户门限 −3 dB 和地面莱斯因子 20 dB。此前按正文通用值 +3 dB、0 dB 做的计算保留为较严门限的对照。 旧程序线性门限 0.5 与精确换算的 0.501187 有小幅差别。

**[图 2–9 和图 10 通用参数对照](INSTANT.md) · [100 W 参数与算法](CHANNELS.md) · [case 13](CASE13.md) · [保护与中断概率](RELIABILITY.md) · [更长迭代对照](continuation/README.md) · [相位筛选勘误](qrcontrast/README.md)**

图 10 有两个可以进一步量化的问题。单个热点用户的速率离模型最优还差多少？看[全相位上下界](theory/README.md)和[十组数值](theory/bounds/bounds.csv)。六个热点用户若都要得到数据，怎样分配波束与时间？看[逐人服务](fairness/README.md)和[切换一次的时间成本](fairness/switches/README.md)。这些扩展沿用 100 W 的几何参数，下面单列 25 W 的历史比较。

The 100 W general-setting calculations use a +3 dB statistical service test. For Table I’s −3 dB LoS setting, start with the [three-way comparison](../../../fig10/README.md). Use the links above to compare corrected rates and service constraints. The earlier 25 W study below uses its own power, gain and noise conventions.

## 历史结果与 25 W 对照

[Historical figures](HISTORY.md) · [Model and derivation](METHOD.md) · [Statistical designs](physical.csv) · [Numerical checks](checks.json) · [General-setting reconstruction](../../strict/validation/hotspot-fig10-grid-20261229) · [Instantaneous CSI](../../strict/validation/hotspot-instantaneous-20261229)

**热点卫星通信的核心问题**是如何把有限的卫星功率和地面反射单元集中到热点区域，同时让其他用户继续获得服务。这里将历史读数、原文参数重建和修正后的设计分开呈现。旧算法、完整起点、独立起点记录和未过阈值的结果仍在对应目录。

- **图 10 的历史读数**能核对 50/54 个点。其余包括 1 个偏差和 3 个缺失点。分母是否计入接收机噪声、保护用户间干扰及相位与波束是否来自同次更新，都会影响解释。
- **图 4 的历史记录**按物理布局与重复轨迹分组后，48 个可比较的均值中有 47 个落在读图区间。图 2、5、8、9 的可核部分以及缺项见[逐图说明](HISTORY.md)。
- **修正后的统计设计**显式计入全部干扰和单位噪声。每次先检查保护用户能否获得服务。33 个可行设置下，每个方法使用相同的 50 个起点编号，按二阶矩选波束，再在同一批 1,000 次信道上评估。AO 的实际平均和速率在 33 组中均高于直达对照。该比较只针对这些设置。

![Statistical objective and realized rates on a common protection target](corrected.svg)

## What the surface contributes

The transmitter has sixteen feeds serving sixteen terminals. A 25-element surface redirects power to the last one to six of them. The remaining receivers must meet an explicit signal-to-interference-plus-noise constraint. Only the hotspot sum rate enters the objective.

We alternate an active beam design with passive phase updates and compare it to a direct link and a two-stage construction. The revised solver eliminates the protected powers through an uplink problem and checks the physical downlink after reconstruction. An extra two-stage control aligns each candidate hotspot direction before solving for powers. This is inexpensive when there are only a few users.

| Profile on the recovered geometry | Ground Rician factor | Protected target | Admitted layouts |
|---|---:|---:|---:|
| `historical`, physical receiver calculation | 20 dB | 0.5 linear | 14/18 |
| `common`, calibrated without rate labels | 20 dB | 0.38744736 linear | 18/18 |
| `high`, stronger demand | 0 dB | +3 dB | 1/18 |

All use 25 W and unit noise. In the first profile the four excluded layouts have one through four hotspot users and a 0 dB satellite factor. The common threshold is the weakest certified level across all 18 layouts with 12.5 W reserved for the protected-only test. We then restore the 25 W budget. This is a separate sensitivity study. The high-demand case allows six hotspots at 20 dB. For one hotspot at 20 dB, even the protected-only power lower bound exceeds 25.16 W. [The certificates](admission.json) apply to the recovered coordinates, distinct from the [100 W general-setting model](../../strict/validation/hotspot-fig10-case13-20261229).

### One hotspot at 20 dB

The [historical comparison](HISTORY.md) recovers 3.65881, 7.54625 and 6.83960 bit/s/Hz for the three methods. The following table changes both the protected-user constraints and scoring. Read across rows to compare methods under that common definition. Subtracting a historical score from a corrected row would mix two different experiments.

| `historical` profile with the revised receiver model | Moment score | Mean of 1,000 rates | Standard error |
|---|---:|---:|---:|
| Direct | 9.93196 | 9.93222 | 0.00534 |
| Two-stage | 14.78259 | 14.79481 | 0.00681 |
| Alternating | 14.78259 | 14.79481 | 0.00681 |

For these channels the paired AO gain over the direct link is **4.86259 ± 0.00645 bit/s/Hz** (one standard error). The gain is positive in all 1,000 draws. Raw entries, including the five beam/phase pairs, are in [physical-historical-20.json](physical-historical-20.json).

At six hotspots and 20 dB under the common target, the original two-stage criterion gives a simulated mean of 10.62014, compared with 10.78835 for direct transmission and 15.81294 for AO. Adding steering-aligned candidates gives 15.81296. The augmented candidate set improves the paired mean by more than $10^{-4}$ in 28 of the 33 settings. A strong two-stage initialization can be competitive. The small residual differences do not establish a universal ranking.

### Service and reliability

![Fixed-surface scheduling and throughput trade-off](scheduled.svg)

All 165 selected sum-rate designs concentrate service on one hotspot terminal at a time. In the common six-user 20 dB case a single-user allocation attains a moment sum of 15.81071. With the same surface, rotating the active beam through six time slots gives **14.31088** in total, or about **2.38515 per user**. These equal-service rates assume no switching overhead.

A ratio of expected powers is an average constraint. In the one-user 20 dB example the worst individual protected-link outage with AO is 48.9%, even though every moment inequality passes. For systems requiring protection on each fading realization, use an instantaneous design or specify a probability-of-outage requirement. The CSV exposes individual, average and any-user outage summaries.

### Numerical evidence

The three main methods attempted 4,950 starts. Of them, 4,948 met the recorded stopping tests. In the common three-user 0 dB case two first-stage phase searches reached 5,000 iterations (zero-based starts 15 and 23). They remain in the [ledger](runs/entries-common-0-3.json) and were ineligible for selection. All 244 additional alignment candidates passed the active checks. Refinement passed both final block tests in 33/33 cases.

Python checks power, every protected link, covariance expansions, derivatives, winner selection and resampling. An independent MATLAB computation reconstructs the waves, recomputes admission bounds and evaluates all 165 designs on the same 165,000 channel trials. Maximum power discrepancy is below $6.34\times 10^{-11}$ W. The largest difference in the MC checks is below $10^{-13}$. The new numerical solver runs in Python. MATLAB independently evaluates its outputs. The earlier [journal study](../../strict/validation/hotspot-fig10-grid-20261229) has separate optimization results in both languages.

## Run offline

From this directory, with Python 3.12, NumPy and SciPy, run the checks below. The commands use the neighboring `strict` modules from the same repository. A new solution does not read a paper ordinate.

```sh
python -B test_statistical.py
python -B diagnostic.py
python -B audit.py
python -B plots.py
python -B reproduce.py --profile historical --users 1 --db 20
python -B reproduce.py --profile common --users 6 --db 20 --output new-six.json
python -B reproduce.py --profile high --users 1 --db 20
```

`reproduce.py` defaults to 50 starts. `--starts 3` is useful for a smoke test. On an excluded case it reports a lower bound. `--output` accepts a new file only. `one_stream.py` recomputes the historical diagonal diagnostic. `statistical.py` and `instant_history.py` aggregate saved values. The archived-data adapters are included for transparency. They require the original numerical arrays to repeat extraction. Every summary comparison above works with the public files alone.

In base MATLAB R2022b, run `r = check_corrected();` and `d = check_direct();` in this directory. The latter computes 63 restricted direct-link candidates by bisection. [METHOD.md](METHOD.md) specifies the power mapping, angle derivatives, starting distributions, stopping tolerances and paired channel generator.
