# Can a different random seed explain the rate gaps?

[Derivation](PROOF.md) · [All 180 comparisons](comparison.csv) · [Numerical report](report.json) · [Python coefficients](supports.json) · [MATLAB controls](native.json)

**在这里重建的信道模型下，即使放宽条件，仍有 58 个读数超过联合上界。** 计算允许全部热点用户共同接收，并把 100 W 功率全给他们，不再消耗功率去服务另外的用户。对每条曲线仍要求 1,000 个独立信道样本。若按这些假设重新抽样，全部 180 个完整均值同时不越过各自上界的概率至少为 95%。换用不同几何、单位或信道分布时需要重新计算。这个结论不能直接用于认定原论文有误。

![Thresholds for all methods at all 36 plotted settings](comparison.svg)

For the no-surface beam with six users and a 12 dB satellite factor, the largest permissible expected rate from this calculation is **9.829934 bit/s/Hz**. The joint 95% upper limit on a mean of 1,000 draws is **10.433750**. Figure 9 reads **19.350649** with a graphical allowance of **0.103896**. This baseline has no reflecting elements to tune. All seven displayed sizes share the same upper bound.

## Reading the counts

Each entry counts a reading whose lower edge exceeds the corresponding limit by more than 10⁻⁷ bit/s/Hz. The first limit is for the expectation. The other two apply to finite means over 1,000 independent channel realizations. The joint guarantee allows arbitrary dependence between curves.

| Chapter panel | Readings | Above the expectation bound | Above a pointwise 99% limit | Above the simultaneous 95% limit |
|---|---:|---:|---:|---:|
| 4a, users at 10 dB | 30 | 11 | 9 | 9 |
| 4b, users at 20 dB | 30 | 4 | 4 | 4 |
| 8a, six users | 45 | 13 | 12 | 10 |
| 8b, one user | 40 | 33 | 32 | 25 |
| 9, elements per subsurface | 35 | 15 | 13 | 10 |
| **All panels** | **180** | **76** | **70** | **58** |

The 58 joint exceedances comprise 31 no-surface readings, 13 random-phase readings, seven two-stage readings and seven from the last AO curve. The last curve in 8b repeats the AO20 label. Both AO budgets use the same upper bound over all phases. The six-user, 12 dB, 28,000-element setting is present in both 8a and 9. Counts refer to graph marks. There are 35 distinct physical settings.

## How this differs from a sample replay

The [fixed channel checks](../axes/README.md) use the actual reconstructed realizations and explicitly reject infeasible draws. This calculation drops all protected-user constraints, preserves the transmit-power cap and lets all hotspot receivers cooperate. This larger feasible set has a finite ceiling even on the original infeasible draws. Bounds in this folder say nothing about a survivor-only mean or a simulation which resamples failed channels. A reading below the ceiling is inconclusive.

The input is the [declared channel law](../configuration.json). Only its deterministic moments enter the calculation. No optimized beams, specific channel draws or chart values enter the choice of multipliers. The model assumes finite Rician terms on both hops. The ground factor 0 dB is linear one. Subsurface centers remain fixed at their reference geometry and the cascaded response scales by the area ratio.

## Repeat the calculation

With the [replay dependencies](../../../../README.md) installed, run from this directory.

```sh
python -B test_population.py
python -B population_report.py
python -B plot_evidence.py
```

The tests regenerate the supports and moments, check both miniature channel laws at 59,049 quadrature nodes each and recover all CSV and figure values. The observed moment error in these controls was below 4.1 × 10⁻¹⁴. A negative test perturbs a native rate and requires a discrepancy.

In a full checkout, run the following from the same directory in MATLAB. This uses the original geometry and independently recomputes all 324 bound values with the selected multipliers. The largest difference from Python was below 2.73 × 10⁻¹² bit/s/Hz.

```matlab
r = population_support();
disp(r.errors)
```

This analysis adds no optimizer trials. Neither statistical bound is a statement about the probability that a publication is correct.
