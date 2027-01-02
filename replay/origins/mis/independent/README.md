# Scheduled communication with a sliding second surface

[中文说明](README.md#中文说明) · [Methods](METHODS.md) · [Equal budget](pairs.csv) · [After correction](balanced.csv) · [Checks](summary.json)

This directory contains a second implementation of the communication study in Figures 7–11. It starts from dimensions, directions and its own phase draws in base MATLAB. All per-user offsets are enumerated at each scored state. Both layers keep one common set of phases. The method combines simultaneous phase updates, a convex user-weight problem and an active-set Newton correction.

The [configuration grid](../../../strict/validation/mis-communications-20261229/configurations.json) contains 758 rows. Each row is evaluated with both choices of axes. Removing repeated geometries, including those equivalent to a single stationary surface, gives 859 physical problems. One orientation is stored per physical problem, with columns corresponding to the cosine of the azimuth. The other orientation is obtained by transposing both layers. The two axis tables use the **same** optimization result whenever they refer to the same problem.

| Stored group | Problems | What it covers |
| --- | ---: | --- |
| `fixed` | 127 | Stationary controls for each first layer and each equal-total square |
| `users` | 75 | Two small examples and the user sweep in Figures 7, 8 and 11 |
| `splits` | 72 | Additional positive layer allocations in Figure 10 |
| `map` | 585 | Additional locations on the size maps of Figure 9 |

The separate 12-by-12 exploratory sweep in the parent study lies outside this grid.

## Results and limitations

Of 732 distinct movable designs, 729 beat the corresponding stationary optimization at the same first aperture. **723 also exceeded an analytical upper bound on every stationary phase choice for that aperture.** The margin threshold is $10^{-6}$ in linear SNR. The same 723 comparisons pass after targeted correction. The median ratio of the primary movable score to the stationary score is 1.875. This comparison adds hardware. In Figure 10 the more restrictive equal-total comparison has 72 genuinely movable allocations per axis, with repeated entries across the two axis interpretations. Of those, 57 beat the square stationary run and 49 exceeded its upper bound on each axis. Sliding therefore does not guarantee a gain under every split.

The primary study used 5,154,000 starts. It took about 3,419 seconds of measured wall time inside the single-threaded MATLAB segments on the test machine, excluding MATLAB startup and validation. Each stored state passed independent dense-field and power checks over 326,580 user and offset combinations in total. Among the 7,604 refined candidates, 7,407 met the two balance tolerances. The primary selection kept the strongest physical result in every case, yielding 829 passing winners out of 859. There were only two users with near ties between offsets under the stated threshold. One case placed positive aggregate weight on such users.

| Screening starts | 200 | 300 | 768 | 2,400 | 4,800 | 6,000 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Median movable peak / full screening peak | 94.19% | 95.05% | 97.11% | 99.54% | 100% | 100% |
| Movable cases reaching at least 99% of the full peak | 66 | 92 | 204 | 437 | 656 | 732 |
| Median resampled peak SD / full screening peak | 2.55% | 2.36% | 1.95% | 1.36% | 0.93% | 0.79% |

These values summarize screening before local refinement. The [budget table](budgets.csv) and [resampling law](METHODS.md) retain the separate mean, variance and peak diagnostics.

### Targeted correction

The 30 missed winners and eight passing controls were examined separately. A further 240 ordinary outer steps brought 19 of the 30 within tolerance. Extending that budget to 2,400 steps in total brought 29 within tolerance. The remaining case was `10x10-10x9-32`.

We then tested a [curvature-scaled local step](mis_metric.m) from the original phases on exactly the same cases. All 30 passed within 193 steps each under a 240-step cap, and the eight controls remained unchanged. For the remaining case above, the initial score was 19.094301. Ordinary continuation reached 19.102513. The curvature update reached 19.103363 in 28 steps. Across all 30 states the median gain over the primary solution was 0.190% and the largest was 3.793%. Per-step work differs because the curvature update uses a dense eigendecomposition.

Use [pairs.csv](pairs.csv) for the original budget comparison. The later [balanced.csv](balanced.csv) applies the correction only to primary misses. It passes the same two tests at all 859 designs. The respective maximum angular norm and weighted slack are $9.98\times10^{-6}$ and $6.49\times10^{-7}$. These are finite-budget, selected-schedule first-order results. Global optimality of the movable design remains open.

## Run a design

In MATLAB R2022b or compatible base MATLAB, set this directory as the current folder. A single design can be run without any saved data.

```matlab
q = mis_case('8x8-4x4-8');
disp([q.score, q.screening.fixed, q.certificate.gradient, q.certificate.slack])
disp(q.certificate.schedule.')
```

This example jointly optimizes an 8-by-8 panel and a 4-by-4 sliding layer serving eight directions. A stationary run is done first so that its phases and an all-one second layer can enter the shortlist. Use `mis_case('8x8-0x0-8')` for that control alone. Inputs use rows, columns and number of users in that order. A zero or complete overlap in the manifest is mapped to a single surface before solving.

```matlab
keys = mis_keys();
part = mis_segment('map', 0, 3);
disp(part.rows{1}.code)
```

The half-open range above recomputes the first three map settings. The four full ranges are `[0,127)`, `[0,75)`, `[0,72)`, and `[0,585)` in table order. The routine returns structures in memory and reads its stationary controls from the [state files](states/fixed-000-097.json). To rebuild a particular case and its control from scratch, pass a key from `keys` to `mis_case`. A private random stream is recreated from the geometry, so sharding the work leaves the seed unchanged. Repeating a nonconvex trajectory across different math libraries can still produce differences. The released calculations used a single MATLAB computational thread.

## Verify the stored results

```matlab
addpath('..')
check = check_independent();
disp(check)
```

The [independent check](check_independent.m) rebuilds the full apertures using [the shared direct evaluator](../check_communication.m). It also checks the stationary energy bounds and four derivative probes per geometry. Use `check_independent([], true)` to repeat two designs from their seeds.

To repeat the curvature correction, use `metric = mis_metric_study();`. The call reads the follow-up case names and independently restarts from the primary phase and weight arrays. In Python, `from mis_audit import balanced` gives access to `balanced()`, a dictionary of all 859 phase designs after conditional correction.

The separate NumPy audit uses Python 3.12 and NumPy. It reads local files only. Run the following from this directory.

```sh
python mis_audit.py
python mis_upper.py
python -m unittest test_independent
```

The first command reconstructs every power, chosen offset, weighted derivative, screening budget and paired allocation. The second redoes the user and cell weight search for the stationary upper bounds. The audit assesses the witnesses in the original cell space. Eigenvalue ties can lead new searches to different witnesses. Each one must independently satisfy the same matrix inequality. The tests include a closed-form coherent two-cell example, a shifted null, deliberate invalid records, axis and budget controls and the complete bank.

## What the files report

| File or field | Interpretation |
| --- | --- |
| [options.json](options.json) | Declared search budget, common to all geometries |
| `states/` | One physical state for every distinct code. Complex entries are real and imaginary pairs in row-major order |
| [metric/cases.json](metric/cases.json) | Additional curvature-based checks from the original phases and multipliers |
| [pairs.csv](pairs.csv) | 1,516 allocation and axis combinations. `case` names the actual geometry in canonical coordinates |
| [budgets.csv](budgets.csv) | Six nested screening levels for each case. The final two columns estimate the distribution of a peak under within-class resampling |
| [fixed-bounds.json](fixed-bounds.json) | Stationary upper bounds and the weights that make each bound independently checkable |
| [summary.json](summary.json) | Coverage, stop reasons, failures, exact scan counts, budget sensitivity and largest numerical errors |
| [findings.json](findings.json) | Physical comparisons, budget effects and longer-run diagnostics by group and axis |
| [native.json](native.json) | Independent MATLAB checks of fields, derivatives, curvature, stationary bounds and reproducibility |
| `screening` | Linear SNR at the best iterate of each start, summarized over the pool. The trajectory mean uses the current iterate |
| `refinement` | One row for every attempted endpoint, including unsuccessful tests. Start indices begin at zero. The stationary candidate has index −1 |
| `certificate` | Angular derivative norm, active-user slack, weights and scheduled offsets counted from zero |

The physical SNR fields use linear units. `first` within a refinement and `first` and `last` within its certificate use the normalized squared field $K|h|^2/M^2$. At the top level, `first` is the two-dimensional first-panel shape. The phase vectors remain fixed across all users. A displacement index advances along columns before moving to the next row.

The paired table distinguishes `same_base`, the stationary score with the same first layer, from `size_base`, the stationary score at the same total cell count in Figure 10. In the other figures these columns coincide. Figure 9 uses `same_ratio`. Figures 10 and 11 use `score`. For Figures 7 and 8 the stored phases also allow full angle sweeps in the parent evaluator. `above_same` and `above_size` require a margin of more than $10^{-6}$ over the corresponding **stationary upper bound**. A zero flag leaves the comparison with an ideal stationary solution unresolved.

The summary's dense audit reports maximum errors in the order per-user SNR, worst SNR, selected offset, normalized objective, angular norm, slack, common-phase invariance and unit magnitude. The scheduled first-order diagnostic concerns the selected offsets. The strongest feasible score is retained even when that diagnostic fails.

## 中文说明

这套 MATLAB 程序独立求解图 7 至图 11 的通信问题。两层超表面在所有用户之间共用一组相位，调度时为每个用户分别选择移动层的位置。每次比较候选解都遍历全部可用位移，按最弱用户的线性信噪比选优。整个过程只用几何、入射与出射方向、预设预算以及独立的随机流。

[配置表](../../../strict/validation/mis-communications-20261229/configurations.json) 的 758 行各核算两种坐标解释。按物理问题去重后，共有 859 组，含 127 组固定阵面。若移动层为空，或与第一层完全重合且仅有一个位置，两层乘积可以由一层实现，直接复用对应的固定结果。结果文件默认列方向取方位角余弦，行方向取正弦。另一种坐标解释会同时转置两层。单行阵面上，正负方位角形成相同的阵列响应，可合并求解，再恢复完整用户向量。

**主要结果**　在 732 个不同的可移动配置中，729 个优于相同第一层的固定优化结果，723 个还超过了同一固定阵面任意相位可达到的谱上界。后一个比较直接检验模型中的可行增益，额外移动层带来的硬件成本仍需单独考虑。若限定相同总单元数，图 10 每种坐标解释下有 72 条可移动记录，其中 57 条优于固定方阵的求解结果，49 条超过该固定方阵的上界。因而不能把优势外推到任意单元分配。

**复跑单例**　在 MATLAB R2022b 中进入本目录，运行 `q = mis_case('8x8-4x4-8')`，即可从头求解 8 行 8 列的第一层、4 行 4 列的移动层和 8 位用户。查看 `q.score`、`q.screening.fixed` 和 `q.certificate` 可得到最终信噪比、固定对照和一阶平衡诊断。运行 `addpath('..')`、`check_independent([], true)` 可检查整套结果，并从头复算两个例子。Python 3.12 与 NumPy 环境下，`python mis_audit.py` 可用独立的稠密阵面公式复核全部结果，`python mis_upper.py` 可重新搜索固定阵面上界，`python -m unittest test_independent` 可执行回归测试。

**算法与预算**　每个物理问题从 6,000 个初值出发，进行 24 步带动量的相位筛选。保留每个初值沿途的最高分，选出前 8 名局部精修。移动面另加一项固定阵面的相位和全一移动层作为可行起点。每项精修最多进行 240 次外层更新，每次凸权重子问题最多迭代 48 次。接近平衡时，还可用至多 5 次牛顿线性求解校正活跃用户的功率与梯度。两种语言的优化器搜索策略和随机起点不同，因此只对齐物理问题与同一组相位下的评价。算法推导、停止条件和失败记录口径见 [METHODS.md](METHODS.md)。

**如何读表**　[逐点配对表](pairs.csv) 中，图 9 的增益使用 `same_ratio`，以相同第一层的固定阵面为分母。图 10 还要比较 `size_base`，其固定方阵的单元总数等于两层之和。图 11 的 `score` 为线性信噪比。表中 `above_same` 与 `above_size` 等于 1 时，当前可行解在相应模型中超过了固定阵面的全相位谱上界，留出了 $10^{-6}$ 的数值裕量。等于 0 时，单凭该界无法判断能否胜过最优固定相位。

**随机性与收敛**　[预算表](budgets.csv) 按同一批初值的前 200、300、768、2,400、4,800 和 6,000 项统计筛选峰值、均值和样本方差。末两列根据已有样本分层重采样的分布，估计重复取最大值时的均值和标准差。这个估计受现有样本范围限制，无法替代新种子的独立实验。精修后按真实目标选优，所有候选的停止原因和残差均保留在 `states/`。一阶诊断固定了最终选中的位移，位置并列时要结合其他活跃位置解读。通过诊断也不能保证全局最优。

**收敛修正**　主表保留等预算下的全部结果，859 个优胜解中有 829 个通过一阶诊断。对其余 30 个，原方法再加 240 步有 19 个通过，最多增加 2,400 步后有 29 个通过。之后在相同的原始起点试验绝对海森矩阵缩放，30 个均在 193 步内通过，另 8 个对照保持不变。30 个问题的目标增幅中位数为 0.190%，最大为 3.793%。[修正表](balanced.csv) 保留其余 829 个原解，单独标明了使用额外计算的口径。运行 `metric = mis_metric_study();` 可重做这项检查。Python 的 `mis_audit.balanced()` 可读取完整修正后的相位与位移。

## Longer local runs

A separate [continuation study](continued/cases.json) starts from every selected endpoint missing either balance tolerance, plus the first and last passing case in each group in manifest order. [The driver](mis_continuations.m) uses no new phase starts. Each checkpoint resets the trust parameter and user weights while carrying the previous phase vector forward. The added outer budgets are 240, 720 and 1,440, and the follow-up stops at the first checkpoint with a passing balance diagnostic. A checkpoint can end earlier by the standard stopping rules. These results leave the original equal-budget table intact. Run `follow = mis_continuations();` to repeat the follow-up.

**额外迭代检查**　对所有未达到一阶诊断阈值的优胜解，另取每组按清单排序后通过诊断的首尾两个对照，从已存相位继续优化。三个检查点依次最多增加 240、720、1,440 个外层步骤，达到诊断阈值后停止。每个检查点重置用户权重和步长控制参数，不增加随机初值。[补充记录](continued/cases.json) 与原始等预算主表分开保存，可通过 `follow = mis_continuations();` 复算。
