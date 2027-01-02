# Reading the original experiments

**图 10 的来源。** 存档中的两项统计参数与期刊表 I 的 LoS 栏接近。下文保留原有数值、缺失点和程序局限。按 −3 dB、20 dB 重新设计的结果见[图 10 三版对照](../../../fig10/README.md)。

The question here is how the older programs and numerical histories relate to the plotted data. [The physical study](METHOD.md) asks a different question about what can be achieved with explicit interference and receiver noise. Both use the recovered geometry. Neither uses a plotted rate as an input to its optimizer.

## Figure 10 · Statistical CSI

![Historical numerical returns and digitized rates](historical.svg)

The archive contained 17 relevant scripts and 38 distinct numerical files for this investigation. We read named numeric variables. No archived program, serialized object or plotting callback was run. The release contains the simulation coordinates, configuration fingerprints, selected columns and computed summaries. It omits the source workspaces and original graphics.

| Series | What was available | Within the independent reading interval |
|---|---|---:|
| Direct | New solution with one served hotspot in each layout and the historical diagonal condition | 18/18 |
| Two-stage | All terminal vectors, including eight cases with a separate single-factor run | 18/18 |
| Alternating | Terminal vectors for five of six user counts | 14/15 |
| Entire figure | 51 numerical comparisons for 54 readings | 50/54 |

For the two surface methods we compare the **largest final entry across 50 starts**. No intermediate maximum enters the comparison. Where there are two versions we give the separate single-factor run priority, independently of the readout. [All 41 records](records.json) retain both terminal columns and the two versions. The [table](statistical.csv) includes the mean and median so a best-of-50 result cannot be confused with a channel average. Consecutive saved final columns satisfy an endpoint change check on all records. This does not establish stationarity of each block.

At three hotspots and 0 dB the alternating result differs by 0.23439 bit/s/Hz. For five hotspots a scalar counter of 50 survived without the required AO rates. All three cells stay empty. [The plotted values](../../strict/validation/hotspot-fig10-grid-20261229/ieee-fig10-readings.json) have a finite reading precision. Agreement is assessed against the interval of each point.

### Case 13 · one hotspot, 15 protected receivers and 20 dB on the satellite link

| Method | Read from the journal figure | Historical scale (bit/s/Hz) |
|---|---:|---:|
| No RIS | 3.658725 | 3.658807 |
| Two-stage | 7.546198 | 7.546246 |
| Alternating | 6.839736 | 6.839598 |

The later statistical files use 25 W, a ground Rician power ratio of 100, cascade power 0.04 and a linear protection parameter of 0.5. The 20 dB ground factor and ≈ −3.0103 dB threshold match the LoS entries in Table I to rounding. The [LoS comparison](../../../fig10/README.md) uses −3 dB exactly for the revised designs. The [earlier comparison](../../strict/validation/hotspot-fig10-grid-20261229) uses the general +3 dB protection and 0 dB ground factor. The direct-link signal-to-noise normalization has an important cancellation. In common units, `25 × 10⁶ / (500 × 10⁶) = 100 × 10⁵ / (200 × 10⁶) = 0.05`. This equality by itself says nothing about the equality of coordinates, thresholds or fading laws.

The later statistical files also reused a fixed list of direct power gains after reordering terminals. At the same first-hotspot position (8000, 10, −5) m, the three-hotspot file assigns terminal 14 a gain of 7.06212610 and the six-hotspot file assigns terminal 11 a gain of 3.28534519. These are one-based labels. This difference does not follow from terminal coordinates alone. The 25 W archive preserves that assignment. The 100 W reconstruction computes distance and off-axis angle for each terminal. See the [receiver checks](identifiers.md).

One archived alternating script also multiplied a random complex voltage by a power gain directly. With unit-variance draws the voltage factor should be the square root of the power gain. Its later analytical covariance calculation still used power units and did not consume those random arrays. This is a problem if those arrays are reused for sampling. It does not show that the plotted analytical power was squared twice.

### Three separate checks on the saved beams

1. **Rate convention.** The optimization and stored SINR use unit noise. The reported rate in the later records uses signal over interference alone. In the S08 checkpoint the saved beam and its moment matrix give 7.546246 under that convention, and about 7.20917 with unit noise. The minimum protected ratio computed with all interfering beams is 0.20045. This checkpoint has the next phase vector and an earlier active solution. It cannot be used as a synchronized final phase/beam pair. Ten such mixed checkpoints are marked by `same_phase=false`.
2. **Matrix factor.** In the early S02–S07 branch the surface channel law and factor order differ. For `R = L Lᴴ` a received power is `||Lᴴ w||²`. For `R = Uᴴ U` it is `||U w||²`. Reusing the first multiplication with an upper factor can change the objective. The old order is evaluated in the native cross-check. We use direct quadratic forms or the consistent square root for new calculations.
3. **Protected links.** With the archived diagonal constraint and ground-reflected links disabled for protected users, the recovered inequality for beam `i` has the form

$$
(1+\beta/\gamma)|h_i^H w_i|^2
\ge 2\beta P + (1+1/\gamma)\|w_i\|^2 + (1+\beta)/\mu_i .
$$

Here $h_i$ is the line-of-sight vector, $\beta$ the satellite Rician power ratio and $\mu_i$ the direct gain normalized by noise. This expression does not evaluate the spatial interference from the other transmitted beams. A saved feasible diagonal residual can coexist with a physical SINR below target. The eleven later numerical states reproduce the SIR convention and all eleven give a physical minimum below 0.5. The [per-state table](statistical.json) keeps these two measurements separate.

### Recomputing the direct control

For a single scheduled hotspot, let $R$ be its signal covariance and $c$ its largest eigenvalue. Its beam can use the principal direction with the remaining power. Write the protected inequalities as $w_i^H Q_i w_i \ge b_i$. At trial SINR $t$, the least cost for each protected stream is

$$
\min_{w_i} w_i^H(c I+tR)w_i =
\frac{b_i}{\lambda_{\max}(Q_i,c I+tR)}.
$$

The fractional root satisfies $cP-t-\sum_i b_i/\lambda_{\max}=0$. Solve this with noise present, then compute both rates from the same beams. The archived-scale comparison uses the noise-free display. Enumerating the scheduled terminal gives 63 numerical problems. The MATLAB bisection and Python fractional iterations agree to within $3.23\times 10^{-8}$ bit/s/Hz. The single-active-user restriction makes this a benchmark when there is more than one hotspot.

[one_stream.py](one_stream.py) adds an optional surface benchmark. For each scheduled terminal we take a steering-vector alignment and two seeded starts. A scalar secular equation stabilizes the positive generalized eigenvalue when the individual power terms are large. Two earlier attempts with ordinary subtraction failed the fractional stopping test. The replacement uses the scale of the power terms, checks recovered powers and retains the original direct solve. [diagnostic.py](diagnostic.py) checks the full matrix pencils at the selected angles and the envelope derivative by centered differences. All 189 starts met the angle test. For five hotspots the three resulting display scores are **7.97310, 10.15606 and 13.29289**. These are independently calculated controls, excluded from the 50 matches above. They do not recover the missing AO records or meet the physical protection test.

## Instantaneous CSI · reconstructing the sample population

![Figure 4 with distinct histories](users.svg)

There are 382 named occurrences, 174 different numerical files and 20 layouts. Some files were copied, continued or used as prefixes of longer histories. We first remove exact file copies. Within one method, layout, channel law and budget, identical complete **rate prefixes** count once. A 100-step AO trace also supplies a 20-step prefix. Equality of a scalar or short trajectory is imperfect evidence of identical underlying randomness. We give both raw and distinct counts and means in [instant.csv](instant.csv).

The final `k` in these files is the protected-user loop index. We recover the Rician ratio independently from the line-of-sight, scattering and realized channel components. The two user sweeps use linear satellite ratios 15 and 99 (11.76 and 19.96 dB). Both use a linear ground ratio of one, 25 W, a 500 MHz noise bandwidth, receive gain $10^6$, 16 feeds, 25 elements and a linear protected target of two. This ground factor differs from that of the later statistical programs.

- Python and MATLAB independently checked the recovered channel components, phase, totals and numeric beams. Of 174 files, 148 have a numerical beam linked to the last recorded sum, 15 have an unlinked numeric beam and 11 lack one. In 25 files the loop has moved on from the last complete row. These classifications overlap. We never append an unfinished row.
- A separate comparison uses the line coordinates of saved plots. Dividing the three displayed totals by three gives 36/36 matches. The close-layout code supports this divisor. For the wide layout it is a documented interpretation. The plotted totals do not certify the number of independent samples.
- Among means recomputed from numerical histories, 47/48 match. In the wide layout AO100 with three users gives 21.65040 against 21.43103 with allowance 0.20690. Only 400/14,507 AO20 prefixes and 2,434/6,142 AO100 histories have a last full-iteration change below $10^{-4}\max(1,|R_{\rm prev}|)$. The archive contains 241 and one downward substeps larger than $10^{-6}$ respectively. We keep those steps.

![Archived convergence and empirical distributions](cdf.svg)

Figure 2 uses only saved iterations. Seven of ten checkable readouts agree. Figure 5 uses inverse empirical CDFs at the three plotted probabilities. Four of twelve agree. The distinct trajectory populations differ by method. For example, at six close users there are 200 direct, 200 random, 501 AO20 and 301 AO100 histories. A paired significance test on those unrelated rows would be invalid.

![Additional sweeps on the recovered grids](sweeps.svg)

Figures 8a and 8b used powers of two. The 3 dB labels are nominal. The extra 27 dB point is displayed without a paper ring. Missing records at 9 and 15 dB in the single-user bank break the lines. Among comparable readings 35/36 and 7/18 agree. In Figure 9 the archived sweep has **20** surface elements and a different scale from the journal's 25-element setup. Aligning the seven points only by order gives 11/21 within the reading intervals. This is a sensitivity check. The [journal reconstruction](../../strict/validation/hotspot-instantaneous-20261229) keeps its original gain axis and budget.

## 怎样使用这些历史结果

图 10 的三个数值能沿旧程序的评分方式核对。旧目标、实际接收机的含噪速率和保护约束各有自己的含义。先用 `statistical.py` 核对评分，再用 `audit.py` 检查修正后的波束、功率、保护门限和逐信道结果。缺失的五用户 AO 历史仍为空白，`one_stream.py` 给出另行求解的受限对照。

图 4 的两组布局、图 8 的线性倍增和图 9 的旧阵元数均来自数值记录。不同方案保存的样本数不相等。`instant_history.py` 按同场景、同预算的完整数值前缀去重，`history_panels.py` 复核图 2、5、8、9。新实验采用统一信道和固定的样本编号，旧结果保留原样。
