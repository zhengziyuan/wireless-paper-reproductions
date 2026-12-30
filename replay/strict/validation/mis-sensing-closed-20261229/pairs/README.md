# MIS sensing · Which directions can share a design?

**对同一个方向，各个两两约束必须使用同一个平移位置。** 在单 PRI 假设下，首版预印本 212 个 SINR 读数中，原先有 140 个超过相干和干扰上界。加入方向与位置的约束后，图 7 新增 2 个，图 10 新增 3 个。两个版本的目标网格分别核验。这个结论依赖噪声、增益和共享相位的约定，不能据此断定原图错误。

[All margins in dB](positions.csv) · [Per-setting limits](bounds.json) · [Numerical summary](summary.json) · [Preprint input](../preprint/README.md) · [Revised input](../README.md)

![Readings and the five additional discrepancies](positions.svg)

The two catalogues contain 126 and 92 distinct settings respectively, with 51 shared or unique combinations of surface geometry and sampled directions across both. The programs take the four extreme directions of a two-dimensional target grid. On a line they take up to four evenly spaced indices rounded to the nearest available target. A single target retains the coherent bound.

| Checks | First preprint | Revised catalogue |
|---|---:|---:|
| Settings with a tighter upper bound | 125 of 126 | 90 of 92 |
| Common positions improve on independently chosen pairs | 103 | 77 |
| Evaluated closed-form observations within the bound, per language | 108 of 108 | 90 of 90 |

The preprint count refers to readings in Figures 5, 7, 9 and 11. The revised count is over distinct nonsingular settings. The smallest slack in either set is 5.05 dB. For revised Figure 15 the six MIS readings exceed the common-placement limits. The other 18 entries in `summary.json` under `fig15` are a **sensitivity test** assuming a single static RIS vector across all four targets with no restriction on phase resolution. The solver actually changes the RIS vector for each target, so the static limits cannot assess those runs. The [per-target search](../ris/README.md) bounds the actual RIS phase alphabets.

## Derivation

Let $M=m^2$ be the number of illuminated cells and $U=(m-n+1)^2$ the number of legal offsets of the second surface. Let $P$ be power in watts and $\rho=10^{-73.88/10}$ per watt for one pulse repetition interval. Target echoes are simultaneous. Each target gets a normalized weighted average of per-offset SINRs or a single assigned offset. The largest per-offset SINR dominates that average. We therefore allow any single offset for each target.

For two directions $i,j$ and fixed offsets $a,b$, form the translation paths of the covered cells. Use the [two-user phase argument](../../mis-communications-20261229/preprint/PROOF.md) with spacing $\lambda/3$ and direction cosines at the actual elevations. It gives the largest possible smaller field amplitude $A_{ij}(a,b)$. The two-way echo power uses the fourth power of field amplitude. Drop interference to obtain a necessary constraint on the worst-target SINR.

$$
p_{ij}(a,b)=P\rho A_{ij}(a,b)^4 .
$$

At equal offsets both targets see the same pattern. The weaker echo has at least the stronger one as interference, so replace $p$ by $p/(1+p)$. For one static pattern and $K$ targets, bound the weakest echo by the smallest equal-offset pair capacity before interference. Divide that signal bound $s$ by $1+(K-1)s$. All these functions increase with signal power.

Assign an offset $a_i$ to each sampled target. The coupled bound is

$$
B=\max_{a_1,\ldots,a_r}\ \min_{i<j} p_{ij}(a_i,a_j).
$$

The assignment at this maximum need not admit one common set of phases. Granting each pair its own best phases makes this an upper bound. We also keep the [prior bound](../preprint/README.md) from at least $\lceil K/U\rceil$ targets sharing one position. The smaller limit applies. This measures SINR. It cannot exclude a peak-to-sidelobe ratio or certify a local optimizer.

## Numerical checks

Python stores the symmetric upper triangle in row order. The [51 tables](layout-01.json) contain zero-based position pairs implicitly and direction pairs explicitly. MATLAB independently forms the reverse paths and sweeps angles in the opposite direction for both orders. Of 206,100 ordered position and direction combinations, the largest absolute amplitude difference was $2.62\times10^{-12}$ or less over 36,696,276 angular events. Each amplitude receives an upward margin of $10^{-8}$ before the physical cap $M$ is applied. These are floating-point checks. The margin is separate from the 0.001 dB reading allowance.

Python bisects the distinct edge values, stores a compatible assignment and checks the next larger threshold. MATLAB checks the witness and exhausts all branches that could be strictly better. The 218 limits agree within $1.60\times10^{-14}$ dB. The assignment test uses the same amplitude tables after the independent amplitude check. The [native comparisons](native.json) record table number, count, error and event count. The [schedule checks](schedules.json) store ordinal, limit, difference and number of recursive calls.

## Repeat the checks

From this directory with the [replay dependencies](../../../../requirements.txt), use a new path for the optional exchange file.

```sh
python -B test_pairs.py
python -B placements.py
python -B combined.py --matlab exchange.mat
```

Then in MATLAB run

```matlab
u = load('exchange.mat');
amplitude = check_pairs(u.groups);
schedule = check_schedule(u.groups, u.jobs);
```

The MAT file contains only numerical arrays and structures generated from this public directory. It is unnecessary for the Python checks.
