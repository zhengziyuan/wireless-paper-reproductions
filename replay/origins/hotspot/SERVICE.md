# How much protection can a statistical beam provide?

[Figure 10](README.md) · [Physical model](METHOD.md) · [Simultaneous limits](protection-bounds.csv) · [Scheduled experiments](group-results.csv) · [Paired changes](group-differences.csv)

图 10 的统计模型中，热点用户和受保护用户共用卫星功率。只有热点用户接收反射信号。如果把所有功率都留给受保护用户，仍有人的信干噪比无法达到门限，那么改进反射相位也无法解决这个问题。可以先用这一条件区分两类情形。第一类有改进波束设计的空间。第二类需要调整功率、门限或服务时间。

这里展示两项补充实验。第一项只改变功率，求全体受保护用户可同时达到的最高公共门限。第二项保持每个活动时隙的 25 W 和 +3 dB 门限，允许用户分时接入，报告每位用户实际获得的服务时间、帧平均速率和中断概率。后一项改变了服务方式，单独列出，不能拿它的速率直接替换论文图 10 的数值。

## One limit for all simultaneous designs

Take the protected-user channel second moments $C_i$ from [uplink.py](uplink.py), including diffuse power. Use unit receiver noise. The hotspot beams can be removed without hurting any protected link. Hence a protected-only experiment supplies a necessary condition for service when both classes are active. It measures a ratio of **average powers**. Instantaneous constraints and outage limits are different.

Let $P$ denote the transmit budget. A common scaling of all beams to the budget can only help, so use normalized beams $w_i$ with $\sum_i\|w_i\|^2=1$ and normalized noise $n=1/P$. Set $n=0$ to study the interference limit. Write

$$
f_i=\frac{w_i^HC_iw_i}{n+\sum_j w_j^HC_iw_j}
    =\frac{\mathrm{SINR}_i}{1+\mathrm{SINR}_i}.
$$

Select any positive prices $p_i$ summing to one. With $S=nI+\sum_i p_i C_i$, choose $u$ such that $uS-p_iC_i\succeq 0$ for every $i$. Then

$$
\min_i f_i
\le \frac{\sum_i p_iw_i^HC_iw_i}{\sum_j w_j^H S w_j}
\le u .
$$

The first ratio on the right averages the $f_i$ using weights proportional to their denominators times $p_i$. The second inequality follows by summing the quadratic forms. The bound is valid for any normalized beam directions, including choices omitted by a heuristic search.

[The solver](protected_frontier.py) picks $u$ from the largest eigenvalues of the whitened $p_i C_i$. Newton updates in log price ratios try to equalize these eigenvalues. For a lower bound, take unit leading generalized eigenvectors $v_j$ and set $G_{ij}=v_j^HC_iv_j$. The positive right Perron vector of $Z_{ij}=(G_{ij}+n)/G_{ii}$ gives power fractions $q_j$ after normalization. The resulting beams $v_j\sqrt{q_j}$ equalize the $f_i$ at the reciprocal of the Perron root.

The stopping test for that search is separate from the numerical interval. We evaluate each lower endpoint by direct downlink powers and each upper endpoint by the Hermitian slack matrices, keeping a $10^{-11}$ margin on each side in $f$. Endpoints in the table are transformed back to linear SINR. Both languages check the witnesses in double precision. These are numerical bounds without interval arithmetic.

![Simultaneous protection curves at five power levels](protection-bounds.svg)

## Keeping the active target while sharing time

This supplementary schedule uses the stronger-demand setting with a 0 dB ground Rician factor. It retains the 25 W power limit in each slot. Every **active** protected receiver has a moment SINR of at least $10^{0.3}$. A receiver has zero service in other slots.

1. Try simultaneous service. Otherwise, try two or more balanced groups. Order partitions by the largest within-group sum of squared normalized steering correlations, then by the total sum. Two-group ordering enumerates all balanced splits for the correlation metric. With more groups, use a fixed high-correlation-first ordering and 63 seeded permutations. Assign receivers to the least correlated group with a vacancy.
2. For each group count, retain up to twelve distinct low-correlation partitions. Among candidates needing at most 12.5 W per group choose the one with the smallest worst-group demand. If none qualify, allow up to 25 W. Try another group count only if the latter check also fails. This search makes no claim that a chosen partition minimizes power globally.
3. Multiply the number of groups $L$ by the hotspot count $U$ to get the frame length. In the $LU$ equally long slots, pair each group once with each individual hotspot. Each protected receiver is active for $1/L$ of the frame, each hotspot for $1/U$. The schedule allows a new surface setting per slot. It ignores switching time and signalling costs.

### Beam, phase and channel checks

The [slot optimizer](group_service.py) maximizes one hotspot rate at a time. At fixed receive directions the protected uplink powers are affine functions of the hotspot power. Use the remaining budget for the hotspot, recompute best receive directions, and repeat until the protected targets are accurate to $10^{-10}$. Map back to a physical downlink. Record the power error, targets, and minimum dual slack eigenvalue for the fixed-phase problem.

The constraints on the protected users do not involve the surface. At a differentiable optimum the envelope derivative therefore uses the hotspot rate derivative at the newly optimized beam. The directional check recomputes the full beam at both perturbed phases. Compare the direct-only case, alignment to the scheduled hotspot's direct steering column, and phase optimization. The last method starts at alignment and seven uniform random phase vectors. Each run allows 500 L-BFGS steps. Select the largest **moment** rate, recording the return code and whether the angular gradient norm is at most $10^{-5}$.

We generate 1,000 matched fading frames per configuration. A given realization is shared by all the methods and slots in that frame. Thus the independent sampling unit for a paired standard error is a frame. Bit rates include the inactive slots with zero contribution. The protected outage frequencies condition on activity. Positive moment feasibility alone does not imply a small probability of instantaneous outage.

![Scheduled rates with the activity fractions accounted for](groups.svg)

### Repeat the calculation

From this directory, `python -B protected_frontier.py` checks the released beams, prices and plot. The call `protected_frontier.generate()` rebuilds all intervals from the channel parameters. Run `python -B group_service.py --case 12` for one new 1,000-frame trial. Cases 0–5, 6–11 and 12–17 span the three satellite factors, in ascending order of hotspot count. In MATLAB run `check_frontier()` and `check_groups()` to re-evaluate all recorded states.

## How much did the second phase search add?

There are 135 scheduled states across 18 settings. All 1,080 phase searches stopped and all 135 selections met the angular tolerance. The independent MATLAB check read 405 beams, evaluated 405,000 active slots and accumulated 54,000 frame totals. The largest reevaluation error was $1.10\times10^{-9}$ and the largest reported feasibility discrepancy was below $8.5\times10^{-11}$.

Compared with direct transmission, the optimized surface raised the estimated mean rate in all 18 settings by 1.072 to 4.287 bit/s/Hz. Each paired difference exceeds 1.96 standard errors. Once simple alignment was available, a further numerical search changed 17 means by less than $6\times10^{-10}$. At six hotspots and 20 dB, alignment gave 3.519 and the search reached 3.604 bit/s/Hz. Their difference was 0.08549 with a paired standard error of 0.00638.

The comparison includes the duty factors. In the one-hotspot 20 dB setting, the protected terminals are active half of each frame. The optimized surface delivered 14.135 bit/s/Hz to the hotspot, but one protected terminal still missed its instantaneous target in 45.7% of its active slots. See the [separate reliability design](RELIABILITY.md) for a 100 W model with explicit outage budgets.

