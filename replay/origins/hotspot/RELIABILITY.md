# What does a +3 dB protection target guarantee?

[Protected-link table](outage.csv) · [A design with an explicit outage target](tail_design.py) · [Independent probability calculation](count_cdf.m) · [Receiver numbering across the tables](identifiers.md)

一条保护约束有三种不同的含义。瞬时信道已知时，可以逐次检查接收端的 SINR。只有统计信道时，固定波束的平均信号功率与平均干扰加噪声之比达标，并不保证每次达标。如果接收端关心“掉到门限以下的概率”，需要算这个概率。分时服务还要另列每个终端分到的时长。

The statistical simulations explicitly model a protected link as a proper complex Gaussian row with a nonzero line-of-sight mean and independent diffuse terms of generally unequal variances. The reflecting surface serves only the hotspot in this model. The following calculation applies to each *protected* link with fixed transmit beams. It makes no Gaussian approximation to the cascaded hotspot receiver.

## Two ways of computing the same probability

Write the conjugate-transposed channel as $h=\mu+Dz$, with $D$ a positive diagonal matrix of standard deviations and $z\sim\mathcal{CN}(0,I)$. Noise power is one. For user $i$ let

$$Q=w_iw_i^H-\gamma\sum_{j\ne i}w_jw_j^H,\qquad A=DQD.$$

The event of outage is $h^HQh<\gamma$. At most one eigenvalue of $A$ can be positive. The active links in the experiment have exactly one. If $A=U\Lambda U^H$, let $m=U^HD^{-1}\mu$ and $\rho_j=|m_j|^2$. Independent rotation-invariant noises give

$$X=h^HQh=\sum_j\lambda_j|z_j+m_j|^2,\qquad
\phi_X(t)=\prod_j\frac{\exp(it\lambda_j\rho_j/(1-it\lambda_j))}{1-it\lambda_j}.$$

[Python](coverage_probability.py) integrates $1/2-\pi^{-1}\int_0^\infty\mathrm{Im}\{e^{-it\gamma}\phi_X(t)\}\,dt/t$. It scales the frequency by the standard deviation of $X$, doubles the tail boundary until a bound on the remaining integral falls below $10^{-12}$ and increases the local Gauss–Legendre order to check discretization. For any $k$ nonzero factors, beyond frequency $T$ the omitted absolute integral is at most

$$
\frac{\exp\left(-\sum_j\rho_j\frac{(T\lambda_j)^2}{1+(T\lambda_j)^2}\right)}
{\pi k\prod_{\ell=1}^k T|\lambda_{j_\ell}|}.
$$

Use the $k$ largest magnitudes and minimize over $k$. The tail bound is analytic. Differences between quadrature orders are numerical diagnostics. The zero-mean test also compares 32 examples with an exponential tail divided by a product of linear factors.

A tenth percentile of the protected SINR is found by solving the outage equation for 0.10, changing $Q$ as well as the threshold on every evaluation. The Monte Carlo sample is not used to solve this equation.

### Independent MATLAB evaluation

[MATLAB](check_protected_cdf.m) starts again from the feed coordinates and stored beam matrices. It uses a discrete count law, without numerical integration. Divide $X$ by its positive eigenvalue $\lambda_+$. Given $N\sim\operatorname{Poisson}(\rho_+)$, the positive term has a unit-scale gamma distribution of shape $N+1$. This follows by expanding its Laplace transform in powers of $1/(1+s)$. The remaining nonnegative threshold is

$$Y=c+\sum_{j\ne +}b_j|z_j+m_j|^2,\qquad c=\gamma/\lambda_+,\quad b_j=-\lambda_j/\lambda_+.$$

The gamma survival function at $Y$ equals the probability that $K\mid Y\sim\operatorname{Poisson}(Y)$ does not exceed $N$. Thus the outage is $1-\sum_n P(N=n)P(K\le n)$. The probability generating function of $K$ is

$$G(x)=e^{c(x-1)}\prod_{j\ne +}
\frac{\exp(\rho_j b_j(x-1)/(1+b_j(1-x)))}{1+b_j(1-x)}.$$

For $p_n=P(K=n)$, expansion of $G'=G(\log G)'$ gives

$$n p_n=c p_{n-1}+\sum_{\ell=1}^n p_{n-\ell}\sum_{j\ne +}
r_j^\ell\left(1+\ell\rho_j/(1+b_j)\right),\quad r_j=b_j/(1+b_j).$$

Two geometric sums per eigenvalue suffice. The implementation rescales coefficients before overflow and checks a Poisson upper-tail bound at truncation. The same code is used for the original threshold and the reported tenth percentile.

## A separate design for conditional reliability

[The experiment](tail_study.py) starts with the fixed beams and surface from the +3 dB moment designs, including their protected-user grouping. It holds each protected beam direction and the entire *relative* hotspot beam matrix fixed. Let $p_i$ be the individual protected powers and $p_H$ the common multiplier of a hotspot beam matrix of unit Frobenius norm. For the same directions the hotspot SINR improves if $p_H$ increases and all protected powers decrease.

We require a model outage probability below 10% for each scheduled protected terminal and use 9.99% as the numerical root target. A nonzero root residual can put the computed probability just above 9.99%. The margin of 0.0001 below 10% keeps numerical tolerances away from the display threshold. It is not a confidence interval or a value inferred from the paper. The statistical channel law is assumed known.

1. Initialize powers using the linear moment equalities and the full 100 W budget.
2. Solve for equal outage at all active protected users. Eliminate $p_H$ using the budget. Use a Newton direction with a fraction-to-boundary step and a line search on the Euclidean residual.
3. If any of the three strategies fails to return a positive solution, split that group for **all** strategies. The cut balances counts and puts strongly correlated mean directions in different groups. No failed attempt is called a proof of infeasibility.
4. Recheck actual outage, transmit power and moment constraints. Give every resulting subframe equal time. Count every protected terminal once. Evaluate all strategies on the original paired fading samples only after the schedule is fixed.

To differentiate the probability, write $R=(I-itA)^{-1}$ and $u=D^{-1}\mu$. For any power perturbation,

$$d\log\phi_X=it\left[\operatorname{tr}(R\,dA)+u^H R\,dA\,R u\right].$$

Both resolvents have the same sign of $it$. Differentiating the matrix expression avoids derivatives of individual eigenvectors at repeated eigenvalues. The hotspot derivative sums all its beam columns. The code compares directional derivatives with symmetric differences of independently evaluated probabilities.

### Why seek the equality solution?

Fix the beam directions, the hotspot proportions and the active group in one slot. Let $q_i(p)$ be protected user $i$'s outage probability and $0<\varepsilon_i<1$ its prescribed limit. Suppose that an exact positive power vector $p^*$ spends the full budget, satisfies all other constraints, and has $q_i(p^*)=\varepsilon_i$ for every active protected user. **Then $p_H^*$ is the largest hotspot power compatible with $q_i(p)\le\varepsilon_i$ in this fixed family.**

Indeed, if another allocation gave more power to the hotspot, some protected power would be smaller. Choose an index attaining $\alpha=\min_i p_i/p_i^*<1$. For that user, write $S^*,I^*$ for the desired and interfering powers at a channel realization, and $N_0>0$ for noise. The desired power becomes $\alpha S^*$, while all interference contributions scale by at least $\alpha$. Hence, wherever $S^*>0$,

$$
\mathrm{SINR}_i(p)\le \frac{\alpha S^*}{\alpha I^*+N_0}
<\frac{S^*}{I^*+N_0}.
$$

Strict inequality of SINRs alone would not establish strict inequality of outage probabilities. Since $q_i(p^*)<1$ there is a channel with SINR above the positive threshold. Scale that channel toward zero. At a crossing for $p^*$ the competing SINR is strictly below threshold. Just above the crossing, a whole neighborhood still separates the decisions, by continuity. The full-support Gaussian channel has positive probability there. Thus $q_i(p)>\varepsilon_i$, contradicting feasibility.

**Which constraint is being solved?** The individual design uses $\varepsilon_i=0.0999$. The frame design first allocates $\varepsilon_i=0.0999/K$ across the $K$ scheduled receivers. The theorem applies to these exact individual inequalities. It gives no optimum over all risk allocations, groupings, directions or phases. It also does not prove optimality for the looser 10% acceptance test. At a 9.99% equality there can still be room to increase hotspot power under that test.

The original numerical runs check that the largest individual outage, or the union bound for the frame policy, is below 10%. With the eleven significant digits in [the original display table](network.csv), 51 of 54 individual designs and 36 of 54 frame designs appear slightly above the 9.99% root target. Some printed ties differ in the underlying calculations. The [resolution table](risk-target/resolution.csv) shows how the sign can depend on precision and probability algorithm. All pass the original acceptance test. Empirical miss frequencies on 1,000 draws are a different quantity.

[Re-solving the assigned limits](risk-target/README.md) gives conservative feasible powers and numerical upper bounds on this fixed family at both 9.99% and 10%. The largest reduction in the frame-average hotspot rate needed to add a feasibility margin at 9.99% was below $8.86\times 10^{-8}$ bit/s/Hz on the shared draws. The changes from loosening the assigned risk budget are reported separately.

## From one protected link to an entire frame

A frame is successful when each of its $K$ protected terminals reaches +3 dB in its assigned slot. This event must be distinguished from the outage of any **one specified** terminal. If every link has probability $p_i$ of failing, then

$$\max_i p_i\ \le\ P(\text{one or more misses})\ \le\ \min(1,\sum_i p_i).$$

The inequalities require no independence. Here the terminal rows fade independently, the beams and slots are decided in advance, and each terminal is scheduled exactly once. A protected terminal sees only its own direct channel. Conditional on this geometry and schedule its SINR depends on its own row and the fixed beams. Consequently the frame miss probability is exactly $1-\prod_i(1-p_i)$ under this model. For ten links at 9.99% individual outage it is about 65%.

[The additional frame design](frame_outage.py) allocates an equal risk budget $0.0999/K$ to each protected receiver. The sum bound remains valid with arbitrary dependence if the marginal distributions remain correct. The equal split is a design choice. It can be conservative. We recompute the power roots and common groups for that requirement, and compare the frame-average hotspot rate, per-user duty fraction and the minimum mean protected rate. No method can use the inactive slots to claim additional protected data. The test also forms direct and surface terms separately **after** applying the beams and counts frames with any miss on the same 1,000 draws.

[Frame risks](network.svg) · [Individual and family criteria](network.csv) · [Paired rate differences](network-pairs.csv)

For one scene, from this directory use `python -B tail_study.py 17 --check-gradients` and `python -B tail_study.py 17 --check-gradients --joint`. With base MATLAB run `check_tail()` and `check_tail([],true)` to re-evaluate the two policies using the count law.

## Case 13 and the cost of protecting an entire frame

The 20 dB, single-hotspot case has fifteen protected terminals. The 100 W alternating design uses two equal slots in all three experiments. Every protected receiver is served for half of the frame. The hotspot is present in both slots. Each rate below is measured over the **whole frame**, in bit/s/Hz. The first two probability columns use the specified fading law. The next column counts frames among 1,000 paired tests.

| +3 dB requirement | Worst link miss | Any miss in a frame | Frames with a miss | Hotspot mean | Lowest protected mean |
|---|---:|---:|---:|---:|---:|
| Mean signal versus mean interference and noise | 45.146% | 99.974% | 1,000 | 14.7393 | 0.8060 |
| 9.99% conditional outage per receiver | 9.990% | 79.377% | 815 | 14.1465 | 0.8910 |
| 9.99% miss budget for the frame | 0.666% | 9.537% | 90 | 13.3884 | 0.9579 |

Relative to the moment design the last row costs the hotspot 1.35084 bit/s/Hz, with paired standard error 0.00445. Here every design has the same duty cycle and uses the same within-slot directions. It is possible to compare the power choices directly. In other settings the schedule can change as well. For a single hotspot at 0 dB, for example, the number of slots increases from 3 to 14, the hotspot mean rises from 5.3904 to 7.0721, and the lowest frame-average protected rate falls from 0.5476 to 0.3114. More reliable service while active can coincide with less delivered data.

![Effect of a conditional outage requirement, including the service time](reliable.svg)

[Individual guarantees](reliable.csv) · [Each scheduled receiver](reliable-users.csv) · [Paired comparisons](reliable-paired.csv)

Across the 18 settings, imposing the per-user limit increased the total number of slots from 40 to 60. The common partition for the frame policy used 106 slots in total. The records include all attempts before splitting. The per-receiver search failed to return a positive root in 58 of 240 attempts, and the frame search in 193 of 516. These counts include all three strategies and intermediate groups. For the returned schedules, the frame policy gave probabilities between 9.537% and 9.553% under independent fading. Even the largest sum of the individual failure probabilities, including numerical error, was below 9.991%. The empirical fractions ranged from 7.0% to 10.2%.

![Probability of one or more missed targets, hotspot rate and service time](network.svg)

The two probability algorithms evaluated 1,350 distinct moment-design links. The largest absolute difference in the outage probability at the requested target was below $8\times10^{-13}$. At the independently recomputed probability for the reported tenth percentile the largest departure from 0.10 was below $2.5\times10^{-11}$. These tests concern numerical evaluation under the model. They cannot verify independence or the correctness of the fading law for a deployed satellite.

