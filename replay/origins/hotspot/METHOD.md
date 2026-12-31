# Statistical downlink with protected users

[Results and commands](README.md) · [Historical convention](HISTORY.md) · [Solver](optimize.py) · [Uplink](uplink.py) · [Independent MATLAB replay](check_corrected.m)

## What changes in the optimization

A single satellite serves 16 receivers on the same resource. The first K receive only a direct downlink and have individual service requirements. The last U also receive the reflected path. K + U = 16. We retain that split, one beam per stream, the statistical channel law, passive phase control and the comparison of two-stage and alternating optimization. The code makes four changes.

1. Charge every protected receiver for the power it receives from **all other beams**.
2. Include the unit noise in both optimization and reporting.
3. Work in uplink power coordinates. Every candidate maps back to actual downlink beams. This lets the solver compare useful phase designs without a conic package.
4. Separate expected powers from rates averaged over fading. Use the realizations only after selection.

## Channel law

[scenes.json](scenes.json) gives the spherical-wave geometry and noise-normalized power gains for each layout. All distances are in metres. The wavelength is 0.025 m. The fixed transmitter grid has 16 elements and the reflector 25. The phase of a line-of-sight **column** is $+2\pi d/\lambda$. Let $h_i,G,r_i$ denote independent Rician links, with the same matrix $G$ shared across users. Each has independent proper complex scatter about its own mean. Write the means as $d_i,A,b_i$ and the element variances as $v_i,v_A,v_B$. The direct and matrix links have satellite factor $s$ and ground links have factor $c$. For a power gain $m$ and factor $s$, the squared mean amplitude is $ms/(1+s)$ and the variance is $m/(1+s)$.

For a hotspot terminal the effective column is $h_i+G\operatorname{diag}(\bar p)r_i$. With phases of unit magnitude its raw second moment is

$$
D_i=d_i+A\operatorname{diag}(\bar p)b_i,\qquad
C_i=D_iD_i^H+v_BAA^H+
\big[v_i+v_A(\lVert b_i\rVert^2+25v_B)\big]I .
$$

Conditioning first on the ground link gives the scalar last term. The diffuse ground component passing through the mean satellite link gives the matrix term. The direct control deletes the whole cascade including its variance. A protected user has $C_i=d_id_i^H+v_i I$.

The objective sums $\log_2(1+\gamma_i)$ over the hotspot receivers, with

$$
\gamma_i=\frac{w_i^HC_iw_i}{1+\sum_{j\ne i}w_j^HC_iw_j}.
$$

This is a ratio of **expected powers**. It gives neither the expectation of the realized SINR nor the expectation of its logarithm. Protection constrains this same ratio for each of the other K receivers. It provides no per-realization outage guarantee. The [physical results](physical.csv) therefore include average, worst individual and joint outage frequencies.

## Why an uplink helps

For unit beam directions $v_i$, define $g_{ij}=v_i^HC_jv_i$ and let $F$ be $g$ with a zero diagonal. For any nonnegative uplink powers $p_i^{\rm ul}$, abbreviated as $q_i$ below, the ratios are $g_{ii}q_i/(1+(Fq)_i)$. The downlink has interference matrix $F^T$. Solve

$$
\left[\operatorname{diag}(1+Fq)-\operatorname{diag}(q)F^T\right]a=q
$$

and return $w_i=\sqrt{a_i}v_i$. The two links have the same ratios. Left multiplication by the row of ones gives $\sum_i a_i=\sum_i q_i$. The right hand side can include zeros. On the active support, the interference fixed point admits a strictly positive noise vector, so the interference operator after scaling has spectral radius below one. The transposed problem has the same property.

For fixed $q$, put $S=I+\sum_i q_i C_i$. The individually best direction solves the largest generalized eigenvalue problem for $(C_i,S)$. Adding the intended term to the denominator changes the quotient monotonically. Whiten by a Cholesky factor, solve each Hermitian problem, then normalize in the original coordinates. This step handles full-rank statistical moments. It reduces to an MMSE combiner for a rank-one instantaneous channel.

At a positive sum-rate optimum we may take all protected ratios at the minimum and use the budget. Excess protected power can be reduced in the uplink, benefiting the other users. Scaling the remaining powers up increases the ratios until a constraint binds. For fixed hotspot shares $s\ge0$ with $\sum s_i=1$, assign $q_H=L s$. At fixed receivers, solving the K protected equalities gives $q_N=a_0+b_0 L$, so

$$
L=\frac{P-\boldsymbol{1}^Ta_0}{1+\boldsymbol{1}^Tb_0}.
$$

Update the receivers and repeat. This refinement increases the available hotspot power at the same shares. The implementation checks its direction, the resulting protected residual, nonnegative powers, power duality and the physical ratios recomputed from W. To avoid catastrophic cancellation it sums the off-diagonal entries directly.

### Admission before rates

First solve the protected problem alone. Feasibility is demonstrated with downlink powers and directions. To prove that a point needs more than $P$, exhibit nonnegative prices $y_i$ with sum larger than $P$ such that, for every protected beam,

$$
I+\sum_j y_j C_j-(1+1/\tau)y_i C_i \succeq 0.
$$

Multiply each inequality by its beam on both sides and sum. The protected constraints imply that the total power is at least $\sum y_i$. The unprotected beams can only make the protected problem harder. The release checks strictly positive numerical eigenvalue margins. It does not assign a zero rate to an excluded point.

[protection.py](protection.py) also constructs a single comparison target. It brackets the protected maximum common ratio with **12.5 W**, capping the search at the archived 0.5. It takes the smallest feasible lower endpoint over 18 settings. All rate designs still have 25 W. This choice leaves headroom for useful traffic and uses no target curve. It is an additional experiment with a different service requirement.


## Active and passive steps

The code differentiates through the small linear system for the protected powers and total power. By stationarity of each optimal receive direction, its first-order effect drops out of the ratio derivative at a simple largest eigenvalue. The gradient on the simplex is defined up to a common constant. We use the feasible directional gap $\max_i g_i-s^Tg$. A positive value indicates an ascent direction even at a boundary point.

The two-stage phase objective keeps the [statistical projector and cross-user terms](../../strict/validation/hotspot-fig10-grid-20261229/grid_math.py), including correlation through the shared satellite matrix. The projector of each protected user uses the Rician Poisson mixture. Its transverse coefficient is $E[1/(16+J)]$ for $J\sim\mathrm{Poisson}(16s)$, where $s$ here is the satellite factor. The squared complement of the sum includes the individual projection-variance corrections. Only after this step do we maximize rate over the powers.

For alternating optimization hold W fixed and update angles on the unit circle using L-BFGS. Remap the resulting downlink to uplink powers before updating W. This preserves the achieved ratios before receiver refinement. The solver rejects an outer decrease beyond roundoff. The independent covariance expansion checks W and p together after the last step.

| Operation | Numerical stop | Hard limit |
|---|---|---|
| Receive refinement | Maximum protected ratio residual below $10^{-11}$ | 40 |
| Power share | Directional gap at most $10^{-5}$ | 200 SLSQP and projected steps combined |
| Surface | Angular gradient norm at most $10^{-6}$ | 5,000 steps with at most four L-BFGS calls |
| Alternation | Both block stops plus rate change divided by max(1, preceding rate magnitude) below $10^{-4}$ | 200 |
| Refinement | After the final phase step, remapped gain at most $10^{-9}$ plus both block tolerances | 80 tests |

The first-stage criterion alone is divided by max(1, initial absolute objective) for each start. Rate gradients use the original units. A final outer change is not proof of joint stationarity. [reproduce.py](reproduce.py) checks the active update again at the **final** angles for the refinement. [audit.py](audit.py) tests gradients away from the selected endpoints. Even a successful local stop does not certify global optimality.

### Two inexpensive controls

The first stage suppresses cross-user coupling. This can cost sum rate when a single strong hotspot beam is useful. For each hotspot user we also align the reflected field with the direct steering vector. Solve the active problem from uniform shares and a unit mass on that terminal. Keep the best accepted rate across these candidates and the original two-stage design. This spends up to $2U$ additional active solves. [extend.py](extend.py) contains the full candidate construction. The refined solution starts from the larger moment score of this augmented set and the ordinary AO solution.

A separate schedule keeps one common surface and gives each hotspot terminal a dedicated slot. Let its moment rate in its slot be $R_i$. With weights $(1/R_i)/\sum_j(1/R_j)$, all receive the same long-run moment rate. This trades total throughput for service. It assumes negligible switching overhead and a separately designed precoder per slot.

## Independent samples

Beam initializations use NumPy PCG64 with the integer sequence `[3309957, U, start]`. The first power split is uniform. The next U are the simplex vertices and the remaining ones use Dirichlet(1). Each method receives the same indices. An unaccepted run remains in the ledger. We choose the largest accepted moment score and use the earliest index for an exact tie.

For evaluation, NumPy RandomState and MATLAB's twister generate double precision uniforms from seed 3309957. For each block take all radial uniforms $u$ followed by all angular uniforms $v$. Form $\sqrt{-\log u}\exp(2\pi i v)$. In MATLAB order the three blocks are $16\times16\times1000$, $25\times16\times1000$ and $U\times25\times1000$. The last dimension indexes realizations. The third block changes shape with U. Within a layout the raw innovations are shared across the five designs and all satellite factors. The common input is checked numerically, including means, per-user rates, sample endpoints, outage counts and the paired standard error of each comparison. This tests the selected states with an independent implementation. MATLAB does not run a second copy of the new optimizer.

A standard error in the tables measures finite fading-sample variation conditional on a selected design and layout. It omits uncertainty about historical parameters, geometry and initializations. The 165,000 evaluations include repeated channels by design.

## 复核时应当区分的量

非热点用户的约束逐用户计算，分母包含噪声和其余全部波束的接收功率。统计设计采用二阶矩的功率比，表中的 MC 列则在每次抽样后先算速率再取平均。即使二阶矩门限逐个满足，单次信道仍可能低于该门限。若应用要求逐时隙可靠性，还需要瞬时 CSI 或明确的中断概率约束。

联合优化的目标是热点用户和速率。在这些场景中，最高分解把功率集中给一名热点用户。增加按倒数速率分配的时隙能让每名用户获得正的长期服务。该对照保留同一块反射面和相同的非热点约束，给出了服务均衡与和速率之间的代价。
