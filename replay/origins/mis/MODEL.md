# Sliding surfaces for two different objectives

[Communication](LINKS.md) · [Sensing](ECHO.md) · [Array model](aperture.py) · [Numerical tests](test_aperture.py)

两篇论文共享同一种硬件结构。两层表面各保持一个相位向量，通过改变重叠位置得到多种方向图。通信侧希望最弱用户的接收功率尽可能高。感知侧还要同时抑制其他目标的回波。这里将位置选择、相位设计、功率换算和停止条件分开验证。

## Share phases across translations

The first rectangular layer has $M$ cells with phases $p_m$ and the second has $N$ cells with phases $t_n$. Their entries have modulus one. A legal integer offset $s$ gives a row-major index list $D_s$ in the first surface. The effective weights are

$$
v_{s,m}=p_m\ \text{outside the overlap},\qquad v_{s,D_s(n)}=p_{D_s(n)}t_n.
$$

We use all $(M_r-N_r+1)(M_c-N_c+1)$ offsets. No second layer is a single fixed pattern. With two equal rectangular layers there is also only one pattern. Any phase vector on the first aperture can be represented by setting every $t_n=1$. The communication code therefore solves the equivalent fixed problem once, while the sensing model keeps both sets of angles for the equal-size case and reports the closed-form singularity.

For a plane-wave row $A_k$, the field is $F_{ks}=A_k v_s$. The batched evaluation exploits a phase ramp $b_{ks}$ across offsets,

$$
F_{ks}=A_kp+b_{ks}\sum_n A_{k,D_0(n)}p_{D_s(n)}(t_n-1).
$$

The fast expression and a direct construction of every translated vector are compared on returned states. Derivatives use $d(e^{\mathrm{i}\theta})/d\theta=\mathrm{i}e^{\mathrm{i}\theta}$. The gradient of the squared amplitude at one selected offset is $-2\,\mathrm{Im}(\overline{F_{ks}}\,A_k\odot v_s)$ for layer one. Restrict its entries to $D_s$ for layer two. When offsets share cells the contributions add.

## Choose positions exactly at fixed phases

For each user or target $k$ let $g_{ks}$ be a scalar payoff. Its scheduling simplex has nonnegative weights $x_{ks}$ summing to one. For fixed phases,

$$
\sum_s x_{ks}g_{ks}\le\max_s g_{ks}.
$$

Choose any maximizing offset for that target. This simultaneously maximizes every coordinate and therefore maximizes the minimum, a soft minimum, and any componentwise increasing aggregate. In the augmented Lagrangian below, increasing one payoff can only reduce its penalty. The reduction requires independently selectable slots. A global restriction on travel time, slot occupancy or the number of distinct offsets would change the problem. We do not impose such a restriction.

This observation also exposes a rounding hazard. For a simplex vector $(0.51,0.49)$ with received powers $(1,5)$, selecting the largest weight gives 1, compared with a weighted value 2.96 and a best feasible value 5. We recompute all feasible offsets after every accepted phase step. This preserves shared hardware and improves the conditional assignment. The first maximizing index breaks exact ties. A stationarity test for one active assignment does not certify all offset switches.

## A common phase-space refinement

Let $f$ contain each best current payoff and $J$ its Jacobian at the chosen offsets. For a positive step parameter $\alpha$ we form the local direction

$$
\max_d\,\min_k(f_k+J_k d)-\frac{\|d\|^2}{2\alpha}.
$$

Writing the pointwise minimum as a minimum over convex combinations and optimizing over $d$ reduces this to

$$
\min_{w\ge0,\ \mathbf{1}^T w=1}\,w^T(f-\min f)+\frac{\alpha}{2}\|J^T w\|^2,\qquad
d=\alpha J^T w.
$$

The [solver](maximin.py) works with a small Gram matrix in the number of targets. The model uses one derivative per target. The line search tests the actual nonlinear minimum after reselecting all positions. It requires at least $10^{-3}$ times the fraction of predicted improvement and tries up to 28 step lengths. The initial $\alpha$ is $M/K$. The iteration budget, a failed search, a nonpositive predicted increase and satisfaction of the tests have separate exit labels.

For a returned state we recompute a nonnegative weight vector summing to one and report both $\|J^Tw\|_2$ and $w^T(f-\min f)$. The latter measures weight assigned away from the worst users. The thresholds are $10^{-5}$ and $10^{-6}$ in the solver's coordinates. The communication optimizer uses $K|F|^2/M^2$. The sensing optimizer uses natural log SINR. These conventions keep stopping residuals distinct from display units. The tested conditions describe a local candidate. They are insufficient to establish global optimality.

## Three checks with different meanings

1. Recompute the physical powers, all offsets, coordinate transforms and analytical gradients on the same states. This catches indexing and normalization mistakes.
2. Solve the problem from independent starts, checking feasibility and stopping residuals on those returns. Separate local solutions can disagree even with exact arithmetic.
3. Compare a named panel and its readout intervals. A revised design can improve on the reference or miss it. All deviations use the same sign, computed minus reference.

Run `python -B test_aperture.py` for small explicit comparisons. The released experiment drivers use no article ordinates to choose a phase, offset or stopping tolerance.
