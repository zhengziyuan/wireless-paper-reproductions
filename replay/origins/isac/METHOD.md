# Joint orientation, phase and beam design

## Physical model

The two Euler rotations move each element and steer its directional gain. For array A let R = Rx Ry Rz, element offset d, center c, normal n = R e₃ and path direction u. Its response uses

$$
\sqrt{G_0}\,\mathbf1_{\{n^Tu>0\}}(n^Tu)_+^{b/2}
\exp\left(\mathrm i\frac{2\pi}{\lambda}u^T(c+Rd)\right).
$$

Only the visible branch is exponentiated in the b = 0 case. A separate sensitivity run reproduces the old two-sided b = 0 behavior. [channels.py](channels.py) specifies the units and input ordering. [model.py](model.py) builds the direct columns H, passive-side columns G and shared two-path BS–RIS matrix B. The effective columns are

$$
F=H+B\,\mathrm{diag}(\theta)G.
$$

The first K columns serve users. The other 66 give the sensing directions. W contains K data streams and M sensing streams. All of them enter the transmit-power budget and user interference except the user’s own desired stream. For the sensing columns, let p be the 66 squared row norms of the received streams and d the two-spot target mask. The score is

$$
U=\sum_{k=1}^K\log_2(1+\mathrm{SINR}_k)
-\rho\frac{\|p-\iota d\|^2}{\iota^2\|d\|^2}.
$$

Write v = 1/ι. Minimizing the error over v gives v = (dᵀp)/(pᵀp) for positive overlap. Evaluating the residual as vp − d avoids a large explicit ι. A zero-overlap line-search trial receives the limiting unit penalty only for screening. We require positive overlap on every reported design.

## Why the W update changed

For fixed rotations and phases, let hₖ be the effective channel, sₖ = hₖᴴwₖ the desired complex amplitude, Iₖ the sum of the **other** stream powers plus noise, and Tₖ = Iₖ + |sₖ|². Computing interference by excluding the desired term avoids subtraction between nearly equal numbers. At the current iterate, the dual transform and quadratic transform give a lower model of communication utility with terms

$$
-\mathrm{tr}(W^HQW)+2\mathrm{Re}\,\mathrm{tr}(C^HW),
\quad Q=\sum_k\frac{|s_k|^2h_kh_k^H}{(\ln 2)I_kT_k},
\quad C_k=\frac{h_ks_k}{(\ln2)I_k}.
$$

The additional sensing-stream columns of C are zero. In this convention the complex conjugation is already in Cᴴ. Substituting the conjugate of sₖ in C changes the derivative. Let g be half the real Euclidean gradient of the **positive** weighted sensing loss, and L the coefficient of the quadratic term in its upper model. Its linear contribution to utility at the current W is LW − g. The constrained candidate Z solves

$$
[Q+(L+\nu)I] Z = C + LW - g,\qquad
\nu\ge 0,\quad \nu (\|Z\|_F^2-P_B)=0.
$$

The archived implementation used a conjugated linear coefficient and the opposite sign for the sensing contribution. The [common-input test](changes.py) keeps the old b = 0 convention, the same W, unit phases, both arrays fixed, a common frozen ι, the same global curvature and the same number of updates. It changes the two terms separately and together. It uses one numerical QCQP solver in all four tests, isolating the mathematical difference from solver tolerances.

| First block on 500 initial designs | First-step decreases | Decreasing steps out of 25,000 | Final block returns below start |
|---|---:|---:|---:|
| Historical coefficients | 84 | 1,011 | 1 |
| Correct linear term only | 309 | 3,169 | 100 |
| Correct sensing sign only | 69 | 822 | 0 |
| Both changes | 0 | 0 | 0 |

The largest normalized gradient mismatch after both changes was below 2.85 × 10⁻¹⁴. A decrease here means more than 10⁻¹⁰ in the fixed-scale score. The historical implementation also compared proposed block returns to the incumbent and could reject them. The table measures the formulas at a common first block. It cannot establish the path of every historical run. See the [five individual array sizes](changes.json).

## Faster updates with explicit safeguards

1. **Beamforming.** [beam.py](beam.py) diagonalizes Q before adding the positive shift L. This preserves small shifts that can disappear when added to large diagonal entries. The reciprocal beam norm is increasing and concave in the dual shift. Newton steps from zero solve the active power equation. Each update checks the power and complementarity conditions. The global curvature for a frozen v is bounded by
   $$
   L_{\max}=\frac{2\rho}{\|d\|^2}
   \sum_j [3P_B v^2\|f_j\|^4+v d_j\|f_j\|^2].
   $$
   The initial trial is one forty-eighth of that bound. Later trials use 0.65 times the last accepted coefficient. The solver checks the actual majorization inequality at the candidate, increasing L by a factor of four if needed. It checks the profiled score once more after normalizing the beam. Scaling a nonzero W up to the available power leaves profiled NMSE unchanged, scales all signal and interference powers together and leaves thermal noise fixed.
2. **Passive array.** [design.py](design.py) transports the preceding tangent vector and gradient to each new phase on the unit circle. In the angle basis the transport factor is the cosine of the phase difference. Polak–Ribière directions with insufficient ascent or excessive norm restart at the gradient. A normalized complex retraction preserves unit modulus. The actual objective must satisfy an Armijo increase.
3. **Orientation.** The adjoint in [model.py](model.py) differentiates the rotated element coordinates, gain, direct channels and both ends of the bridge. At a box face only the feasible component contributes. The step uses the curvature of the minimized negative objective, −sᵀΔg. The historical field names referred to degrees and one solver could feed raw bounds into radian trigonometry. The archived zero bounds are unaffected. This study converts every plotted bound from degrees to radians once.
4. **Scale and initialization.** The scale is optimized analytically after candidate changes. We initialize the traditional orthogonal beams and sensing identity at the actual power. A 1 W initialization, if carried straight over to 26 dBm, would use 2.512 times that budget. The solver also tests regularized zero forcing with a small sensing component, coherent per-user reflection starts and deterministic poses throughout the legal box. Both-rotatable starts include each single-array family. All scores use the target utility on the same channel.

The b = 0 visibility boundary is discontinuous. In this branch we skip new orientation candidates within 10⁻⁹ of a grazing cosine. The joint ascent can keep the orientation fixed for a line search after ten unsuccessful backtracks. These restricted steps are counted. A zero angular step at a visibility jump does not establish stationarity. No claim of smooth stationarity across such a jump is made.

## Independent and transferred solutions

Each raw design has up to 12 alternating cycles. One cycle uses four improved QT/MM steps, four Riemannian phase steps when a RIS is present, and three projected angle steps when a rotation is free. An early outer stop needs three successive relative utility changes below 10⁻⁵. The relative denominator is 1 + absolute previous utility. These inexact block budgets are a new experiment. The recovered branch used 50 beam steps, up to 500 phase and 500 orientation steps per cycle, and up to 6,000 outer cycles.

The independent solution then uses up to 360 [joint steps](polish.py) with nine limited-memory secant pairs. It normalizes W on the power sphere, uses phase and rotation coordinates scaled by 6 and 0.18, projects trials into the physical box and tests sufficient ascent on every accepted step. Four consecutive relative changes below 10⁻⁶ after at least eight steps count as an objective stop. Three consecutive failed line searches cause a separate stall return. The score table records the earlier AO results, joint improvements, line searches, caps and physical residuals. A valid finite-budget return can miss either stop. We retain it in the averages and report the misses.

The optional [candidate comparison](records.py) retains every independently optimized design for each channel. It tests only compatible geometries, gain conventions, user counts and presence or absence of the reflecting surface. A candidate's allowed rotation box must fit inside the request's box. W is rescaled by the square root of the power ratio, and the signal and interference components are rescored at the requested power and weight. The sensing overlap scales with power. A transfer to a lower budget is eligible only if it still passes the 10⁻¹⁴ overlap guard. This operation uses **the same seed** in the compatible bank. There is no comparison across independent channels and no fitting to panel coordinates.

The optional comparison gives a finite set of feasible designs. For increasing power or wider rotation bounds this set guarantees that the selected utility cannot drop. At a fixed feasible set, increasing the sensing weight cannot increase the selected NMSE or selected rate. These are properties of the selection procedure. Use the independent curves to assess performance before this extra sharing. The finite set does not certify a global optimum.

## Quantifying sensitivity to iteration choices

Two additional experiments separate the effects of the update schedule and the stopping policy.

**Fixed scale within one cycle.** [frozen.py](frozen.py) implements the block order of Algorithm 4. It starts from a power-feasible orthogonal communication matrix and sensing identity with zero angles and unity phases. At each cycle it computes ι once, holds it fixed during four QT/MM beam steps, four circle-constrained conjugate-gradient steps and three projected rotation steps, then records the value with the newly optimized ι. Inapplicable blocks are skipped. It uses the conservative global curvature and a 56-step scalar bisection to solve the power constraint. A feasible beam matrix can have power below the budget at a fixed scale. The diagnostics therefore retain utility before and after normalizing the final beam to full power and recomputing the optimal scale.

The comparison fixes 12 cycles. It covers all six schemes at 30 dBm and b = 0 or 2, plus all five historical fixed-pose two-sided cases. The fixed-scale and revised alternating methods share maximum block counts. Their starting-point selection, scale schedule and curvature choices differ. Only the separate beam-coefficient test isolates the two changes of sign and conjugation. These computations implement the article’s mathematical operations under explicit budgets. They do not recover an exact historical toolbox trajectory.

**Tighter continuation.** [budget.py](budget.py) restarts directly at each previously returned design on 18 settings, using a fresh secant history and the identical objective and channel. The extra budget is 720 steps. The continuation uses at least 12 steps, six consecutive relative changes below 10⁻⁸, and up to 28 line trials. The three-failure stall rule is unchanged. The 100 channels per setting are retained regardless of the original stop flag. The released primary values stay unchanged. A later improvement on a state that had already stopped quantifies the limits of a short relative-objective test.

## Sampling and interpretation

The spotlight objective uses a sparse 11 × 6 grid. We also ask what the **same** designs illuminate between those 66 directions. For eight first-channel examples with b = 2, [angular_grid.py](angular_grid.py) analytically collapses the bridge and RIS phases into a second matrix of effective aperture weights. For a test direction u the stream voltages are

$$
a_B(u)^H W + a_R(u)^H\mathrm{diag}(\theta)^H B^H W.
$$

The two aperture centers remain separated by 10 m, equal to 100 wavelengths. Their coherent cross terms can oscillate on a scale much finer than one degree. The implementation first checks the reduced field on the original 66 directions. It then estimates the integrals

$$
A=\int_{\text{spots}} p(u)\,d\Omega,\quad
B_2=\int_{\text{field}}p(u)^2\,d\Omega,\quad
D=\int_{\text{spots}}1\,d\Omega,\qquad
\mathrm{NMSE}_\Omega=1-\frac{A^2}{B_2 D}.
$$

The integration variables are azimuth and sine of elevation. We use periodic azimuth midpoints and Gauss–Legendre elevation nodes on the full field. The two spotlight rectangles are integrated individually with tensor-product Gauss–Legendre rules. The first pass uses 1,536 × 384 nodes on the full field and 96 × 48 per spot. The second uses 2,048 × 512 and 144 × 72. The difference between these two estimates is reported as a numerical sensitivity check. It is not a rigorous quadrature error bound.

This diagnostic changes both the angular sampling and the integration measure. It cannot be substituted for the paper's discrete NMSE. The code retains the coarse-grid designs and reports the additional metric separately, with no optimization or selection on the finer grid.

## 中文方法摘要

三类设计变量分别是基站的复波束矩阵、RIS 的 36 个单位模相位、两面阵列各三个机械旋转角。转动会同时改变阵元坐标、方向增益和反射链路两端的信道。通感效用中的缩放系数可解析消元，实际计算用缩放系数的倒数，避免内积很小时直接构造极大尺度。

波束更新采用二次变换和局部上界检查。把复内积的共轭位置与感知损失的符号统一后，固定起点、固定尺度的对照显示两处修改应配合使用。相位更新在单位圆上搜索，旋转角在弧度盒约束内做投影梯度上升。为了处理零姿态时完全遮挡、局部导数也为零的情形，优化前额外比较确定性分散姿态。两面都可旋转时也包含单面可旋转的候选初值。

主曲线先独立求解，再额外比较同一信道下其他合法配置给出的已有候选。复用后扩大可行域时效用保持单调，这一性质来自候选集合的包含关系。直接评价算法与旋转结构时，应查看复用前的结果以及对应的配对差值。图上若有局部反向变动，原始独立结果照常保留。

补充实验保留了论文的每轮固定尺度顺序，另外从主实验的返回设计继续以更严阈值求解。这两项分别回答更新顺序和迭代停止对结果的影响。稠密角域积分单独评价 8 个既有设计在采样点之外的波束表现。所有分析都保留原定离散网格上求解的主要结果。

## A regression at the overlap guard

The profiled optimum needs positive target overlap. We check that the unscaled dot product exceeds 10⁻¹⁴ in the physical units of this simulation, in addition to checking the objective. This small numerical guard does not guarantee good sensing. The weighted objective can still prefer a communication design with NMSE extremely close to one.

Setting 264, seed 36, exposed an edge case in this reconstruction. The first BS angle was 0.7292402032337644 radians after the alternating pass. Dividing by the optimization coordinate scale 0.18 and multiplying back moved it by one floating-point spacing. The target dot product changed from 1.000000000549 × 10⁻¹⁴ to 9.99999998069 × 10⁻¹⁵. The rate and NMSE were unchanged to the displayed precision. No joint step was accepted. Repeating the search with four different trial floors gave the same three unsuccessful searches, because the shift happened when encoding the input.

We retain the original physical coordinates if no step was taken and this round trip alone fails the terminal guard. The failure count is retained. The final scale guard still applies and an invalid accepted step would cause an error. Overlaps are serialized with round-trip precision so a printed value cannot conceal which side of the guard it lay on. See the [diagnostic values](coordinate-check.json), the [implementation](polish.py) and [regression test](test_isac_origin.py).

## Controls for interpreting differences from the plots

The [intervention table](interventions.csv) pairs 558 ordinates by figure, scheme and coordinate. Columns ending in `fixed` hold every terminal beam, phase and orientation at its original value. Other columns use separately optimized controls. Changes from different interventions can interact. The columns are separate comparisons and cannot be added to obtain a unique explanation of a historical difference.

* **Angular response.** For b = 0, a front-only gain of 2 integrates to a mean of one over the sphere. A fully isotropic response at gain 1 keeps the same spherical mean. The old response at gain 2 on both sides doubles the mean. [adjustments.py](adjustments.py) first rescales both apertures to gain 1 on the entire sphere, then to 2. The first contrast measures the change of angular support at equal total gain. The second changes total gain at fixed support. A separate run reoptimizes with both sides at gain 2. All three changes keep the random coefficients fixed.
* **Link normalization.** The earlier independent reconstruction used unit variance for each path. For a fixed-design sensitivity, multiply the regenerated direct and bridge coefficients by √200 and the RIS–user coefficients by √20000. This follows their individual variances 0.005 and 0.00005 in the recovered NMSE branch. Receiver noise stays at 0.001. A beam optimized under the original channel scales can be a poor match to the much stronger cascaded path. The resulting values quantify parameter sensitivity at the same design.
* **Scale and weight.** The three plotted quantities use the same terminal state. Figs. 2–16 use ρ = 10. In Fig. 17 the weight follows the specified 37-element list. No fitted weight is used. In the recovered MATLAB solver the scale could be clipped to [10⁻⁸, 10⁸]. A previous scale was kept if the target dot product or squared pattern norm was below 10⁻¹². The [parameter records](parameters.json) count the terminals where this last rule needs an unavailable preceding scale. The new reconstruction evaluates the exact positive optimum.
* **Initialization.** The [ordinary-start comparison](attribution.py) disables only geometric screening. The beam, phase, rotation and joint algorithms, their budgets and their input channels are otherwise the same. Paired effects after screening, after the alternating passes and after joint improvement are reported separately for the 17 selected settings.
* **Recovered W coefficients.** At the five archived fixed apertures, the old pair and corrected pair use the same two-sided gain, 50 beam steps per pass, final block rejection rule, independent 16-step circle search and at most 32 alternating cycles. Both use the same eigenbasis power solver. An objective stop can occur from cycle three when the absolute change divided by 1 plus the magnitude of the preceding value is below 10⁻⁵. The source used up to 500 phase steps and 6,000 cycles. The controlled comparison retains the shorter common budget, displays the pre-normalization pass scores and separately records the normalized terminal states used in MATLAB. It isolates a change of formulas, with no assumption that an unavailable line-search trajectory can be recovered.
* **Missed stops.** [restart.py](restart.py) takes all 2,149 primary misses and resets the secant history at their physical endpoints. It allows a single extension of up to 720 joint steps and 36 line trials per step, with the same four-change threshold of 10⁻⁶. Each original stop remains as recorded. The new means in the intervention table retain all 100 original channel indices, substituting extended values only for these earlier misses. This targeted experiment does not estimate the gain from extending every successful run.

## 有限预算下如何理解偏差

图形参考线、原始缓存、独立复算与补测分别保留。能证实使用同一份结果表的只有图 8–10 的固定阵列线。对照矩阵将方向增益的前后半空间、球面平均增益、抽头方差、接收噪声、目标缩放、用户反射链路、初始化以及迭代停止分开讨论。多个因素同时变化时，不把每一列误差的减少当作能相加的贡献率。

对 2,149 个原先未满足联合停止条件的终态，保留原始行和种子，再单独给一次有界迭代。未补测的已过状态仍取原结果。这样可以检查整条曲线对未过项的敏感程度。对任意一个已过状态继续求解是否还有收益，另看 18 个设置、每组全部 100 个样本的更严阈值试验。

## A geometry check without an optimizer

For a fixed planar BS and no reflected sensing path, all attainable sampled powers belong to a low-dimensional real vector space. With half-wavelength spacing, element differences (j, k), direction u and front gain g, its columns can be written

$$
g,\quad g\cos\!\left[\pi(j u_x+k u_y)\right],\quad
g\sin\!\left[\pi(j u_x+k u_y)\right].
$$

The gain here includes only the angular factor. A common positive scale does not affect the span. Relaxing the coefficients to arbitrary real numbers removes the covariance and power constraints. The residual after least-squares projection of the desired pattern onto this space, divided by the norm of the pattern and squared, is a lower bound L on direct-only NMSE. With the old two-sided b = 0 law the same power appears at each pair of opposite elevations. Minimizing the sum of the front and back errors gives the stronger direct-only bound (1 + L)/2 for that model.

The compact [projection test](coplanar.py) checks all unrotated direct-only returns against these bounds. It also tests every front-only user-off realization with no common visible bridge ray. If the empirical blocked fraction is f, the mean user-off error must be at least fL. The independent [covariance relaxation](../../strict/validation/rotatable-isac-20261229/curves/README.md) gives tighter bounds for the front-only model. A plane mirror still imposes the 0.5 floor in the two-sided fixed-array case even with a reflecting surface. These are conditional checks on how a reference scheme is interpreted. Satisfying a bound alone does not identify the implementation that produced a plotted point.

## A regression at the beam curvature limit

The ordinary-start control at setting 45, seed 89, exposed a second implementation issue in this reconstruction. A limit of 17 trial curvatures could be exhausted before actually testing the theoretical upper curvature. The seventeenth trial used 118.901 and exceeded its majorizing model by 0.00333. The global bound was 2,317.144. An earlier error message incorrectly described the failed local trial as a failure at the global bound.

[The beam routine](beam.py) now tests the full global bound once in that situation, using the same loss inequality and physical screening. It still raises an error if that last test fails. Only [this recorded case](checks/cold-809.json) needed the extra trial among the 1,700 ordinary starts. All previously completed controls and primary results had passed before reaching this branch. The deep self-test also includes a deliberately small prior curvature and a high sensing weight to exercise the fallback.
