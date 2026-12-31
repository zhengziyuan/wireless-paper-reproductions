# Equations and corrections

[Return to the figures](README.md) · [Parameter evidence](PROVENANCE.md)

The two statistical designs share the same constraint set. Write $T\in\mathbb R^{N\times 2}$ in wavelengths. Each row lies in a box and is at least half a wavelength from every other row. With direction matrix $U$ and $H=\exp(2\pi i T U^T)$ entrywise, define $S=H^H H$, normalized gains $g_i=P\beta_i/\sigma^2$ and $q=\kappa/(1+\kappa)$. The mean specular power fraction is $q$. Power $P$ here is in watts.

## Slow design, fast service

The long-term MRT criterion is the sum of $\log_2(1+D_i/L_i)$, where

$$
c=N(2\kappa+1)/(1+\kappa)^2,\qquad D_i=g_i^2(N^2+c),
$$

$$
L_i=N\sum_j g_j + \sum_{j\ne i} g_i g_j(c+q^2|S_{ij}|^2).
$$

For ZF set $A=[I/(1+\kappa)+q S/N]^{-1}$, $r_i=A_{ii}$, $\eta_i=g_i(N-M)/M$. The slow surrogate is the sum of $\log_2(1+\eta_i/r_i)$. Antenna positions optimize these deterministic criteria only. A shared normalization across the instantaneous channel sets MRT to total power $P$. For ZF, use a nulling direction of unit norm per user and $P/M$ per stream. The empirical average of log rates has its own curves.

[Historical solver](archive.py) carries the scripts' last accepted lower model per sweep. The previous approved [minorants](../../strict/validation/two-timescale-ma-20261229/models/block_moves.py) provide all MRT and ZF steps. The two-coordinate subproblem uses a linearized spacing polygon. If $x$ is the current element, $b$ another element and $s$ the update, the inner approximation is

$$
2(b-x)^T s\ \leq\ \|x-b\|^2 - (1/2)^2 .
$$

A successful support test bounds the concave surrogate's optimality gap on the full polygon. The scalar [fallback](coordinate_exact.py) also checks vertices and edges. The maximum eigenvalue for a real symmetric curvature with diagonal $a,c$ and off-diagonal $b$ is $(a+c+\sqrt{(a-c)^2+4b^2})/2$. The positive sign follows directly from the characteristic polynomial. The original scripts use a matrix eigenvalue call. With only one user both slow criteria are constant in the positions. The implementation records this as zero moves.

## Whole-array gradient

A faster optional refinement updates the feasible array jointly. It targets the same slow objective. The derivative below uses natural logarithms inside the matrix weight $B$.

For MRT let $w_i=D_i/[L_i(L_i+D_i)]$ and
$B_{ij}=-q^2g_i g_j(w_i+w_j)S_{ij}$ for $i\ne j$, $B_{ii}=0$.
For ZF let $w_i=\eta_i/[r_i(r_i+\eta_i)]$ and
$B=(q/N)A\operatorname{diag}(w)A$.

Using $dS=dH^H H+H^H dH$ and $dH=2\pi i H\odot (dT U^T)$ gives

$$
\nabla_T f = \frac{4\pi}{\ln 2}\operatorname{Im}\!\left[(H B)\odot H^*\right]U,
$$

where $*$ in this expression means entrywise conjugation. The sum of the gradient rows must vanish since a common translation changes only the users' phase references. [Derivative tests](gradient_test.py) compare every coordinate with fourth-order centered differences and with the tangent of the original one-element model.

[Refinement](accelerate.py) uses SLSQP with exact derivatives of the objective and all pair distances. It keeps the starting point when an optimizer produces an infeasible or lower-value result. Choosing between candidates uses the design criterion alone. At a returned array we fit nonnegative multipliers only on constraints with slack at most $10^{-7}$. We report the maximum stationarity and complementarity residual. The tolerance is $10^{-4}$ with a primal tolerance of $2\times10^{-9}$. A hard stop at 320 steps remains a cap even if an endpoint is feasible. These are local checks. No global optimum is asserted.

## Nonnegative power for fixed-array ZF

For $G$ equal to the instantaneous channel divided by the noise standard deviation, let $c_i$ be the squared norm of row $i$ of $G^\dagger$. With user power $p_i$, the rate is $\log_2(1+p_i/c_i)$. If $\sum_i p_i\le P$ is the sole constraint besides the log domain, stationarity gives

$$
p_i=(P+\sum_j c_j)/M-c_i.
$$

This can assign negative power to a weak direction. The physical program adds $p_i\ge0$. The solution is $p_i=[\nu-c_i]_+$ with $\nu$ chosen to spend $P$. The QR-based solver and a separate SVD plus active-set calculation check the same allocation. The physical rate is compared with the plotted point. The other value is identified as a relaxation in the exports.

Fixed MRT keeps the normalized columns of $G$ and varies the powers. [The reconstructed quadratic transform](qtransform.py) sets real normalized amplitudes $x\ge0$, $\|x\|\le1$. For frozen receive scalars the transformed signal terms have form $t_i=1-y_i^2+2a_i x_i-\sum_j E_{ij}x_j^2$ with $a_i,E_{ij}\ge0$. We optimize $F=\sum_i\log_2 t_i$ and require positive arguments. A first-order upper bound on the gap is $\|[\nabla F]_+\|_2-\nabla F^T x$. A single frozen problem is concave. The overall iteration remains local.

## Correlated scattering and the ZF dimensions

The preprint, arXiv 2410.05912v2, Section V, p. 11 uses an antenna-side $N\times N$ covariance in Eq. (65). The diagonal user factors in Eqs. (69) and (71) are $M\times M$. The direct product with the antenna covariance has inconsistent dimensions for the rectangular arrays. In addition, correlated rows do not generally give independent observations in the usual central Wishart model. We retain the same channel and derive a conditional evaluation, implemented in [correlation.py](correlation.py).

Let $h_i=\mu_i+\sqrt{c_i}\,S_a^{1/2}z_i$ be column $i$ divided by noise standard deviation, where $S_a$ acts on antennas and $z_i$ are independent proper complex Gaussians. Condition on all columns except $i$. Let $Q$ contain an orthonormal basis of their orthogonal complement. Then $X=(P/M)\|Q^Hh_i\|^2$ is the desired instantaneous ZF SINR. Diagonalize $Q^HS_aQ=V\Lambda V^H$. The projected dimension is $N-M+1$. Set

$$
a_\ell=(P/M)c_i\Lambda_{\ell\ell}, \qquad
d_\ell=(P/M)|[V^HQ^H\mu_i]_\ell|^2 .
$$

By integrating each independent complex Gaussian coordinate, the conditional Laplace transform is

$$
L(t)=\prod_\ell\frac{\exp[-td_\ell/(1+ta_\ell)]}{1+ta_\ell}.
$$

Thus the conditional log rate is $\int_0^\infty e^{-t}(1-L(t))\,dt/(t\ln2)$.
The conditional mean inverse SINR is $J=\int_0^\infty L(t)\,dt$ when the projected rank exceeds one. Jensen's inequalities give

$$
\log_2(1+1/J)\le E[\log_2(1+X)\mid G_{-i}]
\le \log_2(1+\sum_\ell (a_\ell+d_\ell)).
$$

These inequalities hold for each conditional law. The final result still averages over simulated interfering columns. An inequality for a conditional expectation need not bound an individual draw. Integrating on the log scale uses separate 24- and 48-node Gauss–Legendre rules per interval. We show their disagreement and the analytical omitted-tail bounds separately. Quadrature disagreement is an empirical accuracy check.

For MRT the correlated correction uses the fourth moment of the desired norm and the second moment of each interference term from [the explicit moment expansion](../../strict/validation/two-timescale-ma-20261229/models/SCATTERING.md). As in the i.i.d. case a ratio of expected powers is an approximation to the ergodic log rate. Keep the empirical log-rate series separate.


## Full precoder and a stronger fixed-array control

For the historical iterative baseline, scale $H$ by $\sqrt P/\sigma$ and use $\|W\|_F\le 1$. An unrecorded convex feasibility initialization leaves several valid choices. We select the minimum-norm matrix with $\Re(h_i^Hw_i)\ge10^{-6}/\sqrt{10^{-3}}$ for each user, equivalent to the saved branch's scaling. Each column is a positive multiple of its own channel. The experiment rejects a seed exceeding the power limit.

For a frozen complex auxiliary $y_i=(h_i^Hw_i)/(1+\sum_{j\ne i}|h_i^Hw_j|^2)$ write $c_i=y_i h_i$. The argument of user $i$'s transformed log is

$$
t_i=1-|y_i|^2+2\Re(c_i^Hw_i)-\sum_{j\ne i}|c_i^Hw_j|^2.
$$

The variational identity $\ln t_i=\min_{u_i>0}(u_i t_i-1-\ln u_i)$ and the nonnegative power price $\nu$ give a small dual. For fixed $u,\nu$ the maximizing column is

$$
w_j=\left(\nu I+\sum_{i\ne j}u_i c_i c_i^H\right)^{-1}u_j c_j .
$$

[The small dual solver](quad_beam.py) uses analytic sensitivities of these linear systems. The derivatives of the dual are $t_i-1/u_i$ and $1-\|W\|_F^2$. Before accepting an iterate, the code rescales if necessary and checks positivity of every log argument. It bounds the primal gap of the concave subproblem by $\|\nabla F\|_F-\Re\operatorname{tr}((\nabla F)^HW)$ for $F=\sum_i\log_2 t_i$. The tolerance is $2\times10^{-7}$ bit/s/Hz. The historical label FPA-OPT names an iterative comparison in the original figures. The label supplies no certificate of global optimality.

[Stronger baseline](fast_fixed.py) uses normalized weighted MMSE updates. In a noise-normalized channel let $s_i=h_i^Hw_i$, $d_i=1+\sum_{j\ne i}|h_i^Hw_j|^2$, $u_i=s_i/d_i$ and $z_i=|s_i|^2/[d_i(d_i+|s_i|^2)]$. Allow a common beam scale and normalize after updating. The weighted-MSE quadratic is minimized by solving

$$
\left(\sum_i z_i h_i h_i^H+\left(\sum_i z_i\right) I\right) \widetilde W
=H\operatorname{diag}(u_i).
$$

Indeed, putting the unknown common gain on the receive scalars converts the noise term to $\|\widetilde W\|_F^2\sum_i z_i$. The previous precoder with unit scale is feasible. Normalization paired with the corresponding receive-scale change preserves the achieved weighted-MSE improvement. The implementation verifies rate ascent after every update. Restriction to MRT columns leaves one real coefficient per stream. A stationary point for one initialization need not be the best point. The full-beam benchmark tries MRT, regularized ZF, water-filled ZF and the power-optimized MRT solution below. It also includes the best single-user beam. The caller records all caps. This second baseline has its own numerical budget and is kept separate from the historical comparison.

### Active streams and a stronger MRT baseline

The MRT power allocator needs an additional check. If $p_i=x_i^2$ and an amplitude $x_i$ has gone to zero, the chain rule gives $\partial f/\partial x_i=0$ independently of whether activating user $i$ would help. A first-order test in amplitudes then has a blind spot.

The [support search](power_challenge.py) uses power fractions $p_i\ge 0$, $\sum_i p_i=1$ and unit-norm channel directions $v_j$. With $H$ already scaled by $\sqrt P/\sigma$, set

$$
C_{ij}=1+|h_i^Hv_j|^2,\quad d_i=C_{ii}-1,\quad B=C-\operatorname{diag}(d).
$$

The objective in nats is $\sum_i[\ln(Cp)_i-\ln(Bp)_i]$. Its gradient on the simplex can be written as $a-b$ with

$$
a_i=\frac{d_i}{(Bp)_i},\qquad b=C^T\left[\frac{d_i p_i}{(Bp)_i(Cp)_i}\right]_i .
$$

The extra ones account for the normalized noise since $\sum_i p_i=1$. The weighted MSE update in powers is $p'_i\propto p_i(a_i/b_i)^2$. It is cheap to run this step in parallel for every nonempty subset of the streams. We take 48 updates per face and retain the best feasible result or previous candidate. A missed first-order test triggers Newton steps on the active face. With $C_1$ and $B_1$ formed by dividing each row of $C$ and $B$ by the corresponding element of $Cp$ and $Bp$, the Hessian in nats is $B_1^TB_1-C_1^TC_1$. We restrict the Newton solve to zero-sum directions with strictly negative reduced curvature. Otherwise we transfer power toward a better user. Line search respects the simplex, and a full-simplex SLSQP step provides a fallback. For $g=(a-b)/\ln 2$ the largest directional derivative toward a feasible simplex point is $\max_i g_i-p^Tg$. We report tolerance $10^{-5}$ and all misses. This directional test establishes local first-order accuracy only. A complete search over supports still leaves a nonconvex continuous optimization within each support.

The full fixed-array solver also starts from this MRT solution. It keeps the best evaluated beam separately for each instantaneous channel. A feasible mobile solution that beats an ordinary fixed-array MRT or ZF beam may still be below a full fixed-array precoder with optimized stream powers. Report both comparisons.

## Two interpretations of a position error

In the [observation-error experiment](measurement.py) let $x$ be the true position. The slow decision sees $x+\varepsilon$ and the instant precoder sees the true channel at $x$. Only the zero point reuses the original terminal solution. All positive error levels trigger a new statistical design. In the [motion experiment](sensitivity.py) the sequence is reversed. The controller chooses positions at $x$, and the instantaneous channel sees $x+\varepsilon$. In both protocols each Cartesian component is uniform on $[-a,a]$. Directions of the perturbations are reused as the amplitude $a$ changes. The historical projection is unchanged by sign changes in $X$ and $Z$. With componentwise symmetric perturbations it suffices to use the positive representative of each of these coordinates. The model updates path loss and steering direction and holds the standardized diffuse field common. It is a paired sensitivity test, without a pathwise mobility model.

For an antenna command error bounded by $\delta$ separately on each axis, every displacement has norm at most $\sqrt 2\,\delta$. A command inside the window by $\delta$ on each face and separated by $1/2+2\sqrt 2\,\delta$ therefore remains feasible under every allowed pair of actuator errors. This is a sufficient reserve. We use the worst value $\delta=0.05$ at every abscissa. Using the same reserve at zero error exposes the cost of robustness.


## A second-order check on slow designs reaching their limit

[Curvature check](curvature.py) revisits only the first-order policy's flagged endpoints. It starts a separate constrained trust-region solve using array coordinates, the analytic MRT Hessian and the exact pairwise constraint Hessians. The spectral phases for users $i,j$ can be written as $s_a=\exp(2\pi i t_a^T d)$ where $d=u_j-u_i$ and $S_{ij}=\sum_a s_a$. Direct differentiation gives the $a,b$ antenna block

$$
\nabla^2_{ab}|S_{ij}|^2=8\pi^2\left[\Re(s_a s_b^*)-
\mathbf{1}_{a=b}\Re(s_a S_{ij}^*)\right]dd^T.
$$

Multiply by the same interference coefficients as in $L_i$ to obtain $\nabla^2L_i$. The sum-rate Hessian in nats is

$$
\sum_i \left[\left(L_i^{-2}-(L_i+D_i)^{-2}\right)\nabla L_i \nabla L_i^T
-\frac{D_i}{L_i(L_i+D_i)}\nabla^2 L_i\right].
$$

The implementation checks it against finite differences of the first derivative. It reevaluates feasibility, first-order stationarity, complementary slackness and the slow criterion before accepting a result. Summaries retain the initial pass, the alternative result and its independently recomputed physical rate. Using a second-order solver is a way to handle flat directions and active constraints. We still test first-order conditions at the endpoint.


For a finite-barrier endpoint, a near-contact can have a small positive slack and still carry a non-negligible multiplier. The [contact solver](contacts.py) checks the remaining cases explicitly. Denote the active slacks by $s$ and their row Jacobian by $A$. It solves

$$
\begin{bmatrix}
\nabla f(x)+A(x)^T\lambda\\ s(x)
\end{bmatrix}=0,\qquad
J=\begin{bmatrix}
\nabla^2 f(x)+\sum_i\lambda_i\nabla^2s_i(x)&A(x)^T\\
A(x)&0
\end{bmatrix}.
$$

It proposes contacts at five slack thresholds spanning $10^{-7}$ through $0.025$, adds violated constraints and removes constraints with inadmissible multipliers. It checks the initial candidate, the finite-barrier candidate and a third candidate when two opposing wall rows can satisfy the minimum spacing. On each wall the antennas are ordered by their horizontal coordinate. Adjacent horizontal distances of at least half a wavelength then imply separation for all pairs on that wall. The vertical distance already separates opposite rows. This restriction supplies another starting point. The final stationarity and spacing tests use the full two-dimensional constraints.

Select only candidates meeting the original primal and dual tolerances whose statistical objective has not decreased beyond $10^{-9}$. The later simulated rate is absent from this choice. Both stages preserve flagged and unsuccessful candidates. The separate table column `polished` includes the accepted substitutions.

