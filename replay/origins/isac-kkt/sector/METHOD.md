# Fitting two angular windows with a fixed physical installation

[Experiments](README.md) · [Angular integration](solid.py) · [Covariance solver and bound](covariance.py) · [Independent field evaluation](check_solid.m)

This is a new question after the [original weighted sum-rate study](../README.md). The two marked samples, the full 66-direction grid and the angular area are different observables. Keep the chosen base-station and surface orientations, all propagation taps and the surface phases. Replace only the complex precoder. Retain the achieved SINR of **each** communication user and the unscaled power in **each** of the two marked directions, to numerical tolerance. The remaining degrees of freedom can reshape the pattern between samples.

## Angular measure

Let $u$ be the direction with azimuth $a$ and elevation $e$. Integrate uniformly in solid angle $d\omega=da\,d(\sin e)$ over one full turn in azimuth and $-45^\circ\le e\le45^\circ$. The target $D(u)$ is one on the same two windows and zero elsewhere. The azimuth and elevation intervals in degrees are $[18,36]\times[18,36]$ and $[126,144]\times[0,18]$. Let $A=\int D^2\,d\omega$ and $\Omega=\int 1\,d\omega$. We use the same far-field aperture response and half-space visibility rule at directional exponent 2. The centre separation of 10 m equals 100 wavelengths. A coarse angular grid can sample the interference fringes poorly. The original azimuth grid also samples both endpoints of a full turn.

For a fixed pose the effective transmit response at $u$ is a column $f(u)$ of length 4, including the coherent reflected path if present. Write $F(u)=f(u)f(u)^H$. The emitted power is $P(u)=\langle F(u),S\rangle$, with $S=WW^H$, $\operatorname{tr}S=1$ W, and $\langle X,Y\rangle=\operatorname{Re}\operatorname{tr}(X^H Y)$. Nonnegative scale $\tau$ fits the pattern to the unit target. The normalized squared error is

$$
E=\min_{\tau\ge0}\frac1A\int(\tau P-D)^2\,d\omega
 =1-\frac{(\int DP\,d\omega)^2}{A\int P^2\,d\omega}.
$$

The direct field and the reflected field are added before squaring. Every point in both windows contributes to the numerator, including locations where $P$ is very small. The denominator includes the entire band. Integrating an unweighted grid over elevation would change the measure. Uniform azimuth nodes are periodic and offset by half a step. The denominator uses Gauss–Legendre ordinates for $\sin e$. The numerator uses separate tensor Gauss–Legendre rules in the two windows. The low and high integration orders are $(1536,384,96,48)$ and $(2048,512,144,72)$. The first two counts describe the band. The last two apply to each window. The high order defines the finite problem. The low order provides a numerical sensitivity check. Agreement of two quadratures gives no rigorous bound on integration error.

## A quadratic objective with 16 real coordinates

Represent a Hermitian matrix by its real diagonal and $\sqrt2$ times the real and imaginary parts of its strict upper triangle. This representation preserves the real Frobenius product. Write $a(u)$ for the vector representing $F(u)$. Accumulate

$$
M=\int a a^{\mathsf T}\,d\omega,\qquad
b=\int D a\,d\omega,\qquad
C=\int F\,d\omega.
$$

Let $X_1,X_2,X_s$ denote positive semidefinite Hermitian covariances of the two user signals and the sensing signal, all multiplied by the unknown fitted scale. Let $Z=X_1+X_2+X_s$ and $z$ be its real vector. For nonzero $Z$, recover $\tau=\operatorname{tr}Z$ and $S=Z/\tau$ in the 1 W setting. The objective becomes the convex quadratic

$$
f(z)=1+(z^{\mathsf T}Mz-2b^{\mathsf T}z)/A.
$$

The scale and covariance can now be chosen together without a ratio. $M$ is a sum of positive outer products. The zero point represents error 1 and is unnecessary whenever the incumbent illuminates a set of positive target area.

For user $i$ let $H_i=h_ih_i^H$, let $\gamma_i$ be the original SINR, and take noise power $N=0.001$ as in the base experiment. The sensing waveforms also interfere. The required SINR and target powers $p_j$ lead to linear inequalities

$$
\begin{aligned}
\langle H_i,X_i\rangle
&\ge\frac{\gamma_i}{1+\gamma_i}
       \left(\langle H_i,Z\rangle+N\operatorname{tr}Z\right),\\
\langle F_j,Z\rangle &\ge p_j\operatorname{tr}Z.
\end{aligned}
$$

Zero thresholds are automatic. The two sampled targets have coordinates $(36^\circ,27^\circ)$ and $(144^\circ,9^\circ)$. The original solution supplies a feasible point. The optimization requires three small positive semidefinite cones, independent of the number of quadrature nodes. The implementation scales rows to unit Euclidean length and maps each complex cone to a real symmetric cone of order 8. The optimizer is only a source of candidates. The residual and bound checks operate on the physical variables.

## Why rank relaxation costs no user streams

For $s_i=h_i^H X_i h_i>0$ set $v_i=X_ih_i/\sqrt{s_i}$. Otherwise use zero. Cauchy–Schwarz in the seminorm induced by $X_i$ implies $v_iv_i^H\preceq X_i$. Also $|h_i^H v_i|^2=s_i$. The difference $Z-\sum_i v_iv_i^H$ is positive semidefinite and has at most four nonzero eigenvalues. Factor it with the four available sensing columns, append these to the two data columns, and divide all six columns by $\sqrt{\tau}$. Total covariance, each desired power and therefore each interference-plus-noise denominator are preserved. This argument depends on having the four sensing columns and an interference model determined by total and desired power. It would need revision for a transmitter restricted to two streams.

Small numerical eigenvalue defects are clipped. If needed, [the recovery code](covariance.py) uses the tangent space of the unit-power sphere to correct tiny constraint violations, then normalizes and checks the actual communication and target signals again. A rejected candidate cannot displace the original design.

## Lower bound for each finite problem

Write $L$ for the row-normalized homogeneous inequality matrix on the stacked covariance vectors $x$, so $Lx\ge0$. For any real test vector $v$, take the tangent lower bound of the quadratic at $v$. For any multipliers $y\ge0$, subtract $y^{\mathsf T}Lx$. The remaining linear part has three Hermitian coefficient matrices $Y_k$, given by one copy of $2(Mv-b)/A$ per block minus the corresponding block of $L^{\mathsf T}y$.

The target integral and the energy integral use different nodes. A continuous least-squares inequality cannot by itself justify clipping the discrete error at zero. At an optimum let $t=\sqrt{z^{\mathsf T}Mz/A}$. Since all service constraints are homogeneous, varying the overall scale at an optimum gives $b^{\mathsf T}z=At^2$ and $f_*=1-t^2$. These identities also hold for the zero optimum. Apply Cauchy–Schwarz **only on the band nodes** shared by $C$ and $M$ to obtain

$$
\lambda_{\min}(C)\operatorname{tr}Z
\le \langle C,Z\rangle
\le t\sqrt{\Omega A}.
$$

Write $B=\sqrt{\Omega A}/\lambda_{\min}(C)$, $d=v^{\mathsf T}Mv/A$ and $k=B\max(0,-\min_j\lambda_{\min}(Y_j))$, allowing for a small downward eigenvalue adjustment. The tangent bound and positive semidefinite blocks give

$$
1-t^2=f_*\ge 1-d-kt,\qquad
0\le t\le \frac{k+\sqrt{k^2+4d}}2.
$$

Whenever $d+k\le1$, the last bound implies $t\le1$. In that case the simpler $1-d-k$ is a valid lower bound and $B$ bounds the trace. Otherwise the code uses $1-[(k+\sqrt{k^2+4d})/2]^2$ without clipping. With $C$ positive definite the band energy of every trace-one covariance is bounded away from zero, so the best scalar is finite. If $b=0$ exactly, no allowed positive semidefinite covariance illuminates any target node. The best scale is zero and the returned beam is the original one. Its discrete error is one and no division by the norm of $b$ is needed. A nonzero but very small $b$ also admits the tangent at zero, with the actual, possibly nonzero residual correction.

Both numerator support area and band area are computed analytically. The verification code reconstructs all three matrices, checks the smallest eigenvalue of $C$, and applies a downward allowance to the numerical minimum eigenvalue. This is a floating-point check for the specified quadrature, mechanical angles, surface phases and service floors. It supplies no global bound on optimizing the latter controls or on the continuous integral itself.

## Bounding correlation before subtracting its square

One way to lose numerical precision is to subtract two large terms in the tangent inequality. The [additional support argument](support.py) first bounds $t$ directly. Keep the same normalized rows, vector $v$ and multipliers $y$. For any optimum $x$ with corresponding sum $Z$,

$$
\begin{aligned}
\sum_i\langle Y_i,X_i\rangle
 &=2(v^{\mathsf T}Mz-b^{\mathsf T}z)/A-y^{\mathsf T}Lx\\
 &\le 2t(\sqrt d-t).
\end{aligned}
$$

The inequality uses Cauchy–Schwarz for the positive semidefinite matrix $M$. There are two ways to lower-bound the left hand side.

1. All three matrices dominate $\lambda I$ for $\lambda=\min_i\lambda_{\min}(Y_i)$. In addition to $\operatorname{tr}Z\le Bt$, there is a lower bound $\operatorname{tr}Z\ge Ft$, with $F=\sqrt{A/\lambda_{\max}(M)}$. Indeed, $At^2\le\lambda_{\max}(M)\lVert Z\rVert_F^2$ and the Frobenius norm of a positive semidefinite matrix is at most its trace. Both signs of $\lambda$ matter.
2. All three matrices dominate $\mu C$ for $\mu=\min_i\lambda_{\min}(C^{-1/2}Y_iC^{-1/2})$. Here $0\le\langle C,Z\rangle\le\sqrt{\Omega A}\,t$. Working relative to $C$ can greatly reduce the effect of a small negative eigenvalue.

Use the stronger of the two estimates. For $t>0$ divide by $t$, and include the zero optimum explicitly. The result is

$$
\begin{aligned}
k'&=\min\big\{\max(-\lambda B,-\lambda F),\
                 \max(0,-\mu)\sqrt{\Omega A}\big\},\\
t_{\max}&=\max(0,\sqrt d+k'/2),\qquad
f_* \ge 1-t_{\max}^2 .
\end{aligned}
$$

The numerical implementation subtracts $2\times10^{-12}(1+\lVert g\rVert_2+\lVert y\rVert_2)$ from each diagonal before using an eigenvalue, with $g=2(Mv-b)/A$. It subtracts another $2\times10^{-12}$ times one plus the combined Frobenius norm in the transformed coordinates for $\mu$. Cholesky factors and Hermitian square roots give the same generalized eigenvalues. The [MATLAB calculation](check_interval.m) uses a Cholesky factor of $C$. Python uses a factor of its inverse. These are numerical allowances, not interval arithmetic. The independent errors are in [per-channel records](support-native/).

### Finding useful test vectors

The proof accepts **any** $v$ and any nonnegative $y$. Start with the original witnesses. For an unresolved gap normalize a direction $r$ so that $r^{\mathsf T}Mr=A$. We use the previous witness and the covariance actually transmitted as separate directions. With $v=\alpha r$, minimize $\alpha\ge0$ under $Y_i\succeq0$ and $y\ge0$. Each $Y_i$ is affine in these variables. A local sequential quadratic programming pass tries to reduce the smallest-eigenvalue defects. For a simple eigenvalue and unit eigenvector $u$, its directional derivative is $u^H(\mathrm dY_i)u$. A repeated eigenvalue need not be differentiable. Every proposed value goes through the same full matrix check.

For a wider search let $Q$ contain eigenvectors of $M$ with eigenvalues $e_j$ above $10^{-13}\lambda_{\max}(M)$. Choose

$$
v=Q\,\operatorname{diag}(\sqrt{A/e_j})\,p,\qquad
\min_{p,\,y\ge0}\ \lVert p\rVert_2^2
\quad\text{subject to}\quad Y_i(v,y)\succeq0 .
$$

Only $y$ is sign constrained. By construction $d=\lVert p\rVert_2^2$. Dropping tiny eigenvalues restricts this search, while the final test uses the full matrix $M$. The three dual cone variables also suggest transmit covariances. We can recover a beam from them by the same rank argument. No solver status alone certifies either endpoint. For each draw we keep the better verified lower bound and the best verified feasible beam separately.

### Keeping nonnegative physical margins

The original experiment accepts normalized service errors down to $-10^{-8}$. The [second implementation](feasible.py) additionally requires **nonnegative** re-evaluated margins on the generation backend. This matters for comparing a feasible upper endpoint with a bound on the problem with the exact original thresholds. It retains the original beam as a fallback.

To repair a small violation, normalize $W$ and find a short correction $D$ with $\operatorname{Re}\operatorname{tr}(W^HD)=0$. The directional derivative of $\lVert h^HW\rVert_2^2$ is $2\operatorname{Re}\operatorname{tr}((hh^HW)^H D)$. Combine this formula for one data column and for all columns to differentiate the user inequality. Project the resulting rows onto the tangent space, normalize them, and form $Jd\ge r$ in real coordinates. The closest vector to zero subject to these half spaces is either zero or the minimum-norm solution on one of the active subsets. To see this, project zero onto the affine space of the active equalities. A smaller norm in that space would permit a short feasible step from the optimum, since the other inequalities have strict slack. Enumerating the at most 15 nonempty subsets is inexpensive here. In the repair loop the current point violates at least one cushioned constraint.

After every step normalize the beam and evaluate the nonlinear constraints again. A tiny positive SINR can be much smaller than ordinary floating-point tolerances. The second cushion scales down with such a threshold while keeping the original threshold intact. A candidate with a negative measured margin, excessive step, or worse integrated objective cannot replace the incumbent. The independent MATLAB comparison allows $10^{-10}$ on normalized service residuals to account for a different order of evaluation. A tiny nonnegative SINR does not ensure a useful communication rate.


### A final search on the original complex matrix

If the checked interval still has width above $7\times10^{-7}$, `polish_interval` tries `match` with the feasible incumbent and the original beam (once if identical). This step works directly on $W$ and does not impose rank constraints on lifted variables. The sphere $\|W\|_F^2=1$ fixes total power. Using the notation in the first two sections, let $z$ denote the real coordinates of $WW^H$, set $s=b^{\mathsf T}z$, $h=z^{\mathsf T}Mz$ and let $\mathcal H$ convert real coordinates to a Hermitian matrix. The objective is the negative correlation with a positive numerical scale,

$$
f(W)=-\frac{100s}{\sqrt{Ah}},\qquad
\nabla_W f=-\frac{200}{\sqrt{Ah}}\mathcal H\left(b-\frac{s}{h}Mz\right)W .
$$

The expression for the gradient uses the real Frobenius inner product. At positive correlation, maximizing the correlation minimizes the fitted NMSE. At zero correlation the correlation itself can still provide a search direction when its square has zero derivative.

For a user with threshold $\gamma$ impose the homogeneous inequality

$$
|h_i^H w_i|^2-\frac{\gamma}{1+\gamma}
\left(\|h_i^H W\|_2^2+\sigma^2\|W\|_F^2\right)\ge0.
$$

For a marked direction with required physical power $p$ use $\|f_j^H W\|_2^2-p\|W\|_F^2\ge0$. The gradients follow from the same power derivative as in the preceding section. A zero threshold needs no search constraint. Positive thresholds get a relative cushion of $5\times10^{-13}$ in this search. Rescaling the rows improves conditioning. SLSQP has a 300-step cap and a function tolerance of $10^{-13}$. Its exit status is never an optimality certificate.

The unmodified candidate and two small tangent corrections must each pass the unscaled physical checks to compete for the upper endpoint. A useful covariance ray can also improve the support direction on the lower-bound side. Rechecking the support inequality is independent of the primal feasibility of the vector used to find that direction. The saved interval uses the strongest verified bound and the best physically accepted beam. See [the changes by channel](checked.csv) and [the interval records](certificates/bounds.csv).

