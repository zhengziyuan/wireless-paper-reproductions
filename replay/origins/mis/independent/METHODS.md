# Joint support updates for sliding apertures

This implementation optimizes the communication problem in base MATLAB. It estimates a feasible worst-user scheduled SNR using a search over the phases of two passive layers. User scheduling changes the displacement of the second layer. The phases remain common to every user.

## Phase law

For row $r$ and column $c$, both indexed from zero, the response of user $k$ is

$$
A_{k,rc}=\exp\{i\pi\sin(45^\circ)(c\cos\alpha_k+r\sin\alpha_k)\}.
$$

Azimuths $\alpha_k$ span $-60^\circ$ to $60^\circ$ with equal steps. Columns advance first in the exported phase vectors. A transposition of both layers realizes the alternative interpretation of the axes in the article. When only one row is present, the responses of the two azimuths $\pm\alpha$ coincide. We solve for one representative and expand the user vectors on output. A valid multiplier vector places the combined weight on the first representative.

The first panel contains $M$ coefficients $\phi_j$ of unit modulus. The second contains $N$ coefficients $\theta_q$ of unit modulus. For displacement $d$, let $P_d(q)$ identify the first-panel cell covered by second-panel cell $q$. The array field equals

$$
h_{kd}=\sum_j A_{kj}\phi_j+
   \sum_q A_{k,P_d(q)}\phi_{P_d(q)}(\theta_q-1).
$$

The overlap term is evaluated by translating a local steering pattern. The [algebraic checks](mis_probes.m) also build each full aperture and multiply by the steering matrix. The physical score is $0.01\min_k\max_d|h_{kd}|^2$. Each user chooses a best displacement independently of the others. The position of the first maximum breaks ties. A zero second panel has no overlap. Complete fixed overlap has one displacement, and any product of the two unit-modulus layers can be represented as a single layer. These two cases use the stationary control for the first panel.

## Convex support calculation

Choose a best displacement for each user and hold it while proposing a step. Write $a_k=|h_k|$. Rotate each contribution to $h_k$ by $e^{-i\arg h_k}$. Collect the $M$ rotated contributions as the first part of row $B_k$. Append the $N$ contributions at the selected overlapped cells, ordered by their second-panel indices. Both layers therefore receive the derivative at every overlapping cell.

For a vector $y$ of multiplicative unit-modulus updates to both panels, use the surrogate

$$
L_k(y)=a_k+\operatorname{Re}[B_k(y-\mathbf1)]
       +\tau\sum_j\operatorname{Re}(y_j-1).
$$

At a covered cell the exact updated contribution contains the extra product $(y_j-1)(y_{M+q}-1)$. Its real contribution after rotation has magnitude bounded by $(|y_j-1|^2+|y_{M+q}-1|^2)/2$. Every first-panel cell is covered at most once and $|y_j-1|^2=2(1-\operatorname{Re} y_j)$. Consequently $\tau\ge1$ yields a global lower model of the new scheduled amplitudes. A smaller value is useful to propose longer steps. The code always checks the actual field at all displacements before accepting an improvement.

Let $w$ be a nonnegative vector of unit sum on the users, and $C=\tau\mathbf1^\top+w^\top B$. The weighted surrogate maximizes over the unit circles at $y_j=e^{-i\arg C_j}$. The following convex function is an upper bound on the worst-user surrogate for every $w$.

$$
D(w)=w^\top a+\sum_j(|C_j|-\operatorname{Re} C_j).
$$

Away from zero coefficients the gradient is $a+\operatorname{Re}[B(y-\mathbf1)]$. The Hessian is $V\operatorname{diag}(1/|C_j|)V^\top$ with $V_{kj}=\operatorname{Im}(B_{kj}y_j)$. [The dual solver](mis_dual.m) uses a regularized Newton step on the active simplex face and can add a user with the lowest gradient. Boundary steps remove zero-weight users. A descent edge supplies a fallback. The reported inner gap $w^\top\nabla D-\min_k(\nabla D)_k$ bounds the dual suboptimality by convexity and measures the difference between $D$ and the worst surrogate at the proposed phases. The outer search tests true scheduled amplitudes even when an inner tolerance is missed.

The dual calculation bounds a local step. It supplies no global optimality guarantee for the physical phase problem.

## Equalizing the active users

Let $x$ contain the angles of both layers. On the current schedule set $f_k=K a_k^2/M^2$, and let $J$ have rows $\nabla_x f_k^\top$. The common amplitude weights $w$ propose squared-power weights $v$ by normalizing $w_k/a_k$ to unit sum. With $\ell=2K/M^2$,

$$
J_{kj}=-\ell a_k\operatorname{Im} B_{kj}.
$$

For a fixed nonnegative simplex vector $v$, put $u_k=a_k v_k$. The weighted Hessian includes a mixed derivative from the two factors in each overlapped cell,

$$
H=\ell\left\{
\operatorname{Re}(B^H\operatorname{diag}(v)B)
-\operatorname{diag}(\operatorname{Re}(B)^\top u)
-\begin{bmatrix}0&X\\X^\top&0\end{bmatrix}
\right\},\qquad
X_{jq}=\sum_{k:P_{d_k}(q)=j}u_k\operatorname{Re}B_{k,M+q}.
$$

The [corrector](mis_correct.m) freezes the support $I=\{k:v_k>10^{-9}\}$ and the scheduled offsets. Write $V=J_I$ and $a_*=\min_{k\in I} f_k$. The first-order stationarity equations and a common active value give an approximate Newton system,

$$
\begin{bmatrix}
H-\eta I_p&V^\top&0\\
V&10^{-10}I_{|I|}&-\mathbf1\\
0&-\mathbf1^\top&0
\end{bmatrix}
\begin{bmatrix}\Delta x\\v_I^{\rm new}\\\Delta t\end{bmatrix}
=
\begin{bmatrix}0\\a_*\mathbf1-f_I\\-1\end{bmatrix}.
$$

Here $p=M+N$. A common incident phase leaves all powers unchanged. To control null directions, $\eta=10^{-7}\max(1,\|H\|_\infty)$. Large angle changes, appreciably negative new weights or nonfinite results stop this proposal. Small negative weights are clipped and the weights are normalized again. Every candidate must improve the true minimum after scheduling over **all** offsets. If a trial worsens a previously unscheduled user, the incumbent is retained. Central differences of $J^\top v$ at fixed offsets check the Hessian including the mixed block.

## Reading the certificate

The certificate reproduces the selected offsets, the user simplex weights and both tests

$$
\|v^\top J\|_2\le10^{-5},
\qquad
v^\top(f-\mathbf1\min_k f_k)\le10^{-6}.
$$

If the amplitude weights fail these tests, the final audit tries a minimum-norm mixture on users within $10^{-6}$ of the minimum and three mixtures on the full simplex. The latter use the augmented rows $[J_k,\rho(f_k-\min f)]$ for $\rho=3,10,30$. Of the five candidates the audit keeps the one minimizing the larger residual after division by its tolerance. The stored multipliers allow a reader to recompute either diagnostic directly from the final phases. The tests assess first-order balance for a fixed selected schedule. Even an exact first-order point can be suboptimal. At a tie between offsets, another maximizing offset may have a different derivative. The dense audit also counts users with offsets within $10^{-9}$ in SNR, and cases where their combined multiplier exceeds $10^{-9}$.

Every reported solution is chosen by physical score. The search keeps a stronger feasible solution even if its final balance test fails. A termination reason records the event ending the loop. A separate pass flag records the certificate at the returned point. They can differ after a final accepted step or a replacement of the multipliers.

## Bounding every stationary competitor

A strong sliding design can beat a weak stationary run for two different reasons. To separate a genuine gain in the model from a possible loss in stationary optimization, we also compare with a bound valid for **all** stationary phases at the same geometry. Figure 10 has an additional square stationary competitor with the same total number of cells. It receives its own bound.

For any user simplex weights $p$ and positive cell weights $t$ of mean one define

$$
C=\operatorname{diag}(\sqrt{p})A\operatorname{diag}(1/\sqrt{t}),
\qquad \lambda=\lambda_{\max}(CC^H).
$$

For every stationary phase vector $\phi$,

$$
\min_k |(A\phi)_k|^2
\le \|\operatorname{diag}(\sqrt{p})A\phi\|_2^2
\le \lambda\sum_j t_j|\phi_j|^2
=\lambda M.
$$

Thus $0.01M\lambda$ bounds its worst-user SNR. The [weight search](mis_upper.py) begins with uniform weights and tries 384 multiplicative updates. It downweights users with large positive eigenvalue derivatives and upweights cells with large negative derivatives. A soft average in the leading eigenspace smooths near ties. Reflections restore the symmetries of the angular grid and the rectangle. Only the smallest bound **evaluated with the true largest eigenvalue** is saved. The search needs no phase solutions or figure values. Its convergence affects tightness alone.

The [witnesses](fixed-bounds.json) contain $p,t$ and the two bounds obtained from the uniform and retained weights. [NumPy](mis_upper.py) and [MATLAB](mis_bounds.m) both check the cell-space matrix

$$
\lambda\operatorname{diag}(t)-A^H\operatorname{diag}(p)A
$$

for positive semidefiniteness with numerical tolerance $10^{-8}$. MATLAB also reconstructs $\lambda$ from the smaller user-space matrix. We flag a gain beyond an upper bound only with a margin greater than $10^{-6}$ in linear SNR. The analytical inequality holds exactly. These matrix checks use floating-point arithmetic and carry no interval enclosure.

The same bound gives a usually loose check of a movable solution. Pick a user attaining the minimum for the first-layer phases before overlap. Replacing any $N$ unit terms can increase its amplitude by at most $2N$. With $U$ the stationary SNR bound for the first panel, the scheduled score cannot exceed
$0.01\min(M,\sqrt{U/0.01}+2N)^2$.
An aperture with only one permitted displacement uses $U$ directly.

## Starting phases and finite budgets

The geometric seed is

$$
20261130+37(((67r+c)67+h)67+w)+K
$$

for a first layer of shape $(r,c)$ and a movable layer of shape $(h,w)$, including $(0,0)$ for the stationary problem. [Screening](mis_screen.m) uses a local MATLAB MT19937 stream, block size 64 and 6,000 initial vectors. The first vector matches a single ray. In each block, one in four starts targets a random coherent superposition of the rays. The matched ray replaces the very first such start. For movable designs another quarter targets a superposition at independently randomized offsets. Other phases start uniformly on the unit circle. The block size is part of the reproducibility protocol.

For each of 24 updates, the current amplitudes $a_k$ at the best offsets determine the nonnegative vector

$$
u_k=\max\left(0,1+\frac{\min_j a_j-a_k}{b}\right),
\qquad b=\frac{M}{\sqrt K}\max(0.10,0.70\,0.885^i).
$$

Normalize $u$ to Euclidean norm one. The angular ascent direction is the weighted derivative of amplitudes, $-\operatorname{Im}(u^\top B)$. Update the momentum by adding this direction to 0.58 times the previous momentum. Multiply the phases by the complex exponential of the momentum with angle scale $0.38-0.29i/24$, for update indices $i=0,\ldots,23$. The stored score of a start is its highest true minimum SNR over all 25 evaluations. The running mean in the output follows the actual iterates and need not be monotone.

The eight highest-scoring starts undergo local refinement. A movable case has a ninth trial at the stationary phases and $\theta=\mathbf1$. A refinement may use up to 240 outer steps. Each step takes at most 48 dual iterations, with gap target $10^{-10}M$ and a backtracking limit of 24 candidate lengths. The surrogate begins at $\tau=0.8$. Full accepted steps reduce it by a factor of 0.78 down to 0.025. An accepted shortened step doubles it up to 1.5. A failed search over ten geometric lengths retries the next outer iteration at 1.3 if the previous value was below 1.2. A failure at a larger value ends the search. Every twelfth outer step near balance can try at most five Newton systems. A success advances the outer loop. Each trial stores the numbers of solves, early exits, rejected lengths and accepted corrections. The final state includes all phase pairs and diagnostics for the selected trial.

## Sensitivity to the number of starts

The [budget table](budgets.csv) uses the nested first 200, 300, 768, 2,400, 4,800 and 6,000 screening vectors in exactly that order. Each row reports the best score so far, its fraction of the full screening peak, the sample mean of the individual best scores and their sample variance with denominator $p-1$. These statistics precede local refinement and the extra stationary trial. The starts share a design and follow several initialization rules, so the variance describes the pooled scores.

The last two columns estimate the sensitivity of the **maximum** under repeated draws from the observed initiation classes. Retain the deterministic anchor of score $z_0$. For each remaining class $g$, let $\widehat F_g$ be its empirical distribution over the full pool and $n_g(p)$ its count at budget $p$. Independent sampling with replacement within each class yields the conditional distribution

$$
\Pr\{\max Z\le z\mid\text{observed pool}\}
=\mathbf1_{\{z\ge z_0\}}\prod_g\widehat F_g(z)^{n_g(p)}.
$$

[The calculation](mis_prefix.m) differences the sorted CDF exactly. A small [exhaustive enumeration](mis_prefix_test.m) checks both the stationary and movable cases, including repeated scores. The resampled mean and standard deviation are conditional estimates. They cannot quantify unobserved upper tails or uncertainty in the final refined optimum.

## Curvature-scaled correction

The primary search gave 30 selected states missing at least one first-order threshold. Simply continuing for as many as 2,400 extra outer steps left one of those unresolved. We then tested a different local update on **all** 30 original endpoints and the same eight passing controls. This is a post hoc numerical study. The comparator and the curvature step start independently from the same saved phases. The study uses the identities of the continuation cases, with no reuse of their newly optimized phases.

At each iterate let $v$ be the candidate weights, $f$ the normalized powers and $s=f-\mathbf1\min f$. Take an eigendecomposition of the weighted Hessian $H=V\Lambda V^\top$ at the current schedule. Define the positive metric

$$
R=V\operatorname{diag}\left(\max\{|\Lambda_{ii}|,\rho\max(0.01,\|\Lambda\|_\infty)\}\right)V^\top.
$$

This gives a concave shared quadratic model of the minimum normalized power. The positive floor regularizes the direction of common phase rotations and other weakly determined directions. An angular step $p$ solves the local model approximately by minimizing a convex quadratic over simplex weights $u$,

$$
\max_p\min_i\{s_i+J_i p-\tfrac12p^\top R p\},
\qquad
\min_{u\ge0,\;\mathbf1^\top u=1}
\left(s^\top u+\tfrac12u^\top JR^{-1}J^\top u\right),
\qquad
p=R^{-1}J^\top u.
$$

An active-face Newton iteration updates the weights. A violating vertex can enter the face. The dual gap is the difference of the weighted and smallest gradient components. The initial direction has a maximum attempted change of 0.35 rad. Up to two further directions use the observed nonlinear remainder at fixed offsets to adjust the local intercepts. Their trial steps allow at most 0.40 rad. Each candidate is assessed by evaluating every displacement. A rejected set of proposals permits twelve shorter steps along the first direction.

The regularization ratio begins at $10^{-3}$. A success without backtracking scales it by 0.6 down to $10^{-5}$, and a line search triples it up to 10. With no increase at the largest ratio the correction stops. [The implementation](mis_metric.m) permits up to 240 iterations with at most three weight solves per iteration and $4L+16$ steps per solve for $L$ distinct users after any exact mirror reduction. A dense eigendecomposition costs more than a regular support update. Iteration counts alone cannot establish a timing advantage.

[The balanced table](balanced.csv) replaces only the primary states missing a threshold. Every replacement has to pass the same two tests and retain at least the primary solution's feasible score up to arithmetic tolerance. No choice is made between the two follow-up methods by comparing their scores. Keep [the original table](pairs.csv) for equal-budget evaluations and [the continued states](continued/cases.json) for iteration sensitivity.
