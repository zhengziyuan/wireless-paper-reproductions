# Certificates for the instantaneous beam update

[Beam equations](beam_equations.py) · [Phase and beam loop](aperture.py) · [Initialization controls](initial-check.json) · [Fixed-input controls](reference-check.json) · [MATLAB beam update](../../hotspot-instantaneous-20261229/chapter_active.m)

## Beam normalization

Write the stacked downlink rows as $C=\sqrt{P/\sigma^2}\,[H;G]$, $V=W/\sqrt P$, and $Y=CV$. The first $u=6$ rows serve the hotspot. The remaining ten serve protected users. The constraint on $V$ is $\lVert V\rVert_F^2\le 1$. On row $j$ let $s_j=Y_{jj}$, $e_j$ be the row with its diagonal entry zeroed, and $r_j=(1+\lVert e_j\rVert_2^2)^{1/2}$. This normalization leaves all SINRs unchanged.

At the previous beam set $a_j=s_j/r_j^2$ on hotspot rows. If the unnormalized parameter is supplied, multiply by $\sqrt{\sigma^2}$. The concave quadratic-transform objective is $f(V)=\sum_{j\le u}\ln t_j$, with

$$
t_j = 1 + 2\operatorname{Re}(\overline{a_j}s_j) - |a_j|^2 r_j^2.
$$

The domain requires $t_j>0$. The gap from $1+\mathrm{SINR}_j$ to $t_j$ equals $r_j^2|a_j-s_j/r_j^2|^2$. Check equality at the input, and check the inequality at the output. Protected rows require $\operatorname{Im}s_j=0$ and $\operatorname{Re}s_j/\sqrt{\gamma_j}\ge r_j$.

## How the equations propose a beam

For positive power multiplier $\mu$ and positive row weights $x$, define

$$
R=(I+C^H\operatorname{diag}(x)C)^{-1} C^H,\qquad
T=CR,\qquad h_j=x_j T_{jj}.
$$

The code solves linear systems to form $R$. On the hotspot rows take $\alpha_j=1/(\mu t_j)$, $x_j=|a_j|^2\alpha_j$. With this substitution, stationarity gives $V_{:j}=R_{:j}\alpha_j a_j/(1-h_j)$. On a protected row the proposed beam is $V_{:j}=R_{:j}b_j$ for real $b_j>0$. The equations enforce all of the following.

* $1+2h_j/(1-h_j)=1/(\mu\alpha_j)+|a_j|^2 r_j^2$ on the hotspot.
* $h_j(1+1/\gamma_j)=1$ and $|s_j|^2=\gamma_j r_j^2$ for protected users.
* $\lVert V\rVert_F^2=1$.

There are 27 real unknowns in log coordinates. Differentiating the inverse gives $\partial T_{ij}/\partial\log x_k=-x_k T_{ik} T_{kj}$. The [tests](test_aperture.py) include central differences for the resulting Jacobian. A warm start can be discarded, and the same equations can be solved again from a cold start or by nonlinear least squares. Each proposal must pass the same tests. A root-finder status alone cannot admit a beam.

## Independent upper bound

Use the proposed $V$ to choose constant multipliers $\lambda_j=2\mu x_j r_j(V)$ for the protected rows. For any other point $Z$ in the log domain consider

$$
L(Z)=f(Z)+\mu(1-\lVert Z\rVert_F^2)+
\sum_{j>u}\lambda_j\left(\operatorname{Re}s_j(Z)/\sqrt{\gamma_j}-r_j(Z)\right).
$$

On the feasible set $f(Z)\le L(Z)$. The SOC slacks and $f$ are concave, and the quadratic term contributes $-\mu\lVert Z-V\rVert_F^2$ to a first-order upper bound. Write $D$ for half the real gradient of $L$ at $V$, with complex coordinates paired by the real Frobenius product. Completing the square gives

$$
\sup_{\text{feasible }Z} f(Z) \ \le\
L(V) + \lVert D\rVert_F^2/\mu .
$$

The implementation also bounds the absolute contribution of each complementary slack term separately. Divide the total by $\ln 2$ for bit/s/Hz. The code requires both this envelope and the primal residual below $10^{-8}$, alongside the equation residual and the transform and monotonicity checks. These are floating-point tolerances. A small dual gap does not remove any primal violation.

## Initial SOCP and controls

For minimum power, impose the same SOC constraints on **all** users with initial hotspot targets $10^{-3}$ and protected targets $10^{0.3}$. The solve enforces $h_j(1+1/\gamma_j)=1$ for every row. Find nonnegative powers $b$ from

$$
\left[\operatorname{diag}\!\left(T_{jj}^2(1+1/\gamma_j)\right)-|T|^{\circ 2}\right]b=\mathbf{1},
\qquad V_{:j}=R_{:j}\sqrt{b_j}.
$$

Superscript $\circ 2$ denotes entrywise squaring. Apply the same gradient bound to the negative power objective, using unit multiplier on the quadratic and $2x_j r_j$ for each SOC. Check the 100 W cap, all desired phases and every SINR. Also compare the normalized power with $\sum_j x_j$.

On the four preserved realization inputs the maximum difference from the archived initialization power is below $1.24\times10^{-8}$ W. Sixteen fixed-input checks cover an initial, intermediate, stopped and direct-channel beam for each realization. The maximum surrogate objective difference from the earlier CLARABEL method is below $10^{-7}$ bit/s/Hz. Equality of the entire nonconvex trajectories is not assumed.

## Phase update

The [phase solver](../../hotspot-instantaneous-20261229/sdp_factor.py) proposes a correlation matrix and evaluates a tangent bound over the full semidefinite cone. The rank may increase. Each step requires a certified gap of at most $10^{-7}$, checks the diagonal and spectrum and rounds all 1,000 complex Gaussian columns. Selection includes the incumbent, and candidates outside the logarithm domain cannot win. The [native implementation](../../hotspot-instantaneous-20261229/chapter_passive.m) independently forms the lifted matrices, constructs the positive semidefinite square root and selects a feasible phase. The bounds apply to individual convex subproblems. They do not certify global optimality of alternating optimization.

## A failed cold start at 20,000 elements

The first beam update after the two-stage phase design stalled on Twister draw 137 (zero based). The raw log equations at the last accepted Newton iterate have maximum residual 131.074 and reciprocal condition estimate $4.99\times10^{-21}$. The line search at step 9 found no descent. The first run therefore ended before this draw was counted. [The failure record](restart.json) gives the input, failed log variables and residual, and the later certified update. Channel and beam entries are binary64 hex strings in column-major order. The shared stream digest identifies the draw.

The native solver preserves the original warm and cold Newton steps. When the first cold start has no descent, a second initialization increases the protected-user prices and the power price by the same factor $\exp(\min(4,\frac12\ln(P_\mathrm{trial}/100)))$ while the trial power exceeds 100 W, for at most 12 rescalings. The ratios between these prices are fixed during this adjustment. The rescaling only supplies an initial guess. The 60 Newton iterations per attempt, 35 step halvings, equation threshold $2\times10^{-12}$, primal checks and $10^{-7}$ dual bound are unchanged. A rejected solution never becomes a reported beam. The final column of `active` counts prior rejected attempts.

The retry produced a surrogate value of 2.6437295862624 bit/s/Hz with native dual gap below $6.69\times10^{-11}$. The [independent Python control](check_restart.py) reconstructs the failed residual and solves the same convex subproblem. In the saved comparison, the two surrogate values differ by $2.80\times10^{-14}$ and the updated true rates by $5.71\times10^{-13}$ bit/s/Hz or less. The complete draw was subsequently verified, including the phase test, all beam updates and the terminal physical constraints. Run `python -B check_restart.py` or `[out,q]=replay_aperture(20000,137)` to inspect this example.

