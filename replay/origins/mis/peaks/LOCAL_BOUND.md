# How much can a nearby phase adjustment still improve the ratio?

[Per-radius bounds](local-gain.csv) · [Numerical checks](stationarity.json) · [Python derivation](local_gain.py) · [MATLAB check](check_local.m)

A positive gradient residual is useful to report, but its scale alone can be hard to interpret. We bound the largest possible gain in dB from **any feasible joint phase displacement of a specified size**. Each bound keeps all nine positions and each of the nine power floors fixed. Changing a position, relaxing a floor or restarting far away lies outside this statement.

## Which direction set enters the argument?

The $60\times60$ and $121\times121$ scans report what each finite mesh sees. Even finer sampling and local maxima found during the optimization propose accurate competitors. A separate subdivision of the full allowed angular sector bounds the final worst log ratio $m(x)$ from below by $m_*$. The upper bound on a nearby improvement uses two facts.

1. Every stored competitor is an allowed direction or a one-sided limit of allowed directions. It remains a competitor at every nearby phase vector. The worst continuous ratio can only be smaller than or equal to the ratio at that fixed direction.
2. The subdivision lower endpoint gives a conservative reference for the actual starting objective. Replacing it by a sampled minimum would exaggerate the starting performance and could produce an invalid improvement bound.

No uniqueness, angular separation, smooth motion of the peak or stability of the active set is assumed. The fixed angles measure admissible competitors at both endpoints.

## A differentiable upper envelope

Use natural log ratios $f_j$ and log power surpluses $h_k$ from [the model](METHODS.md). The nonnegative ratio multipliers $\lambda_j$ sum to one and the floor multipliers $\beta_k$ are nonnegative. For any feasible $x+d$,

$$
m(x+d)\ \le\ F(x+d),\qquad
F=\sum_j\lambda_j f_j+\sum_k\beta_k h_k .
$$

All angles in $F$ are held fixed. The term with power multipliers has the positive sign because $h_k\ge0$ is required at the candidate. Write $s=F(x)-m_*$ and $r=\|\nabla F(x)\|_2$. The first-order bound for the linear model is $s+r\rho$ on $\|d\|_2\le\rho$. To cover actual phase changes we add a curvature remainder. The same displacement affects the two layers jointly. A radius $\rho$ in radians corresponds to RMS phase change $\rho/\sqrt{656}$ radians across the two layers.

For a single fixed ray let $v(t)$ denote the scalar complex field at $x+td$. The effective phase increment at each first-layer cell equals its own increment plus the second-layer increment whenever overlapped. For $\|d\|_2=1$ the sum of absolute effective increments is at most $S=\sqrt{656}$ by the triangle and Cauchy–Schwarz inequalities. The sum of squared increments is at most 2, and their largest magnitude is at most $\sqrt2$. Consequently, on a radius $\rho$,

$$
|v'|\le S,\qquad |v''|\le2,\qquad |v'''|\le2\sqrt2,\qquad
|v|\ge L=|v(0)|-S\rho .
$$

We check $L>0$ for every contributing ray, with an additional $10^{-9}$ allowance in voltage. For $\ell=\log(\eta|v|^4)$, differentiation gives the uniform directional derivative bounds

$$
D_1=4S/L,\qquad
D_2=4(2/L+S^2/L^2),\qquad
D_3=4(2\sqrt2/L+6S/L^2+2S^3/L^3).
$$

Each regularized rival contributes $-\log(\exp(\ell)+\epsilon)$. With $p=\exp(\ell)/(\exp(\ell)+\epsilon)$ its second derivative is $-p\ell''-p(1-p)(\ell')^2$. It is bounded above by $D_2$. A bound on its absolute third derivative is

$$
D_3+\min\!\left(\tfrac14,\frac{\epsilon}{\eta L^4+\epsilon}\right)
        (3D_1D_2+D_1^3).
$$

Let $C_2,C_3$ be the corresponding positive weighted sums. The coefficient for a desired ray is its total ratio weight plus its floor multiplier. Each rival uses its own ratio weight. Let $U\ge0$ bound the largest eigenvalue of the Hessian of $F$ at the saved phases with **fixed** rivals. This differs from the step model that eliminates free rival coordinates. Two Taylor estimates give

$$
m(x+d)-m(x)
\ \le\
s+r\rho+
\min\!\left\{\tfrac12 C_2\rho^2,\;
             \tfrac12 U\rho^2+\tfrac16 C_3\rho^3\right\}.
$$

We multiply by $10/\log 10$ for the displayed dB bound. The implementation replaces negative $s$ from roundoff by zero and adds $10^{-9}$ to the log bound. The fixed-angle Hessian includes all first-layer and second-layer cross terms. The spectral check uses a shifted Cholesky factorization, its infinity-norm error and a small allowance. MATLAB uses explicit sparse overlap matrices. The bounds are numerical evaluations of the displayed inequalities with floating-point allowances. This is local evidence for the specified phases and constraints. It is neither a proof of a local maximum nor a guarantee over other schedules.

## Independent checks

~~~sh
python -B local_gain.py
~~~

In MATLAB use `check_local()` from this folder. The checker reconstructs the two spectra and both bounds at all reported radii.

## Scale of the result

At the [protected 851 phase pair](floor851-fixed.json) the smallest participating voltage magnitude is about 14.7902. The largest eigenvalue of the fixed-rival Hessian is about 0.841684. This curvature can be positive along arbitrary directions even when the moving-rival log objective has negative curvature on its much smaller space of tied, feasible directions. The **critical** block in the phase record stores the latter Hessian with its sign reversed.

The [numerical envelope](local-gain.csv) gives additional gain of at most 0.007968 dB for any joint phase move of norm at most 0.05 radians with the same nine positions and power thresholds. The radius corresponds to 0.11185° RMS over the shared 656 phases. At norm 0.10 radians the bound grows to 0.053073 dB. Each calculation already includes the uncertainty from the fixed-design lower endpoint. These are upper limits on possible improvements. No phase move attaining such gains is assumed.
