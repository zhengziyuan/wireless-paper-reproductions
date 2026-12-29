# Numerical certificates for the instantaneous channel

These checks use the six hot-spot users (HUs), ten protected users, sixteen feeds and twenty-five RIS coefficients of the chapter experiment. Antenna gains and link attenuation enter before the following algebra. The receiver noise power in these equations is one. The 100 W constraint is on the sum across all sixteen beams. The protected target is $10^{3/10}$.

## Active beam update

Write $h_i$ for a channel row and $w_j$ for column $j$ of the beamforming matrix. Set $a_i=h_iw_i/(1+\sum_{j\ne i}|h_iw_j|^2)$ at the current point. The original quadratic transform (QT) maximizes the sum of the base-two logarithms of

$$
t_i(W)=1+2\operatorname{Re}(\bar a_i h_iw_i)
-|a_i|^2\left(1+\sum_{j\ne i}|h_iw_j|^2\right)
$$

over positive log arguments, the power ball and the protected-user second-order cones. Each protected desired signal has zero imaginary part and nonnegative real part. The independent check evaluates the desired terms, interference and power in these physical coordinates.

The implementation in [active.py](active.py) obtains a candidate from stationarity equations parameterized by positive multipliers. Write $\lambda_i$ for a log tangent slope, $\mu$ for a power price and $\nu_k$ for a protected-user price. Let $d$ concatenate $\lambda_i|a_i|^2$ and $\nu_k$. Set

$$
P=\mu I+H^H\operatorname{diag}(d)H,\qquad L=P^{-1}H^H,\qquad F=HL .
$$

Each candidate column is parallel to the corresponding column of $L$. The HU desired amplitude is $\lambda_i a_i F_{ii}/(1-d_i F_{ii})$. The protected signal amplitudes are positive variables. The equations impose $\lambda_i t_i=1$, $\nu_k F_{kk}=\gamma_k/(1+\gamma_k)$, the active power budget and the protected SINR equalities. The routine differentiates the matrix inverse and solves in log coordinates. Newton residuals are checked independently of the objective bound.

### Why the upper bound applies

The natural logarithm obeys $\log t\le \lambda t-1-\log\lambda$ for each positive $\lambda$. A feasible protected signal has nonnegative margin $|h_kw_k|^2/\gamma_k-1-\sum_{j\ne k}|h_kw_j|^2$. Adding positive multiples of these margins and the power margin to the log tangents yields a quadratic upper bound on every feasible matrix. Its negative quadratic blocks are

$$
Q_j=P-c_j h_j^Hh_j,\qquad
c_j=\begin{cases}
d_j & \text{HU},\\
\nu_j(1+1/\gamma_j)&\text{protected user}.
\end{cases}
$$

An explicitly recorded upward shift of $\mu$ makes the Cholesky factorizations possible. The check includes the remaining factor residual. If $r$ is the matrix of linear coefficients minus $Q_jw_j$ by column and $R=\sqrt{100}+\|W\|_F$, the additional change in the envelope is bounded by $2R\|r\|_F+R^2\max_j\|Q_j-C_jC_j^H\|_F$. The code adds the log-tangent difference and weighted physical margins at $W$ and converts to bits. Acceptance requires a gap no larger than $10^{-7}$ bit/s/Hz and also checks the power, protected phases, SINRs, QT inequality and monotonicity. The reported bounds use floating-point residuals. Their reliability is limited by the stated numerical tolerances.

## Passive phase update

The lifted variable is a $26\times26$ complex Hermitian correlation matrix $V$. The six affine log arguments have the form $b_i+\operatorname{tr}(B_iV)$. The [factor search](sdp_factor.py) uses unit-length rows of $X$ with $V=XX^H$. A Newton step works in real tangent coordinates. If the slack has a negative eigenvalue, the corresponding eigenvector can add a new factor column. Rank one is not imposed.

If $D$ is the objective derivative at a feasible $V$, concavity bounds the additional gain at $T$ by $\operatorname{tr}(D(T-V))$. Every feasible $T$ has unit diagonal. Therefore any $y$ with $\operatorname{diag}(y)-D$ positive semidefinite yields the upper gap $\sum_j y_j-\operatorname{tr}(DV)$. The test requires a gap at most $10^{-7}$ and checks the eigenvalues and unit diagonal. Every accepted step also checks all 1,000 Gaussian proposals and the incumbent phase. A separate expression reconstructs the received signals and rechecks the phase choice.

The correlation-matrix bound concerns the relaxed subproblem. Rounding remains a separate step, and a converged AO trajectory can be a local solution.

## Independent MATLAB implementation

[chapter_initial.m](chapter_initial.m) minimizes the total power needed to attain the sixteen initial targets. Each desired amplitude can be rotated to the positive real axis. For channel matrix $C$, positive target $\gamma_i$ and nonnegative multiplier $\lambda_i$, write

$$
A=I+C^H\operatorname{diag}(\lambda)C,\qquad
Q_i=A-\frac{1+\gamma_i}{\gamma_i}\lambda_i c_i^H c_i .
$$

If all $Q_i$ are positive semidefinite, the sum of the multipliers is a lower bound on the required power with receiver noise one. This follows by subtracting the weighted SINR margins from the objective and completing each quadratic form. The implementation uses the zero eigenvalue equations to propose multipliers, solves for the desired signal powers, and checks all the original SINRs. For a computed lower eigenvalue at least $-\delta$, replacing $\lambda$ by $\lambda/(1+\delta)$ makes every adjusted matrix equal to $(Q_i+\delta I)/(1+\delta)$. The implementation includes an additional rounding allowance and compares the resulting dual value with the actual power. The candidate must also lie inside the 100 W constraint.

[chapter_active.m](chapter_active.m) and [chapter_sdp.m](chapter_sdp.m) use the same bounds as above. Their Newton iteration counts and the selected columns of the Gaussian draw matrices are allowed to differ from Python's. [chapter_rgd.m](chapter_rgd.m) uses the original phase derivative as a scalar control every 250 iterations and at termination. It proposes unit-displacement steps and tests the fifty halvings in order. The vector evaluation screens clearly failing Armijo candidates. The scalar objective decides acceptance. An independent receiver check explicitly removes desired terms before summing interference, which avoids cancellation in high-SINR channels.
