# Bounding rates before any channel is drawn

This argument is for the instantaneous channel law in the [chapter configuration](../configuration.json). It assumes independent channel realizations with the specified noncentral complex Gaussian links. It does not require a particular optimizer, a feasible protected link, convergence or a specific pseudorandom generator. The simulations retain their full budgets separately.

## A pointwise relaxation

Normalize the noise variance to one and use $P=100+10^{-5}$ W, including the solver's power allowance. Let $H$ be the $u$ by 16 downlink to the hotspot users. Remove the other data streams and their SINR constraints. The receiver may use the outputs of all $u$ users together. This gives an upper bound even when the precoder and surface were chosen on the same channel realization.

For clarity, represent the linear SINR expression by independent unit-variance complex Gaussian data symbols. With each user decoding its own symbol, the individual mutual information with its own output is $\ln(1+\mathrm{SINR}_i)$ nats. Adding the other outputs and conditioning successively on the independent earlier symbols cannot decrease any of these quantities. The chain rule then bounds the sum by the joint Gaussian information $\ln\det(I+HQH^H)$, where $Q$ is the covariance of the retained beams. Its trace is at most $P$. Equivalently one can apply the determinant inequality for the diagonal of the Gaussian conditional error covariance.

Write $\lambda_j$ for the eigenvalues of $HH^H$. In a singular-vector basis the determinant is at most the product of the diagonal entries. Thus some nonnegative $p_j$ with $\sum_j p_j\le P$ give

$$
R\ln 2 \le \sum_j \ln(1+\lambda_j p_j)
\le \mu P+\sum_j g(\lambda_j/\mu), \qquad \mu>0.
$$

Here $R$ is the sum rate in bit/s/Hz. Maximizing $\ln(1+x b)-b$ over $b\ge0$ gives $g(x)=0$ for $x\le1$ and $g(x)=\ln x-1+1/x$ otherwise. This accounts for every nonnegative power allocation.

For $y\ge5$ a global linear upper bound is

$$
g(x)\le a(y)x+b(y),\qquad a(y)=(y-1)/y^2,\qquad b(y)=\ln y-2+2/y .
$$

The tangent is valid on $[2,\infty)$ by concavity there. The intercept is nonnegative at 5 and increases thereafter. The function vanishes on $[0,1]$ and is convex on $[1,2]$, so the line also majorizes it on these intervals.

Let $F$ project onto the all-ones direction in user space and let $J=I-F$. Choose two supports $y_0,y_1\ge5$. Apply their inequalities to each $\lambda_j/\mu$, weighting by the squared lengths of the projections of its unit eigenvector onto the two subspaces. These weights sum to one. Summing over eigenvectors gives

$$
R\ln 2\le c+X,\qquad
c=\mu P+b(y_0)+(u-1)b(y_1),\qquad
X=\operatorname{tr}(A HH^H),\qquad
A=(a(y_0)F+a(y_1)J)/\mu .
$$

This calculation does not assume the all-ones direction is an eigenvector. For $u=1$ the second projection is zero.

## Moments for the three surface choices

Use the same geometry, scattering model and area convention as the numerical sweeps. Write

$$
H=D+\rho\sum_{l=1}^{25} x_l c_l g_l,\qquad |x_l|=1 .
$$

$D$ is the direct matrix. Each $c_l$ is a column from the ground link, each $g_l$ a row from the satellite link. The three arrays have independent entries, with means and variances given by their own Rician factors. In particular **0 dB corresponds to a linear factor of one**. The ground link need not have zero mean. The area multiplier $\rho$ is the number of elements divided by 28,000. No surface gives $\rho=0$.

For a Gaussian column $z$ with mean $m$ and diagonal covariance $V$, put $T_z=V+mm^H$. For any fixed positive semidefinite $B$ write

$$
L(z,B)=\operatorname{tr}(B T_z),\qquad
S(z,B)=\operatorname{tr}(BVBV)+2m^H BVBm .
$$

These are the mean and variance of $z^H Bz$. To see the variance, expand around the mean. In the centered quadratic term, the two conjugate pairings leave $\operatorname{tr}(BVBV)$ after the square of the mean cancels. The real linear term gives $2m^HBVBm$. Centered proper Gaussian third moments vanish.

Let $U_l=c_l^H A c_l$ and $V_l=g_lg_l^H$. Compute their means $u_l,v_l$ and variances $s_l,t_l$ with $L,S$, using $B=I$ for $g_l^H$. Let $m_D,s_D$ be the sum of these means and the sum of variances for the individual direct columns with $B=A$. The phase-independent part of $X$ is $\operatorname{tr}(A DD^H)+\rho^2\sum_l U_l V_l$. By independence its mean and variance are

$$
m_0=m_D+\rho^2\sum_l u_lv_l,\qquad
s_0=s_D+\rho^4\sum_l [s_l t_l+s_l v_l^2+t_l u_l^2].
$$

Set $C_l=T_{c_l}$ and $G_l=T_{g_l^H}$. The two families of Fourier coefficients have second moments

$$
d_l=\mathbb E|g_lD^H A c_l|^2
=\operatorname{tr}\left(A C_l A\,\mathbb E[D G_l D^H]\right),
$$

$$
h_{lk}=\mathbb E|(c_l^HA c_k)(g_k g_l^H)|^2
=\operatorname{tr}(A C_k A C_l)\operatorname{tr}(G_kG_l),\qquad l<k.
$$

If $D$ has mean $M$ and entry variances in a matrix $V_D$, then $\mathbb E[D G_l D^H]=M G_l M^H+\operatorname{diag}(V_D\operatorname{diag}(G_l))$. All three identities follow by conditioning on the independent factors.

**No RIS.** Use $m_D$ and $\sqrt{s_D}$.

**Random RIS.** For independent uniform phases, the distinct nonconstant harmonics $x_l$ and $\bar x_l x_k$ and their conjugates are pairwise orthogonal. The cross terms have zero conditional mean. The mean is $m_0$. The variance is $s_0+2\rho^2\sum_l d_l+2\rho^4\sum_{l<k}h_{lk}$.

**Any adaptive RIS.** For each channel replace each real cross term by its absolute-value bound. The resulting random envelope $W$ dominates every possible phase choice. With

$$
B_*=2\rho\sum_l\sqrt{d_l}+2\rho^2\sum_{l<k}\sqrt{h_{lk}},
$$

Cauchy–Schwarz gives $\mathbb E W\le m_0+B_*$. The triangle inequality for centered variables in $L^2$ gives $\operatorname{sd}(W)\le\sqrt{s_0}+B_*$. This uses the second moments above and does not assume that pairs sharing an index are independent. This is the loosest of the three bounds. For the other two choices take $W=X$.

## Expectations and finite means

For each fixed candidate let $m$ and $s$ bound the mean and standard deviation of $W$. The population upper bound on achievable sum rate is $(c+m)/\ln 2$. For $N=1{,}000$ independent samples and $0<\delta<1$, the probability that a feasible sample mean exceeds the following number is at most $\delta$.

$$
\frac{c+m+s\sqrt{(1-\delta)/(N\delta)}}{\ln 2}
$$

To verify this, the average of the envelopes has variance at most $s^2/N$. For a centered variable of variance $v$, bounding the probability of a positive deviation $a$ by the second moment of the variable shifted by $v/a$ gives $v/(v+a^2)$. Apply this inequality to the independent average. Zero variance is handled by the constant bound directly. The event is that **all draws admit feasible rates and their full mean exceeds the limit**. This argument gives no license to replace or discard infeasible draws, or to condition on all of them being feasible.

We use $\delta=0.01$ for a single reading. For a joint 95% statement we use $0.05/180$ for each reading and the union bound. Sharing geometries, phases, or results between curves does not invalidate this bound. Its probability is over draws in the stated model. It is not a confidence level for the authors' geometry or a p-value for the publication.

## Choosing and testing the bounds

Every candidate uses $\mu P$ in 0.25 increments from 0.25 to 10. For the first family, project the expected phase-independent channel energy onto $F$ and $J$, divide by subspace dimension and $\mu$, and clip the supports from below at 5. The transverse support also tries factors 4, 12 and 32 before clipping. A second family uses the corresponding directional mean plus the requested standard-deviation margin as its energy. For each fixed choice, the program recomputes the moments of the **combined** matrix $A$. For $u=1$ the zero transverse energy is assigned support 5. Because all choices depend only on the deterministic channel law and the probability level, retaining the smallest bound requires no search over sample results or extra multiplicity penalty. The chapter readings are joined only after the candidates and their native checks are frozen.

[Python](validation.py) also tests the moments on one-feed examples with either two surface paths or two users. Three-point Gaussian quadrature integrates the required polynomials through degree five in each real variable. Uniform third roots of unity reproduce the phase moments needed here. The absolute-value envelope is checked as an inequality on this discrete law. Its quadrature average is not asserted to equal a Gaussian average. A separate [MATLAB calculation](population_support.m) uses its own geometry, sums over pairs directly and checks all supports, offsets, variances and bounds. The floating-point checks are numerical. An extra $10^{-7}$ bit/s/Hz separates a discrepancy from a reading at the boundary.
