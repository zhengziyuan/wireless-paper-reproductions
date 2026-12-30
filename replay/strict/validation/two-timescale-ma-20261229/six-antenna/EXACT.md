# Bounding the six-point statistical search

[Python model](six.py) · [MATLAB search](rank_six.m) · [Native integer arithmetic](exact_six.m)

We fix each language’s binary64 path gains, phase factors, Rician amplitude and noise before ranking sets. Thus a last-place bit in a trigonometric evaluation can affect the selected locations. The exact comparisons below concern those stored numbers. Statistical selection and fixed-draw Monte Carlo selection answer different questions.

## Domain

There are six antennas and five users. Each axis has D coordinates including the ends. The square grid in index space maps onto $[-1.6,1.6]\times[-1.6,2.4]$ in wavelengths. For $3\le D\le6$ each consecutive coordinate difference on either axis exceeds one half. Every increasing subset of six distinct points is feasible. Its count is $\binom{D^2}{6}$. The search verifies the count. No translation, reflection or rotation equivalence is used.

Each commutative statistical objective depends on the set. The subsequent 1,000-draw evaluation also depends on which antenna receives each row of the fixed scattering matrix. We enumerate in increasing grid index and use that order for the receiver. Exact ties select the lexicographically first tuple. Geometry and phasors are shared across the candidate sets within one implementation.

## Scores before taking logarithms

Set $N=6$, $M=5$, $K=100$, $s=10^{-11}$ (binary64) and total power one. For MRT let $z_{uv}$ be the sum of the six stored phasors for the direction difference $u-v$. Multiply these five positive factors.

$$
1+\frac{\beta_u^2(N^2+N(2K+1)/(K+1)^2)}
{Ns\sum_j\beta_j+\sum_{v\ne u}\beta_u\beta_v[N(2K+1)+K^2|z_{uv}|^2]/(K+1)^2}.
$$

For ZF form $P$ from the six rows of stored user phasors multiplied by the stored Rician amplitude. Put $C=I/101+P^HP/6$. Multiply

$$
1+\frac{(N-M)\beta_u}{Ms}\frac{\det C}{\det C_{\neg u,\neg u}} .
$$

The minor deletes row and column $u$. Monotonicity of $\log_2$ gives the desired ordering for either product. No logarithm decides a tie.

## Floating-point screen

The following bounds assume ordinary binary64 operations, rounding to nearest, without overflow or underflow. The implementations also check the range of the model inputs, the inverse residual for every candidate, finite products, and the winner fractions. For MRT the sum of six unit phasors has real and imaginary errors below $10^{-14}$ each, and $|z|^2$ has absolute error below $10^{-12}$, including the magnitude evaluation. In each interference contribution the positive term $6(201)$ limits the amplification of this absolute error to $10^4/1206$. All subsequent terms are positive. Even allowing $10^{-10}$ relative error in each denominator gives less than $10^{-8}$ relative error in the product.

For ZF let $X$ be the proposed inverse in floating point. The test requires $\max|X_{ij}|<102$, estimated inverse diagonals above 0.99, and entrywise residual below $10^{-10}$. No stability of the inversion algorithm is assumed. Each exact entry of $C$ has magnitude below 1.01. Four real multiplications and two additions per complex product and sums over six terms give an entrywise absolute error below $10^{-13}$ in constructing $C$ (including scaling). The error in a length-five complex dot product with $X$, including that input discrepancy, is below $10^{-10}$. Thus the actual residual has spectral norm below $5\cdot2\cdot10^{-10}$ by the Frobenius bound.


The Gram term is positive semidefinite. Consequently $\|C^{-1}\|_2\le101$ and the diagonal error of $X$ is below $1.01\cdot10^{-7}$. A factor of the form $1+\eta/x$ then has relative error below $1.1\cdot10^{-7}$ for these diagonals. Including the remaining arithmetic, the five-factor product has relative error below $10^{-6}$. A candidate below $(1-10^{-5})$ times the largest approximate product cannot beat it even after applying both relative-error bounds. A running maximum can only enlarge the preliminary short list. The final pass uses the global maximum.

## Exact finish

Python uses dyadic denominators derived from individual binary64 components. MATLAB scales primitive numbers by $2^{128}$ with an exact integer conversion that rejects any rounding. The MRT denominators are cleared before multiplication. For ZF, fraction-free elimination on Hermitian integer matrices computes the determinant and principal cofactors. Every pivot is positive and each division must have zero remainder in both components. All comparisons use exact products or integer cross-multiplication. Only reduced numerator and denominator enter the portable ratio digest.

