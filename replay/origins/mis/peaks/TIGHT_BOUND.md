# A narrower numerical enclosure for active directions

[Implementation](tight_sector.py) · [Original subdivision](../off_grid.py) · [Both sets of endpoints](enclosures.json)

With ratios near 2,000, even a $2.5\times10^{-6}$ dB sector interval can contribute about $10^{-3}$ to an absolute linear-ratio complementarity check. This limits the inference one can draw from a small log-ratio residual. For final active-equation solutions we repeat the angular audit at the **same phases and displacements**. The earlier enclosure and its full residuals stay in the **standard** field.

## Direction coverage

The proof uses the closed rectangles whose union is the complement of the open guard inside the physical sector, including one-sided limits. Each stored active direction is checked against those rectangles. Uniform meshes, angular interpolation, local peak tracking and multiplier selection supply feasible directional samples. None supplies the upper bound used here. Bisection covers the entire sector separately for every scheduled aperture.

For angular coordinates $x=(a,p)$ in radians define $s(x)=(\cos a\sin p,\sin a\sin p)$. The centered aperture uses locations $\ell$ with coordinates $(j-9.5)2\pi/3$. With complex coefficients $w$ of modulus one,

$$
A(x)=\sum_j w_j e^{i\ell_j^Ts(x)},\qquad
\sum_j\|\ell_j\|^2=400(66.5)(2\pi/3)^2<117000 .
$$

By Cauchy–Schwarz $\sum_j\|\ell_j\|<6900$. For angular half-widths $h_a,h_p$, the standard second-order complex remainder from [the model notes](../ECHO_MODEL.md) therefore has the bound

$$
\tfrac12\left(117000\max(h_a,h_p)^2+6900(h_a+h_p)^2\right).
$$

The norm of the affine approximation is convex, so testing all four corners is sufficient to bound its maximum over the box. We add the displayed remainder and allowances for evaluating the voltage and the two first derivatives. Boxes whose bound can still exceed the best known amplitude by a factor $10^{(1.25\times10^{-9})/40}$ are bisected along the longer side. Centers and endpoints are represented in degrees, starting with dyadic values and using exact halvings for the recorded depths. The outer limits are two million boxes per target and 68 levels. The calculation fails if either limit is reached without closing the requested interval.

## Numerical allowances

These are floating-point enclosures with explicit allowances and cross-checks. They do not use outward-rounded interval arithmetic or assume a particular implementation of transcendental functions.

- Each active direction and every desired ray is evaluated separately at 52 decimal digits. Half-integer aperture coordinates give a pair of short geometric recurrences. After quadrant reduction to $|t|<0.8$, the 21-term sine and cosine series have omitted terms below $2\times10^{-54}$. A $2\times10^{-11}$ allowance in voltage covers conversion and input coefficient roundoff. A run must also have per-cell modulus error below $2\times10^{-14}$.
- Box centers use a separate binary64 polynomial implementation. Sine and cosine are evaluated through degrees 19 and 18 after quadrant reduction. Taylor truncation is below $5\times10^{-21}$. The first factor of 20 and the second factor of 20 are evaluated separately and contracted against the complex aperture. Center voltages at the archived rays are compared with the decimal calculation.
- The allowance is $5\times10^{-10}$ in box voltage and $3\times10^{-8}$ per derivative in radians. A scale check uses binary64 unit roundoff $u=2^{-53}$ and $\gamma_n=nu/(1-nu)$. On the reduced interval, a conservative estimate for polynomial evaluation is $\gamma_{36}\cosh(0.8)$, plus the error of reducing the argument. The two direction components have estimated errors below $1.5\times10^{-14}$. Each element coordinate has magnitude below 20, giving a phase error of order $3.2\times10^{-13}$ per separable factor. Summed over 400 cells and both factors this contributes about $2.6\times10^{-10}$ in voltage. The remaining allowance covers complex arithmetic and the two short sums. The derivative estimate allows for the extra coordinate factors and the direction derivatives. These estimates depend on ordinary binary64 arithmetic without reduced-precision matrix products.
- A lower bound on signal amplitude is used with an upper bound on rival amplitude, and conversely. Each final endpoint gets an additional $10^{-11}$ dB allowance. The checked dB width is at most $1.35\times10^{-9}$ per beam. Both the broad and the narrow intervals must intersect.

## Conservative residuals

For every stored ratio competitor let $R_i^+$ be its upper ratio from the decimal signal and competitor amplitudes with their respective allowances. Likewise, use the upper log power surpluses $h^+$. Let $L$ be the continuous lower endpoint in natural logarithms. With nonnegative log-ratio multipliers $\lambda$ of unit mass and nonnegative floor multipliers $\beta$, set

$$
b^+ = \left(\sum_i\frac{\lambda_i}{R_i^+}\right)^{-1}.
$$

The admissible slack upper estimates are

$$
s_{\log}^+ = \sum_i\lambda_i \log R_i^+ - L+\beta^T h^+,\qquad
s_{\rm lin}^+ = b^+(1+\beta^Th^+)-e^L .
$$

For the second expression, the normalized linear multipliers at the actual ratios are $b\lambda_i/R_i$ with $b=(\sum\lambda_i/R_i)^{-1}\le b^+$. This gives the upper expression directly. The script adds $10^{-11}$ and $3\times10^{-8}$ to the two slack estimates respectively. A pass requires both the direct residual and its conservative upper estimate to satisfy the threshold. The phase gradient is independently reconstructed by Python and MATLAB. The MATLAB check also compares the two angular intervals and recomputes the earlier linear slack. It does not perform the decimal or angular subdivision work.

## Results at the primary protected phases

Both scans give 33.1286907195651 dB. The independently subdivided [primary phase pair](floor851-fixed.json) gives the following results. The displayed continuous intervals and slack upper estimates are rounded outward at the precision shown.

| Evaluation | Continuous peak ratio in dB | Log slack upper estimate | Linear slack upper estimate |
|---|---|---:|---:|
| Original subdivision | [33.1286882197, 33.1286907196] | $5.757\times10^{-7}$ | $1.184\times10^{-3}$ |
| Fine subdivision with active-ray allowances | [33.12869071832, 33.12869071960] | $3.024\times10^{-10}$ | $6.308\times10^{-7}$ |

The fine sweep used 1,253,006 boxes over all nine beams, reaching depth 45. The largest voltage discrepancy between the binary and decimal evaluations on the supplied sample rays was $1.71\times10^{-13}$ or smaller. The phase-gradient residuals were $7.41\times10^{-15}$ or smaller in log units and $1.54\times10^{-11}$ or smaller in linear-ratio units. The independently reconstructed gradient and finite-difference entries refer to the same saved phases in both rows.

A pair of close grid readings alone could have missed a higher peak elsewhere. Here the agreement is supported separately by continuous subdivision. Conversely, the large first-row linear slack upper estimate does not demonstrate a large actual residual. Its bound on the residual is too loose for the $10^{-6}$ decision. Both first-order diagnostics pass on the second row under the numerical allowances above.

## Check on the other schedule

[The analytic protected endpoint](flooranalytic-fixed.json) uses a distinct set of offsets and seven binding powers. The same procedure yields an outward-rounded interval of [32.55725837688, 32.55725837817] dB. The fine calculation used 1,518,668 boxes and reached depth 45. The largest active-sample voltage discrepancy was below $2.14\times10^{-13}$.

For these phases the log-gradient norm was below $9.83\times10^{-15}$ and the linear-gradient norm was below $1.77\times10^{-11}$. The broader calculation's linear-slack upper estimate was about 0.0010372. The fine conservative upper estimates were below $3.024\times10^{-10}$ in log units and $5.567\times10^{-7}$ in linear units. Both checks therefore pass for this second schedule as well. At a joint phase radius of 0.05 radians, the separate [local improvement bound](LOCAL_BOUND.md) is at most 0.006806 dB.
