# Fixed orientation with no reflected path

The [scenario generator](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/rotatable-isac/figures.py) seeds each geometry with the user count, BS dimensions and realization index. The [independent generator](../curves/banks.py) regenerates all direction and gain arrays in that order. Fix both orientations at zero, initialize the RIS to ones and set both complex gains of the BS-to-RIS path to zero. This removes all reflections, including the sensing reflection. The v2 language about setting RIS-to-user gains to zero admits another interpretation, discussed in the [physical checks](../curves/README.md).

## W and amplitude

There are $K$ communication columns and $M$ sensing columns, even in the absence of a RIS. The starting matrix concatenates $H(H^HH)^\dagger$ and $0.1I_M$ and is normalized to the power budget $P$. The Gram pseudoinverse has a relative threshold of $10^{-12}$. MATLAB independently reconstructs the channel and computes the SVD. Any blocked user keeps a zero data column. We retain the returned state of each sweep.

For the 66 sampled directions with responses $s_i$, let $p_i=\|s_i^H W\|^2$. The two-sector indicator $t$ has $\|t\|^2=2$. The optimal amplitude and normalized error for positive overlap are

$$
\iota=\frac{p^Tp}{t^Tp}, \qquad E=1-\frac{(t^Tp)^2}{2p^Tp}.
$$

Zero overlap does not define a finite optimum here. The program requires $t^Tp>10^{-14}$. At fixed amplitude the objective is sum rate minus $10\|p-\iota t\|^2/(2\iota^2)$. The rate uses all off-diagonal interference, including every sensing column, and noise power 0.001 for each receiver.

The [original solver](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/rotatable-isac/core.py) uses quadratic-transform rate terms and a minorant for the sensing penalty. Each update maximizes a concave quadratic over a power ball. With Hermitian coefficient $Q$ and linear term $B$, solve

$$
(Q+\nu I)W=B,\qquad \nu\ge0,\qquad \nu(\|W\|_F^2-P)=0 .
$$

With $Q=V\operatorname{diag}(\lambda)V^H$, the power at multiplier $\nu$ is the sum of the row energies of $V^HB$ divided by $(\lambda_i+\nu)^2$. Use zero when possible. Otherwise double the upper endpoint from one until feasible and bisect until the bracket width is at most $10^{-12}\max(1,\nu_{\rm high})$. Use the feasible endpoint. The C helper performs only this scalar search. All cases retain their own brackets and counters.

The rate-transform variables and sensing quadratic are refreshed every W step. Python removes a channel from the active batch only on its own exit. A stopped W block triggers an amplitude update for that channel. No phase search applies, and rotation projected to a singleton leaves the state unchanged. The first two controls use the original scalar solver with these fixed constraints.

* The W cap is 10,000 steps per block. Accept a signed relative objective improvement below $10^{-6}$ or a relative step norm below $10^{-6}$. The objective check has priority.
* The outer cap is 500 alternating updates. Stop at the first signed relative improvement below $10^{-5}$. The relative denominator in each case is the magnitude or norm of the previous quantity floored at the smallest normal positive binary64 number.
* A full stopping flag requires the outer criterion and every applicable inner criterion. A cap exit leaves that flag false, including when a subsequent block succeeds. We separately check that utility drops and power excess stay within $10^{-7}$. These stopping rules do not certify first-order stationarity or global optimality.

## Independent terminal calculation

[Python](checks.py) sums interference directly after zeroing the data diagonal. It uses $WW^H$ for the sampled pattern. [MATLAB](direct_witness.m) rebuilds the channel with Kronecker steering vectors and differentiates the eliminated sensing objective $5(p^Tt)^2/(p^Tp)-10$. The Python derivative uses the optimal amplitude as a constant when taking the partial derivative. The envelope identity makes the two derivatives equal. Both use the convention that the directional derivative in $D$ is $\operatorname{Re}\operatorname{tr}(G^HD)$.

[The directional check](same_state.py) takes a normalized deterministic complex direction at each endpoint. It uses symmetric differences at two step sizes and cancels the second-order term. This is a derivative diagnostic off the constraint surface. The separate tangential residual is the Frobenius norm of $G-2\lambda W$ with $\lambda$ the best nonnegative radial fit. We also report $\lambda|P-\|W\|_F^2|$. A small linear-system residual in the W subproblem does not imply a small tangent at the final utility.

## File layout

[One page](endpoints/values-0000.json) contains ten geometry indices. Each entry stores both solutions, the complex W as real and imaginary pairs, the rate, per-user SINRs, NMSE, utility, amplitude and stopping status. The two records under `checks` correspond to Python and MATLAB respectively. A fresh `history` has one row per entire W block in [FIELDS order](checks.py).

| Columns | Values |
|---|---|
| 1–5 | Fixed amplitude, initial utility, utility before amplitude refresh, W iterations, exit code (0 cap, 1 objective, 2 step) |
| 6–9 | Last signed relative objective change, last relative step, total dual bisections, smallest utility increment |
| 10–14 | Largest power, linear-system residual, complementarity, scaled residual and multiplier over that block |
| 15 | Utility after amplitude refresh |

The linear-system residual is scaled by $\max(1,\|B\|_F)$. Three unavailable diagnostics on the two scalar controls remain null. Earlier endpoint records carry only the controls available in the [historical packet](../README.md). No history is interpolated. Each `witness-*.json` row begins with the channel index. Each group of four following values gives the channel error, scaled field error, scaled gradient error and scaled tangent difference, first for the Python solution and then for MATLAB.

[Results and reproduction commands](README.md)
