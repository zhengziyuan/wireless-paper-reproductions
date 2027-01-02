# Bounds for a power-limited instantaneous downlink

[Results](README.md) · [中文导读](GUIDE.zh.md) · [Price tests](price_limit.py) · [Shared phase](phase_limit.py) · [Independent MATLAB verification](check_ceilings.m)

The argument applies to an individual draw, with 16 feeds, $k=16-u$ protected users and $u$ hotspots. Every beam and every permitted surface coefficient may depend on this draw. The real data use 100 W, unit noise and protected SINR $10^{0.3}$. For upper bounds use the slightly larger feasible set $P=100+2\times10^{-7}$ W and $\gamma=10^{0.3}-2\times10^{-8}$. Add $2\times10^{-7}$ bit/s/Hz to each rate ceiling for numerical evaluation. Independent feasible witnesses use the original limits.

## 1. Protected power prices

Let $g_j$ denote the protected channel rows. They only see the direct path. For any nonnegative prices $\nu$ form

$$
S=I+\sum_j\nu_jg_j^Hg_j,\quad B=P-\sum_j\nu_j,\quad
S_j=S-(1+\gamma^{-1})\nu_jg_j^Hg_j .
$$

Require $B>0$ and every $S_j\succeq0$. The latter is equivalent to $(1+\gamma^{-1})\nu_j g_j S^{-1}g_j^H\le1$ by a rank-one congruence. The code verifies the inequality even if the price proposal is approximate. MATLAB also factors each full $S_j$.

Write $v_j$ for protected beams and $w_i$ for hotspot beams. From total radiated power subtract the following nonnegative quantity, summed over protected receivers,

$$
\nu_j\left[(1+\gamma^{-1})|g_j v_j|^2-1-
  \sum_a|g_jv_a|^2-\sum_i|g_jw_i|^2\right].
$$

The remainder equals $\sum_j\nu_j+\sum_j v_j^H S_jv_j+\sum_i w_i^H S w_i$. Consequently

$$
\sum_i w_i^H S w_i\le B .
$$

With $S=R^HR$, use transformed beams $Rw_i$ and hotspot rows $c_i=h_iR^{-1}$, where $h_i$ includes the allowed surface term. Dropping received interference from $v_j$ at hotspots enlarges their achievable rates.

## 2. Why a scalar-power log determinant bounds the sum

For any collection of achieved positive downlink SINRs $\beta_i$, write its unit beam directions as $z_i$ and powers as $b_i$. Use channel rows $c_i$, define $F_{ij}=|c_i z_j|^2$ for $i\ne j$, set $F_{ii}=0$, and let $D_{ii}=\beta_i/|c_i z_i|^2$. Zero-rate streams can first be omitted, with the remaining SINRs recomputed. Then

$$
(D^{-1}-F)b=\mathbf1 .
$$

Since $DF b=b-D\mathbf1<b$, the weighted maximum norm with weights $b$ makes $DF$ contractive. The inverse of $D^{-1}-F$ is nonnegative by the geometric series. The transposed equations have nonnegative solution $p=(D^{-1}-F^T)^{-1}\mathbf1$ with $\sum_i p_i=\sum_i b_i\le B$. They attain the same SINRs in an uplink with channel columns $c_i^H$, powers $p_i$ and receive directions $z_i$.

Removing the streams preceding $i$ in any given order can only improve its SINR. Cauchy–Schwarz bounds it by $p_i c_i (I+\sum_{j>i}p_jc_j^Hc_j)^{-1}c_i^H$. The determinant lemma telescopes the product of one plus these bounds. Thus with $X=\sum_i p_i c_i^H c_i$,

$$
\sum_i\ln(1+\beta_i)\le\ln\det(I+X).
$$

All remaining displays use natural logarithms until conversion to bits by division by $\ln 2$.

## 3. Two fixed-channel classes

For direct transmission use the hotspot's direct channel alone. For the random surface use exactly the 25 coefficients in that draw's shared channel bank.

**Multiple hotspots.** For any $T\succ0$, apply $\ln x\le x-1$ to the eigenvalues of $T^{1/2}(I+X)T^{1/2}$. This gives

$$
\ln\det(I+X)\le \operatorname{tr}T-16-\ln\det T+B\max_i c_i T c_i^H.
$$

We propose $T=(I+\sum_i a_i c_i^H c_i)^{-1}$. The nonnegative $a_i$ undergo 40 multiplicative updates proportional to $a_i c_iTc_i^H$, normalized back to $B$. The code computes the same expression as a log determinant at $a$ plus a nonnegative tangent correction. The validity of the upper bound does not depend on convergence of this power iteration. A small correction only certifies the relaxed log-determinant problem.

**One hotspot.** Keep the interaction with all protected beams. Test positive prices $q_j$ and $a$ satisfying $\sum q_j+a>P$. Set $S_0=I+\sum q_j g_j^H g_j$ and $S_+=S_0+a h^Hh$. Check all protected cones using $S_+$ and $q$. At $\beta=a h S_0^{-1} h^H$, the additional cone $S_+-(1+1/\beta)a h^H h$ is positive semidefinite by Cauchy–Schwarz. Applying the subtraction in section 1 to all 16 receivers would require power strictly above budget. Hence the rate cannot exceed $\log_2(1+\beta)$.

We initialize the protected-only calculation by zero forcing. An unrefined zero-forcing point can require more than 100 W. Before activating the hotspot, we first refine the protected powers and check their total. Both stages alternate between a linear power system at unit desired gains and new inverse-covariance directions. The auxiliary SINR is $10^{0.3}-10^{-7}$ and the total with a hotspot is $100+5\times10^{-7}$ W. These choices create strict price slack for the actual upper test. As a separate lower witness, normalize the 16 directions and solve the downlink power equalities at $10^{0.3}+2\times10^{-8}$ and $100-3\times10^{-7}$ W. Evaluate the physical beam matrix with noise and all interference. The interval width tests achievable performance on each fixed channel.


## 4. The shared unit-modulus surface

Stack the direct row over the 25 reflected path rows, before inserting their phase coefficients, in a $26\times16$ matrix $A_i$. Thus $h_i=x^H A_i$ for one common $x$ with $x_0=1$ and all $|x_j|=1$. Let $D_i=A_i R^{-1}$.

For $0\prec T\preceq I$,

$$
\det(I+X)
=\frac{\det(T+T^{1/2}XT^{1/2})}{\det T}
\le \frac{\prod_i(1+p_i\ell_i)}{\det T},\qquad
\ell_i=x^H D_i T D_i^H x .
$$

The inequality first replaces $T$ inside the determinant by $I$, then uses Sylvester's determinant identity and Hadamard's inequality on the $u\times u$ Gram matrix. For any positive weights $w_i$, find $\delta$ with

$$
Q=\sum_i w_iD_i T D_i^H\preceq \operatorname{diag}(\delta),\qquad C=\sum_j\delta_j .
$$

This single inequality gives $\sum_i w_i\ell_i\le C$ for every shared phase vector. It retains the fact that the different users cannot independently select the same cell's phase.

Define $s_i=(p_i/B+w_i\ell_i/C)/2$. Then $s_i\ge0$, $\sum_i s_i\le1$, and $p_i\ell_i\le a_i s_i^2$ for $a_i=BC/w_i$. For any slope $t\ge0$ we now have the explicit bound

$$
\ln\det(I+X)
\le -\ln\det T+t+
\sum_i\max_{0\le s\le1}\{\ln(1+a_i s^2)-ts\}.
$$

The scalar function need not be concave. Always test both endpoints. An interior maximum for $t>0$ can occur at $(1+\sqrt{1-t^2/a_i})/t$ if real and in range. The smaller root is a local minimum or a repeated root. The code uses 25 bisection steps on the slope to propose a tight value. MATLAB checks both stationary roots as well as both endpoints.

### Constructing candidates and checking them

* The receive contraction is $T=I-LL^H$ with at most $u-1$ columns in $L$. First test $T=I$. To find three additional proposals use a correlation matrix $Y$ with unit diagonal, beginning at $I$. Set $E_i=D_i^H Y D_i$ and balance the positive weights against $\operatorname{tr}(T E_i)$.
* For the shape step, diagonalize $\sum_i w_i E_i$ with decreasing eigenvalues $\lambda_j$. Set $t_j=\min(1,d/\lambda_j)$ on the first $u-1$ directions and use one elsewhere. Take $d$ as the smallest $(\sum_{j>r}\lambda_j+u^2/B)/(u-r)$ over $0\le r<u$, indexing directions from one. This is a conditioning heuristic for the shared envelope. Normalize weights to mean one. The actual certificate only needs $0\prec T\preceq I$ and $w_i>0$.
* Start $Z=I$. Repeat $V=QZ$, $d_j=\|V_{j,:}\|_2$, $Z_{j,:}=V_{j,:}/d_j$. At the last step form $\delta=d(\lambda_{\max}(D^{-1/2}QD^{-1/2})+2\times10^{-9})$ for $D=\operatorname{diag}(d)$. Check the full matrix $\operatorname{diag}(\delta)-Q$ by Cholesky factorization. Use 14 row updates per proposal and blend $Y$ with the resulting $ZZ^H$ for the next shape. Retain the smallest verified bound.
* The numerical procedures propose certificates. No algorithm rate, saved phase, or reference curve guides these steps.

## 5. A sharper all-phase limit for one hotspot

The extra protected-user power required by a single interfering hotspot can be bounded from below. This recovers part of the price lost by dropping interference in section 1.

Apply the transposed equations from section 2 to **all 16 actual streams before any transformation or relaxation**. Let $p_j$ be their protected uplink powers and $a$ the hot power, with $\sum_j p_j+a\le P$. Write $S_p=I+\sum p_j g_j^H g_j$. Set $\tau=\gamma/(1+\gamma)$, $H=h S^{-1}h^H$ and $d_j=g_j S^{-1}g_j^H$. The achieved hot SINR $\beta$ and protected targets satisfy

$$
\beta\le a h S_p^{-1}h^H,\qquad
p_j g_j(S_p+a h^Hh)^{-1}g_j^H\ge\tau.
$$

The protected inequality follows by allowing each receiver its best linear filter, with the desired power included in the covariance. The resulting desired-to-total ratio is SINR divided by one plus SINR.

The section 1 prices satisfy $\nu_j d_j\le\tau$ and $p_j\ge\nu_j$. To prove the latter, suppose $s=\max_j\nu_j/p_j>1$. Then $S\prec s(S_p+a h^Hh)$ because the identity has a strictly positive excess. At an index attaining $s$, inversion gives $\nu_j d_j>p_jg_j(S_p+a h^Hh)^{-1}g_j^H\ge\tau$, a contradiction.

Write $\tau_j=\nu_j d_j\le\tau$ and let $l_j=|g_j S^{-1}h^H|^2/(d_j H)$. Then $0\le l_j\le1$ by Cauchy–Schwarz. We can assume $H>0$ since a zero hot row achieves zero rate. Let $\Delta_j=p_j-\nu_j\ge0$. Choose any positive split $\beta_0$. Whenever $\beta\le\beta_0$, use that bound directly. In the complementary case $aH\ge\beta>\beta_0$, so $t=aH/(1+aH)\ge\rho=\beta_0/(1+\beta_0)$.

### 5.1 A lower bound on the extra protected powers

First remove receiver $j$'s own term from the uplink interference. The remaining protected powers are at least their prices. Let $S_{-j}=S-\nu_j g_j^H g_j$. For the optimal receive direction,

$$
\gamma \le p_j g_j(S_{-j}+a h^Hh)^{-1}g_j^H
= p_j \frac{d_j}{1-\tau_j}
   \frac{1-t l_j}{1+\tau_j t l_j/(1-\tau_j)} .
$$

To obtain the equality, first invert the rank-one removal in $S_{-j}$, then add the hotspot rank-one matrix. Since $\gamma\ge\tau_j/(1-\tau_j)$, this implies

$$
\Delta_j \ge D_j(l_j),\qquad
D_j(l)=\frac{\nu_j}{1-\tau_j}\frac{\rho l}{1-\rho l}.
$$

Removing the receiver's own signal before taking the bound keeps the factor $1/(1-\tau_j)$. It also retains the curvature at large $l$.

### 5.2 A bound on the loss of hot-channel gain

Stack protected rows as $G$. Since $S=I+G^H\operatorname{diag}(\nu)G$ we have $G S^{-1}G^H\preceq\operatorname{diag}(1/\nu)$. Indeed the squared singular values of $\operatorname{diag}(\sqrt{\nu}) G S^{-1/2}$ are below one. Apply the matrix inverse lemma to $S_p=S+G^H\operatorname{diag}(\Delta)G$. Bounding the matrix in the middle of the inverse update, with zero increments omitted, gives

$$
H-h S_p^{-1}h^H
\ge \sum_j |g_j S^{-1}h^H|^2\,\frac{\nu_j\Delta_j}{\nu_j+\Delta_j}
\ge H\sum_j Z_j(l_j),\qquad
Z_j(l)=\frac{\tau_j \rho l^2}{1-\tau_j+\tau_j \rho l}.
$$

Write $D=\sum_j D_j$ and $Z=\sum_j Z_j$. Then $a\le B-D$ by the power constraint and $\beta\le aH(1-Z)$. Verify a diagonal certificate $H\le H_{\max}$ using the matrix $A A^H$ with $A=A_1R^{-1}$ as in section 4. Therefore $a\ge c=\beta_0/H_{\max}$ in this branch and

$$
\beta \le H(a-aZ) \le H(B-D-cZ).
$$

### 5.3 From the two penalties to a diagonal certificate

Each $f_j(l)=D_j(l)+c Z_j(l)$ is convex on $[0,1]$. For $D_j$ this follows from the reciprocal function and for $Z_j$ from the convex quadratic-over-linear function. For any anchor $\xi_j\in[0,1]$ define $r_j=f'_j(\xi_j)$ and $b_j=r_j\xi_j-f_j(\xi_j)$. Then $f_j(l_j)\ge r_j l_j-b_j$. Using $V=G R^{-1}$ and $A=A_1 R^{-1}$ gives

$$
\beta\le x^H Q x,\qquad
Q=A\left[(B+\sum_j b_j)I-V^H\operatorname{diag}(r_j/d_j)V\right] A^H .
$$

Here $Q$ can be indefinite. Shift it by $\sigma I$ to make it positive semidefinite during the diagonal search. Subtract $\sigma$ from every returned diagonal entry, then test $\operatorname{diag}(\delta)-Q\succ0$ by Cholesky factorization. The entries of $\delta$ can now have either sign. The final upper bound is $\log_2(1+\max(\beta_0,\sum \delta_j))$ with the stated rate guard. This last maximum covers both branches.

The proposal generator uses the larger of a feasible phase's SINR and the random fixed-channel upper test for the split. Both are obtained here from channels alone. For $H_{\max}$ use 64 row updates. Evaluate five sets of anchors. Start at zero and use 40 row updates per diagonal. For the next proposal estimate $l_j$ by replacing $xx^H$ in numerator and denominator with a unit-diagonal correlation, blending successive correlation estimates with equal weights. Retain the smallest verified upper bound.

For the first two lower witnesses, take the leading eigenvector of the shifted quadratic matrix, project each component to unit modulus, and apply 80 projected matrix multiplications. Remove the common phase so $x_0=1$. Test two proposals, one from the zero-anchor approximation with the random-channel threshold and the second from the tightest certificate. Keep the larger physically verified return for this step. The only role of the lower witness is to bracket the optimum and to supply a threshold. Validity of the upper bound is independent of how well the phase proposals work.

## 6. Charging for feedback among the protected users

The preceding bound follows one protected power at a time. A second bound retains part of the mutual interference created by increasing protected powers. The final ceiling is the smaller of the two **valid** certificates. Both use the same split $\beta_0$ and the same $H_{\max}$.

### 6.1 Coupled price increments

Let $y_j=\sqrt{\nu_j}R^{-H}g_j^H$, $Y=[y_1,\ldots,y_k]$, $K=Y^H Y$, and $u=R^{-H}h^H/\sqrt H$. In this section $u$ is a unit-norm complex vector. Define

$$
r_j=\frac{\Delta_j}{\nu_j+\Delta_j},\qquad
J=\left(I+Y\operatorname{diag}(\Delta_j/\nu_j)Y^H\right)^{-1},\qquad
s=u^H J u>0.
$$

Then the achieved hot SINR satisfies $\beta\le aHs$. For $\beta>\beta_0$, the fraction $aHs/(1+aHs)$ is at least $\rho$. The protected inequalities of section 5, after removing the hot rank-one update and multiplying by $\nu_j/p_j=1-r_j$, imply

$$
y_j^H J y_j-\rho |y_j^H J u|^2/s \ge \tau(1-r_j)\ge \tau_j(1-r_j).
$$

Here $\tau_j=\|y_j\|^2$ and $K\prec I$ follows from $Y Y^H=I-R^{-H}R^{-1}$. Using the matrix inverse lemma,

$$
I-J = Y[\operatorname{diag}(\nu_j/\Delta_j)+K]^{-1}Y^H
\succeq Y\operatorname{diag}(r_j)Y^H .
$$

Zero increments are omitted in expressions that invert them. Substituting this bound on $I-J$ in the last inequality gives

$$
\tau_j r_j-\sum_i |K_{ji}|^2 r_i
   \ge \rho |y_j^H J u|^2/s .
$$

This step charges for the other protected receivers through the off-diagonal terms. Set $M=\operatorname{diag}(\tau_j)-[|K_{ij}|^2]_{ij}$. The row sums of $M$ equal the diagonal of $K-K^2$ and are positive on these channels. Choose any nonnegative multiplier $\lambda$ with $\alpha_j=(M\lambda)_j/\nu_j>0$. Let $L=\rho Y\operatorname{diag}(\lambda)Y^H$. The weighted sum of the preceding inequalities yields

$$
\sum_j \alpha_j\nu_j r_j \ge u^H J L J u /s.
$$

For $0\le r<1$ and $\alpha>0$,

$$
\frac{r}{1-r}\ge\alpha r-(\sqrt\alpha-1)^2,
$$

because subtracting the right side gives $(1-\sqrt{\alpha}(1-r))^2/(1-r)$. Apply this to $\Delta_j=\nu_j r_j/(1-r_j)$ and $a+\sum\Delta_j\le B$ to obtain

$$
\beta/H\le a s\le B' s-u^H J L J u,\qquad
B'=B+\sum_j\nu_j(\sqrt{\alpha_j}-1)^2 .
$$

### 6.2 Removing the unknown matrix J

Write $J u=u-Yz$ where $z=\operatorname{diag}(\Delta_j/\nu_j)Y^H Ju$. Since $\beta>\beta_0$ implies $a\ge c=\beta_0/H_{\max}$, each $\Delta_j\le B-c$. Choose $d=\max(B-c,10^{-6}B)$ and $C=K+\operatorname{diag}(\nu_j/d)$. The relation defining $z$ gives

$$
\operatorname{Re}(u^H Y z)
=z^H K z+\sum_{\Delta_j>0}\frac{\nu_j}{\Delta_j}|z_j|^2
\ge z^H C z .
$$

For any $t>0$, add $t(\operatorname{Re}(u^H Y z)-z^H C z)$ to the upper bound on $\beta/H$. Putting $F=L Y+(t-B')Y/2$ and $N=Y^H L Y+tC\succ0$, this gives

$$
\beta/H\le u^H(B'I-L)u+2\operatorname{Re}(u^H F z)-z^H N z
\le u^H(B'I-L+F N^{-1}F^H)u .
$$

The last step completes the square, eliminating the unknown $z$. With $A=A_1 R^{-1}$ and $u=A^H x/\sqrt H$, it suffices to find $\delta$ dominating the diagonal form as in section 5. MATLAB uses the equivalent full block test

$$
\begin{bmatrix}
\operatorname{diag}(\delta)-A(B'I-L)A^H & -AF\\
-F^H A^H & N
\end{bmatrix}\succeq0 .
$$

The conditional maximum with $\beta_0$ still applies. The proof only needs a valid multiplier, a positive slope, a valid $H_{\max}$ and the stated matrix checks.

### 6.3 Proposal budget

Use the protected prices $q$ from the initial feasible phase's fixed-channel calculation. For each exponent $e\in\{0,1,2\}$ solve $M\lambda=(\nu_j(q_j/\nu_j)^e)_j$. Recompute $\alpha$ directly from the solved multipliers. For each profile try five ratios $t/B'$ of 0.03, 0.23, 0.48, 0.73, and 0.96. Each diagonal proposal uses 32 row updates. The best coupled proposal also supplies a third surface for a lower-witness test. The published lower rate is the largest of the three independent feasible returns. No optimization trajectory from the main experiment is used.

## Numerical scope

All matrix tests are floating-point checks with the stated guards. These are conditional upper bounds on the specified channel samples. They do not bound the population mean for a different random ensemble. A nonnegative difference from an upper bound is necessary for a saved rate to be possible, but it cannot validate the transmitter that produced the rate. The retained beam replays and the original solver's physical checks address that separate question.

