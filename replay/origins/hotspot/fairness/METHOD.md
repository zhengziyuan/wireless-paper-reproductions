# Equal statistical service under the protection constraint

[Results](README.md) · [Fixed-phase solver](balanced.py) · [Schedules](schedules.json) · [Downlink checks](check_fairness.m)

## Which six users?

The first ten streams are protected in **every** time interval at $10^{0.3}$. Choose an active subset of the six remaining streams. Each active hotspot user is required to attain a common linear SINR $t$. Inactive hotspot users have no transmitted beam. The total power cap of 100 W applies separately in each slot. These are **ratios of mean powers**, with the normalized noise power equal to one. The logarithm of this quantity plus one defines the design rate. The expectation of the logarithm of each realized one-plus-SINR is evaluated separately.

Let $C_i$ denote the statistical channel second moment for receiver $i$, as in [the channel model](../shared_model.py). Each active beam is $w_i=\sqrt{a_i} v_i$, $\|v_i\|=1$. Then

$$
\gamma_i=\frac{a_i v_i^H C_i v_i}{1+\sum_{j\ne i} a_j v_j^H C_i v_j}.
$$

## Recovering an equal-SINR downlink

Introduce positive powers $p_i$ for the dual uplink. For fixed receive directions define $G_{ij}=v_i^H C_j v_i$, $F_{ij}=G_{ij}/G_{ii}$ for $i\ne j$, $F_{ii}=0$ and $n_i=1/G_{ii}$. The uplink ratios have $G$ where the downlink ratios use $G^\top$. Write $P$ for the protected index set and $H$ for the active hotspot set in the next equations. Enforcing the protected target $\tau$ gives

$$
p_P=a+B p_H,\qquad [a\ B]=(I-\tau F_{PP})^{-1}\tau[n_P\ F_{PH}].
$$

Therefore $c^\top p_H=L$ at full power, where $c^\top=\mathbf1^\top+\mathbf1^\top B$ and $L=100-\mathbf1^\top a$. A valid iterate has $L>0$. Substitute the affine relation into the hotspot equations. Every component of $p_H$ is positive and

$$
\frac{1}{t}p_H=\left[F_{HH}+F_{HP}B+(n_H+F_{HP}a)c^\top/L\right]p_H.
$$

Use the positive dominant eigenvector and scale it to $c^\top p_H=L$. Update all directions by maximizing the generalized Rayleigh quotients with numerator $C_i$ and denominator $S=I+\sum p_j C_j$. Moving the desired term into the denominator preserves the direction because $x\mapsto x/(1+x)$ is increasing. Start from the protected-only minimum-power solution. Stop when the largest target discrepancy falls below $10^{-11}$. Solve the transposed power equations, check nonnegativity, and compare all downlink ratios and the total power.

## Checking optimality at the given phase

A feasible beam design gives the lower endpoint. The upper endpoint requires a separate inequality. For a target vector $g$, find positive prices $y$ such that

$$
\sum_i y_i>100,\qquad
I+\sum_i y_i C_i-(1+1/g_j)y_j C_j\succeq 0\quad\text{for every } j.
$$

A feasible set of beams would satisfy $(1+1/g_i)w_i^HC_iw_i\ge1+\sum_j w_j^HC_iw_j$. Multiply by $y_i$, sum and apply the matrix tests. The total transmit power would be at least $\sum_i y_i$, a contradiction. The code increases only the hotspot prices slightly and raises the common hotspot target enough to make each matrix test strict. It verifies the resulting eigenvalue margins, including those of the protected users. This upper endpoint concerns the power and beam problem **at the specified phases and with the specified active group**. The inequalities are tested numerically in double precision.

## Updating phases

For each unit-modulus phase use a real angle. The derivative of the optimized receive quotient with respect to its own unit vector vanishes on the tangent plane at a simple maximizing eigenvector. The phase derivative therefore needs only the explicit channel variation at the optimizing directions. Define
$f_i=G_{ii}p_i-g_i(1+\sum_{j\ne i}G_{ij}p_j)$,
$J=\partial f/\partial p$ and $d_i=\mathbf1_{\{i\in H\}}(1+\sum_{j\ne i}G_{ij}p_j)$. The active constraints $f=0$ give

$$
J\,dp+f_\theta\,d\theta-d\,dt=0,\qquad
\mathbf1^\top dp=0,\qquad
\frac{\partial t}{\partial\theta}=\frac{q^\top f_\theta}{q^\top d},\quad J^\top q=\mathbf1.
$$

Differentiate the squared magnitude of the phase-dependent channel mean. The covariance corrections in this scattering model stay constant in phase. The optimizer uses a BFGS step on angles and checks the final gradient on the actual logarithmic objective. Failure to reach the specified stopping tolerance stays visible even when the solver reports success.

## Allocating time

With one hotspot user active per slot, let $R_i>0$ be its design rate when active. A common frame rate $R$ requires duration at least $R/R_i$ for each user. Their sum is at most one, so the optimum duration and value are

$$
R=\left(\sum_i 1/R_i\right)^{-1},\qquad d_i=R/R_i.
$$

For a fixed phase shared by all slots, use $\nabla R=\sum_i d_i^2\nabla R_i$. When each slot may change the surface phases, optimize the six monotone individual problems separately. Every slot still serves all ten protected terminals. Switching time, signalling, and channel estimation overhead are excluded. The design uses only the channel law. Each reported draw holds its physical scatter fixed across all policies and slots. Per-slot events within a frame are dependent.
