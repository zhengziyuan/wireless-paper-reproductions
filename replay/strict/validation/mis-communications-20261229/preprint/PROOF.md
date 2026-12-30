# Certificates for worst-user power

The model has a stationary layer with $M$ unit phases and a translating layer with $N$ unit phases. A shift places each of the $N$ factors on its own cell of the first layer. The other $M-N$ cells are unchanged. The SNR is $0.01$ times squared field amplitude. Coordinates start at zero. At elevation $45^\circ$, the user response in cell $(r,c)$ has phase

$$
\pi\sin(45^\circ)\,[r\cos(\alpha)+c\sin(\alpha)].
$$

An incident wave with the same fixed phase at each user for a given cell can be absorbed into the free stationary phases. The result assumes lossless multiplicative phase control, a common half-wavelength grid and no extra path. It does not cover propagation between separated layers or a measured prototype.

## Two users and two arbitrary legal offsets

[Python](pair_users.py) and [MATLAB](two_directions.m) check every ordered offset pair. Here is the argument for a fixed pair. It includes overlapping windows.

Let $x_j$ and $y_j$ be the two physical sites occupied by element $j$ of the second layer. Write $b_i$ for the complex contribution from site $i$ at the first user. For fixed second-layer phases the $b_i$ are independently adjustable unit numbers. Denote the second user’s contributions by $b_i e^{i\delta_i} f_i$, where $\delta_i$ is the difference in the two propagation phases and $f_i$ is the second modulation divided by the first.

Join $x_j$ to $y_j$ with a directed edge. Every vertex has at most one incoming and one outgoing edge. A nonzero translation has no cycles on a finite rectangle, so the components are paths, including isolated vertices. The factors $f_i$ along each component multiply to one. Conversely every unit-modulus assignment with this product is feasible. Start with incoming factor one and set the outgoing edge phase to the incoming factor divided by $f_i$. The product condition gives the required last vertex. At identical offsets, every $f_i=1$ and all vertices can be treated as isolated.

### Reduce the phase optimization to a scalar

For field amplitudes $|u|,|v|$, their minimum is at most their mean. Rotate the second field by an angle $t$ so their sum has magnitude $|u|+|v|$. Write $r_i$ for the principal phase of $e^{i(\delta_i+t)} f_i$. Each site contributes at most $\cos(r_i/2)$ to half the magnitude of that rotated sum.

On a component $C$ with $L$ sites the sum of the $r_i$ equals $D_C+Lt$ modulo $2\pi$, where $D_C=\sum_{i\in C}\delta_i$. The function $\cos(r/2)$ is concave on $[-\pi,\pi]$ and decreases with $|r|$. Jensen's inequality and the choice of the smallest absolute representative therefore give the following amplitude bound.

$$
F(t)=\sum_C L \cos\left(\frac{\operatorname{wrap}(D_C+Lt)}{2L}\right).
$$

For each $t$ choose the same residual $r_i=\operatorname{wrap}(D_C+Lt)/L$ along a path. Set $f_i=e^{i(r_i-\delta_i-t)}$. The component product is exactly one. Choose $b_i=e^{-ir_i/2}$ with the stationary phases. The two rotated fields are complex conjugates with real part $F(t)$. Both magnitudes are at least $F(t)$. Maximizing over $t$ makes the earlier upper bound attainable.

### Search a finite list

The breakpoints occur at odd multiples of $\pi$ in $D_C+Lt$. Each component contributes $L$ events in a full turn. Between events, $F(t)$ is the real part of a fixed phasor sum times $e^{it/2}$. The maximum is at an endpoint or a stationary direction. Python evaluates interval midpoints and turns to the maximizing angle, clipped to the interval. MATLAB starts at zero and accumulates the change in phasor coefficients at sorted events. For a breakpoint $t_b$ that change is

$$
-2iL\sin\left(\frac{\pi}{2L}\right)e^{-it_b/2}.
$$

The physical patterns reconstructed from the chosen phases independently check attainability. The two programs share the model and theorem. They use different enumeration and arithmetic. Numerical agreement is checked to $10^{-9}$ linear SNR. The result is a finite search for this model with floating-point evaluation of trigonometric functions.

## Bounds for larger user groups

All tested user groups include the two extreme directions. Dropping the interior users cannot lower the optimum. This proves the first upper bound for every group with the same aperture.

For another bound let $A$ contain one row per user, with stationary phase vector $z$. Choose strictly positive vectors $w$ and $v$ of lengths $K$ and $M$, each summing to one. The stationary minimum squared amplitude is bounded by

$$
\min_k |(Az)_k|^2
\le \sum_k w_k |(Az)_k|^2
\le \left\|\operatorname{diag}(\sqrt w)\,A\,\operatorname{diag}(1/\sqrt v)\right\|_2^2 ,
$$

because $\|\operatorname{diag}(\sqrt v)z\|_2^2=1$. The last quantity is the **square of the largest singular value**. With uniform weights it reduces to $M\lambda_{\max}(AA^H)/K$.

Any user’s field can change by at most $2N$ when $N$ unit coefficients are replaced. Thus an amplitude bound $s$ becomes $\min(M,s+2N)$ for the translated model. For a full-size layer there is only one placement and one effective phase vector. The stationary bound applies directly in that case and when $N=0$. Multiply the squared bound by 0.01 only after bounding amplitudes.

[Weight selection](power_limits.py) starts from uniform vectors. It searches over softmax coordinates using increasing powers of the squared singular values and the gradient of their log power norm. The benefit is a tighter bound in some configurations. The search may stop at an iteration limit. Every positive normalized pair still gives a valid certificate, including the initial pair. We retain the search exits and take the smaller available upper bound. No chart ordinate or selected solution enters this search.

[MATLAB](weighted_limits.m) rebuilds the steering rows as Kronecker products and uses Hermitian eigenvalues. Python renormalizes the recorded weights and checks a direct singular value decomposition. Both use binary64 arithmetic. An excess is reported only beyond the coordinate allowance plus $10^{-9}$.

For a normalized heatmap the denominator would also need a verified lower bound to exclude a ratio. We report the absolute power bound and check the printed ratios separately. A stationary **upper** bound cannot be used as that denominator.

[Back to the results](README.md)
