# Joint echo design and its numerical controls

[Results and figures](ECHO.md) · [Shared geometry](MODEL.md) · [Source checks](source-facts.json) · [Earlier full-start study](../../strict/validation/mis-sensing-fig3-20261229/README.md)

## Recovered signal chain

**噪声归一化会明显改变感知结果。** 论文参数暂按单个脉冲重复间隔解释。作者保留的一个循环使用了不同的信道和噪声系数。这里按两个系数各算一遍，再将同一组设计放到另一系数下重算。两者相差约 20 dB，单凭这个差值无法确定脉冲数、接收机结构或实测处理增益。

The recovered wide-sector program uses $\lambda=0.025$ m, pitch $\lambda/3$, one transmit element and a two-layer surface. At the principal operating point the layers have $20\times20$ and $16\times16$ cells. The nine directions form a Cartesian product of azimuths $0,45,90$ degrees and polar angles $30,50,70$ degrees. The 25 legal offsets include the edges. The first coordinate of a cell multiplies $\sin(\theta)\cos(\varphi)$ and the second multiplies $\sin(\theta)\sin(\varphi)$. This axis order is specific to the sensing implementation.

The phase of the wave incident from $(-10,0,0)$ m can be absorbed into a continuous first-layer phase. This is a one-to-one change of variables. It preserves shared phases across all offsets. For hardware phases, divide the effective complex coefficients by the known illuminating phase. The same substitution may leave a quantized phase alphabet. The first finite-bit control keeps the program's positive row increment. With positive outgoing steering and the given transmitter location the two travel distances instead require a negative increment. See the [distance expansion](illumination/DERIVATION.zh.md) and [separate numerical comparison](illumination/README.md) for the geometry correction, the normal-incidence case and two exact-range tests.

For a target $k$ and position $s$, [the implemented ratio](sensing.py) is

$$
E_{ks}=\eta |F_{ks}|^4,\qquad
\gamma_{ks}=\frac{E_{ks}}{1+\sum_{j\ne k}E_{js}}.
$$

The fourth power is the two-way echo. Each denominator contains the **other targets at the same position**. We sum the interfering powers directly to preserve precision on strong links. The operation order matters. First choose the best position for each target, then take the minimum ratio across targets, then apply the dB conversion.

| Label in the tables | Normalized $\eta$ per watt | Interpretation |
|---|---:|---|
| `single_PRI` | $10^{-73.88/10}$ | Provisional reading of the stated link budget |
| `archive` | $(0.04\times0.0016)^2/0.001 = 4.096\times10^{-6}$ | Wide-sector program, about −53.8764 dB |
| Earlier variant | $(0.04\times0.009)^2/0.001$ | Different target link. Excluded from the main sweep. |

For each point multiply the corresponding coefficient by $10^{(P_{\rm dBm}-30)/10}$. If $\eta$ is multiplied by $a>1$, the ratio at a fixed state changes by the factor $a(1+I)/(1+aI)$, where $I$ is the old interference. It approaches $a$ in a noise-limited case and one in a strongly interference-limited case. Applying a fixed 20 dB shift to the output curve would miss this distinction.

The nine historical pattern exports in [the source checks](source-facts.json) use another sector. Their target azimuths are 45, 67.5 and 90 degrees and the polar angles are 36, 54 and 72 degrees. Their 120 by 100 samples span 30–105 degrees in azimuth and 24–84 degrees in polar angle. We retain numerical peak and nearest-target diagnostics separately. None supplies a missing wide-sector design or hardware measurement.

## Quadratic phases and the one-position limit

Write $m,n$ for the two square side lengths and $q=m-n>0$. Let $d=1/3$ wavelengths. The closed form uses a quadratic ramp $-\pi d(r^2+c^2)/q$ on the first layer and its positive counterpart in local coordinates on the second. At a translation $(a,b)$ the quadratic terms cancel in the overlap, leaving a steering ramp with direction cosines $(a/q,b/q)$ and a constant phase. The geometric assignment rounds $q$ times the two target direction cosines to legal lattice coordinates. We retain its performance and also evaluate all offsets for **the same phases**. These are different controls. Uncovered cells continue to radiate.

When $m=n$ the chirp formula divides by zero. We keep that analytical entry missing and compute a separate numerical design on the single available pattern. For $K$ targets and $S$ positions at least $L=\lceil K/S\rceil$ targets share one position. Among these the weakest echo faces at least $L-1$ echoes each no weaker than its own. Since $|F|\le M$, the weakest-target SINR cannot exceed

$$
\left(L-1+\frac{1}{\eta M^4}\right)^{-1}.
$$

For a single position and multiple targets this gives a strict bound below $1/(K-1)$. [The physical audit](sense_report.py) applies the bound to every setting.

## An epigraph with an exact scalar solution

Because the logarithm is increasing, optimizing the worst log SINR has the same exact maximizers as optimizing the worst linear SINR. The numerical trajectories and residual units do change. Take $f_k=\log\max_s\gamma_{ks}$ and constrain $b\le f_k$ for all $k$. Given multipliers $\lambda\ge0$ and penalty $\rho>0$ the scalar subproblem is

$$
\min_b -b+\frac{\|[\lambda+\rho(b\mathbf 1-f)]_+\|^2}{2\rho}.
$$

The derivative vanishes when the positive parts sum to one. Thus the updated weights are the Euclidean simplex projection of $\lambda-\rho f$. Subtract $\min f$ from every component of $f$ before projecting. The sorting threshold recovers $b$ and the derivative of the minimized expression with respect to $f$ is $-w$. [The implementation](sensing.py) checks the projected sum. This removes the scalar search and the relaxed schedule from the iterative phase solve.

The original loop increases the penalty whenever the index is greater than one, independently of the residual comparison in its other branch. A maximum over stored epigraph values can also pick an infeasible return. We retain feasible minima as the selection statistic. The revised loop checks $\|w-\lambda\|_\infty/\rho$ before increasing the penalty and doubles it, up to $10^5$, if the metric exceeds 75% of its previous value. The outer check uses $10^{-6}$ for that metric and $10^{-5}$ for the Euclidean angle-gradient norm. We report the positive violation $\max(0,b-\min f)$ separately.

At each combination of geometry, power and coefficient, [the panel sweep](sense_grid.py) evaluates 6,000 common starts before phase refinement. Three high-scoring starts and the analytical design enter up to 20 outer steps with 100 L-BFGS iterations each. The equal-size case substitutes a stationary initialization. The final [maximin refinement](MODEL.md) permits 600 steps. The initial screens use the same channel fields for both coefficients. The candidates receiving further refinement can differ. We publish the screening counts, winners, stopping data, and evaluations with the other coefficient while freezing the schedule.

### Mean paths versus selected designs

At the main geometry [a second study](ensemble.py) updates **every** one of the 6,000 starts at both normalizations. It uses the legacy scalar generator with state 241219071, multiplier 16807 and modulus 2147483647. It reserves $KS$ values before the phase entries of each trial to keep the same cursor as the original relaxed initialization. The code skips directly to any desired trial, then checks that operation against serial generation.

Each of 30 outer steps allows eight proximal steps. With $J$ denoting the Jacobian at the current assignment, the local dual subproblem is

$$
\min_{w\in\Delta}\ \frac12 w^T(\alpha JJ^T+\rho^{-1}I)w+
(f-\rho^{-1}\lambda)^T w.
$$

The search checks the simplex gap of the quadratic model. The phase step $\alpha J^T w$ is backtracked against the true envelope after reselecting offsets. Both the last and best feasible scores survive. The [mean paths](ensemble-history.csv) weight the last partial block of 16 starts by its actual size. The right-hand residuals in the plots are computed per start before averaging. These finite-budget estimates and the [previous 30-step histories](../../strict/validation/mis-sensing-fig3-20261229/README.md) have different inner solvers and criteria.

## Sidelobe experiment

[The separate design](contrast.py) maximizes the minimum target echo divided by the strongest unwanted echo plus $10^{-12}$. Use 60 azimuths over 0–90 degrees and 60 polar angles over 30–70 degrees, including endpoints. For each target ignore grid points whose two absolute coordinate differences are at most 22.5 and 10 degrees, respectively. Keep all eight other targets as opponents. The effective counts range from 2,708 to 3,383 per direction. The regularizer belongs to the single-PRI normalized echo domain.

For each candidate offset we smooth the **minimum over ratios** by a centered log-sum-exp. The temperatures are $10/2^i$ for $i=0,\ldots,13$. At each temperature we alternate exact position choice with a phase optimization of the scalar-eliminated augmented Lagrangian. We record each solver exit, the smallest hard ratio and the number of offsets that would change after the update. We choose by the hard ratio, then test the selected state against a 121 by 121 grid with the same physical slots. The smoothing loss for $R$ competing samples is between zero and $\mu\log R$.

### What a finite grid can miss

[The continuous-sector diagnostic](off_grid.py) holds the design and the nine selected offsets fixed. It divides the region outside a target's guard into rectangles. Boundary limits are included because the definition excludes the closed guard. A maximum attained only on its boundary is a supremum approached from the allowed region. The other targets are in that region.

Use phase coordinates centered at the aperture midpoint. A translation of the coordinate origin multiplies a field by a unit phasor, preserving magnitude. For a rectangle with angular half-widths $h_a,h_t$ in radians, the interpolation from its centre to any point has direction-vector speed at most $\max(h_a,h_t)$ and acceleration at most $(h_a+h_t)^2$. The speed estimate follows from $\sin^2(t)h_a^2+\cos^2(t)h_t^2$. For one cell with scaled radius $r$, the complex Taylor remainder has magnitude bounded by

$$
\tfrac12\{r^2\max(h_a,h_t)^2+r(h_a+h_t)^2\}.
$$

Sum the remainders over cells. The norm of the affine field approximation is convex, so the largest corner value bounds it on the box. Bisect the longer side of boxes whose upper bound can still improve the peak. We retain a witness direction, add a $10^{-8}$ numerical allowance in voltage and target a width of 0.001 dB for the squared round-trip power. This is a numerical enclosure with a rounding allowance. No directed-rounding interval library is used. The result bounds this sector at this design, leaving the phase optimization itself local.

## Continuous and quantized RIS controls

[The comparison](independent_ris.py) allows an independently programmable 100-cell surface for each target. For a fixed target, relabel the steering rows with the intended row $a_0$ first. For any complex weights $w$ let

$$
L(w)=\max_{v\in\mathcal A^M}|(a_0-w^TA_{-0})v|.
$$

The alphabet $\mathcal A$ is the unit circle, two phases or four phases. For continuous phases this support equals the sum of the coefficient magnitudes. For finite alphabets use $|z|=\max_\alpha\mathrm{Re}(e^{-\mathrm{i}\alpha}z)$. At a fixed angle the best word is elementwise. Its switches occur at the half-step boundaries. Sorting the breakpoints and testing one angle per interval enumerates the relevant words up to a common phase rotation.

Hölder's inequality bounds the SINR at every feasible word by

$$
\eta\left[L(w)^{4/3}+\eta^{-1/3}\sum_j|w_j|^{4/3}\right]^3.
$$

Indeed, $|a_0v|\le L(w)+\sum_j |w_j|\,|a_jv|$. Apply Hölder after scaling the interfering amplitudes by $\eta^{1/4}$. We optimize $w$ only to tighten the bound. Every proposed bound is evaluated again with the exact support function and an absolute $10^{-8}$ voltage guard. A search failure does not produce a claim of optimality.

For the discrete cases compare quantization of a continuous solution with the words proposed by the support calculation. Then test single-cell and two-cell changes until no improvement above $10^{-10}$ in linear SINR remains or 45 passes are exhausted. The joint method keeps the better initial candidate. The continuous and discrete records include the final phases and weights for the bound. Performance with and without the transmitter phase ramp is reported separately because the one-third-wavelength increments cannot in general be represented by either finite alphabet.
