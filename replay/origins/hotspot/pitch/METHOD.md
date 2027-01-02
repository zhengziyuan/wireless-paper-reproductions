# What the spacing experiment can establish

[Results and commands](README.md) · [Grid](spacing.py) · [Continuous check](intervals.py) · [Hotspot service](delivery.py) · [MATLAB](check_pitch.m)

## A controlled change to Case 13

Use configuration B in the [geometry comparison](../CASE13.md). Keep all fifteen protected coordinates, the single hotspot and its tilted surface. Move the 16 transmit phase centres to $(s b_x,s b_y,550000)$ in metres, with $b_x,b_y \in \{-1.5,-0.5,0.5,1.5\}$. The nominal pitch $s$ is 0.2 m. The side between extreme centres is $3s$. Each element still uses the recovered voltage pattern for a 0.5 m effective diameter and a common downward boresight. The model prescribes the gain and the pattern independently. It includes no coupling, blockage or phase calibration errors. Spacings below the diameter should be interpreted cautiously if these are separate physical apertures. A larger pitch can also induce grating lobes. This is a test on a specified set of links.

For user $i$, let $C_i=E[h_i^H h_i]$ include the diffuse component, with a row channel and unit normalized noise. For this part of the problem there is no useful reflection path to a protected receiver. Transmitting the hotspot beam can only spend power and increase interference. Thus a failure **with the hotspot muted** excludes joint service at the same power. A strict feasibility margin leaves room for additional transmissions, whose actual performance needs an explicit design.

## First bound the protected users

Write $W$ for a matrix of normalized transmit beams with $\|W\|_F^2=1$. The actual beams are $\sqrt{P}W$, with $P=100$ W. Unused power cannot increase any interference-limited SINR relative to scaling all beams to full power. For linear SINR $\tau=10^{3/10}$ define $f=\tau/(1+\tau)$. A positive lower margin for each $i$ proves feasibility.

$$
g_i=w_i^H C_i w_i - f\left(P^{-1}+\sum_j w_j^H C_i w_j\right)>0.
$$

Positive prices $p_i$ summing to one give an exclusion test. Put $S=I/P+\sum_i p_i C_i$. If every matrix $D_i=f S-p_i C_i$ is positive definite then $\sum_i p_i g_i=-\sum_i w_i^H D_i w_i<0$ for **every** normalized $W$. The target fails. The [search](../protected_frontier.py) balances weighted maximum generalized eigenvalues against $S$ by a damped update on relative log prices. A positive Perron vector allocates downlink power at the resulting beam directions. For each sampled pitch, the final lower and upper endpoints are checked separately. The plotted quantity is the lower endpoint in dB. The upper endpoint and positive price witnesses are available at full precision.

## Between the 37 samples

A join between two points could hide an admissible pocket or a failure. The continuous check starts afresh with the geometry. It holds a witness fixed over a cell. For a cell with a feasible midpoint it uses the same $W$ throughout. For a failing midpoint it uses the same $p$. If the chosen witness is inconclusive, it tries smaller cells. Independent witnesses can apply on neighboring cells. This answers whether each pitch can be served with its **own** design.

The voltage pattern is

$$
A(z)=\frac{J_1(z)}{2z}+\frac{36J_3(z)}{z^3}
=\tfrac14\phi_1(z)+\tfrac34\phi_3(z),\qquad
\phi_n(z)=n!(2/z)^n J_n(z).
$$

Each $\phi_n$ equals the average of $\cos(zx)$ for the density proportional to $(1-x^2)^{n-1/2}$ on $[-1,1]$. To check the identity, expand the cosine. The even moments are $B(k+1/2,n+1/2)/B(1/2,n+1/2)$ and give exactly the Bessel series. The first two derivatives under the integral introduce factors of $x$ and $x^2$. It follows that $|A|,|A'|,|A''|\le1$. All protected rays obey $z^2<8$. In the normalized Bessel series the ratio of successive term magnitudes is $z^2/[4(k+1)(k+n+1)]<1$. The alternating sum is therefore strictly positive.

For each phase centre set $b=\|(b_x,b_y)\|$, let $r$ denote horizontal distance from the array origin to the terminal and $H$ the vertical distance. Along the full pitch range, the horizontal distance $\rho$ from that centre lies in $[r-b,r+b]$ when lengths are in metres. We use $|\rho'|\le b$ and $|\rho''|\le b^2/(r-b)$. For $d=\sqrt{H^2+\rho^2}$ we have $|d'|\le (r+b)b/H$ and $|d''|\le b^2/H$. Work with $z=\pi D\rho/(\lambda d)$ and the relative path $d-d_0=(s^2\|b_{xy}\|^2-2s\, b_{xy}^\top r_{xy})/(d+d_0)$, where $d_0$ is the distance from the array centre and $r_{xy}$ is the horizontal receiver vector, which removes a common carrier phase from each covariance without subtracting two large distances.

`Field.envelope` applies the product rule to $1/d$, $A(z)$ and the complex exponential. If $a$ is the real voltage vector including the path loss and $h$ adds the relative phase before the Rician scaling, then $C=(100h^Hh+\mathrm{diag}(a^2))/101$. A valid bound $M_i$ on $\|C_i''\|_2$ follows from

$$
\frac{2}{101}\left[100\left(\|h\|_2\|h''\|_2+\|h'\|_2^2\right)+
\max_j\left(|a_j a_j''|+|a_j'|^2\right)\right].
$$

A segment of width $\ell$ metres has chord error at most $M_i\ell^2/8$ in operator norm. This follows by applying scalar linear interpolation to each unit-vector quadratic form. With $q_i=\|w_i\|^2$, subtract $[(1-f)q_i+f(1-q_i)]M_i\ell^2/8$ from the smaller endpoint $g_i$. For an exclusion subtract $(f\sum_j p_jM_j+p_iM_i)\ell^2/8$ from the smaller endpoint minimum eigenvalue of $D_i$. This bounds the whole chord because the minimum eigenvalue is concave. Each retained margin must exceed $10^{-9}$. This is a numerical test in double precision. It applies to the range-reduced calculation. It does not use outward-rounded arithmetic. The direct implementation exponentiates the full 550 km path. Its cross-check on the 37 samples is a consistency test, separate from the numerical guard on the range-reduced witnesses. The code retains all undecided bands at a leaf width $25/2^{13}$ mm. Such a band can contain multiple crossings.

## Selecting examples before measuring service

Use the 500 mm diameter as a control when admissible. Also consider centres $s\ge500$ mm with both immediate neighbors on the sampled grid. Rank them by the **minimum protected lower bound** at $s-25,s,s+25$ mm. Break ties in favor of smaller pitch. Evaluate the top centre only if that minimum clears the target. This score is a rule on three specified points. The separate continuous classification checks what happens between them.

For each retained centre, run each method with the same list of 50 start identifiers (the direct one-user solution has neither phase choices nor a power-share choice, so all 50 coincide) with the original protected threshold, then evaluate the largest statistical objective on 1,000 common channel draws. Report the mean of the realized logarithms, its ordinary sample standard error and the within-draw difference from direct service. No start is selected by the draw average. The figures distinguish the logarithm of a ratio of average powers from the average of the realized logarithmic rates. The outage column is the largest individual protected miss probability estimate. Meeting the former constraint has no prescribed outage guarantee. See [reliability](../RELIABILITY.md) for policies with other objectives.

## A two-terminal diagnostic independent of the price search

An array with large pitch can give two distinct directions nearly identical responses. To test whether just **two** terminals obstruct admission, remove the other thirteen beams. This can only relax the problem. Let $A,B$ be the two covariances, $u,v$ the unit beam directions and $x,y>0$ the normalized powers. Set $x+y=1$ and $n=1/P$. Substitute $n(x+y)$ for the noise in both inequalities. At target $t>0$, the first receiver needs

$$
x\,u^H(A-tnI)u\ \ge\ t y\,v^H(A+nI)v.
$$

The second needs the same inequality with $A,B$ exchanged and $x,u$ exchanged with $y,v$. Multiplying gives a necessary condition in which the maximizations over $u$ and $v$ separate. Conversely, at the maximizing directions we can choose $x/y$ to meet the first constraint with equality. The second holds if and only if

$$
\lambda_{\max}(A-tnI,B+nI)>0,\quad
\lambda_{\max}(B-tnI,A+nI)>0,\quad
\lambda_{\max}(A-tnI,B+nI)\lambda_{\max}(B-tnI,A+nI)\ge t^2.
$$

The generalized eigenvalues are nonincreasing in $t$. The [pair test](grating.py) records their positive-part geometric mean minus the target. For the smallest such margin at each spacing it solves the scalar equality and reconstructs both beams under 100 W. This pair need not minimize the attainable SINR over every pair. Setting $n=0$ computes the interference-limited diagnostic.

For a separate geometric prediction let $d$ be the difference of the two horizontal direction-cosine vectors divided by wavelength. The relative plane-wave cycles per step are $sd$. A component near an integer creates nearly repeated array samples. Round $sd$ to the nearest integer vector $m$ at the first newly failing sample and estimate the alias centre as $s_*=d^\top m/(d^\top d)$. For a 4 × 4 array the squared normalized overlap in that approximation is the product of $[\operatorname{sinc}(4\delta)/\operatorname{sinc}(\delta)]^2$ over the two fractional offsets $\delta$. The table also gives the overlap from the full 3D channel. All admission tests use spherical ranges and the nonuniform pattern, including at $s_*$.

## An independent interval implementation

[MATLAB](check_intervals.m) uses its own phase calculation based on the horizontal dot product and `hypot`. It recovers beam directions from the largest generalized eigenvectors and checks matrix inequalities by Cholesky factorization after subtracting the chord allowance. Its subdivision tree is independent. It differentiates $z=(\pi D/\lambda)\rho/d$ via $z'=(\pi D/\lambda)H^2 \rho'/d^3$. The voltage integral gives $E[x^2]=\tfrac14/4+\tfrac34/8=5/32$, so $|A'|\le\sqrt{5/32}$ and $|A''|\le5/32$. This implementation may use fewer subdivisions. Both methods leave the same unresolved leaves untreated.

