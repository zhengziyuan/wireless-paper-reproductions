# Statistical grid search and physical rate evaluation

[Results](README.md) · [中文](GUIDE.zh.md) · [Shared search proof](../../../strict/validation/two-timescale-ma-20261229/sets/PROOF.md) · [Implementation](fullgrid_search.py)

## Source and geometry

Use the first 50 simulated layouts in [geometry.json](../inputs/geometry.json). The two-dimensional direction is the recovered folded convention $(Y/r,|Z|/r)$. The normalized gain $b_i=10^7 r_i^{-2.8}$ includes the reciprocal of the receiver noise power. The system has $N=4$ or $6$ transmit antennas, $M=N-1$ single-antenna users, total transmit power 1 W and linear Rician factor 100. Distances $r_i$ are in metres. Array coordinates are in wavelengths.

* The horizontal coordinate spans $[-1.6,1.6]$. Four antennas use the same vertical span. For six antennas the vertical coordinate spans $[-1.6,2.4]$.
* Both axes include their endpoints and have $D$ sites. A site has zero-based number $iD+j$, with the vertical index $j$ varying fastest.
* Four antennas use $D=3,\ldots,18$. Six antennas use $D=3,\ldots,12$. There are 26 distinct grids for every layout. A statistical choice is an unordered set of $N$ distinct grid sites.

For index differences $a,b$, let $w=32$ for the square and $40$ for the rectangle. The distance condition in wavelengths is exactly

$$
(32a)^2+(wb)^2\ge [5(D-1)]^2 .
$$

Equality is allowed. This integer test is compared with an exact rational test on the binary64 endpoints and all intermediate coordinates. The C enumerator requires separation to depend only on displacement. The search generates the axes by interpolating the two endpoints directly. The earlier coordinate formula in [grids.py](../grids.py) scales and shifts a symmetric axis. Their maximum difference is required to be below $2\times10^{-14}$ wavelengths. In the rectangular $D=9$ case an exact vertical step of $0.5$ wavelengths makes rounding near equality important. The public scoring code retains the original coordinate formula and checks the integer separation mask.

## Long-timescale selection

Let $V_{pi}=\exp(2\pi \mathrm{i}\, t_p^T u_i)$ for a chosen coordinate $t_p$ and direction $u_i$. Write $G=V^H V$ and $\eta=201/101^2$. For MRT the product being maximized is

$$
\prod_{i=1}^M\left[
1+\frac{b_i^2(N^2+N\eta)}
{N\sum_j b_j+\sum_{j\ne i}b_i b_j(N\eta+100^2 |G_{ij}|^2/101^2)}
\right].
$$

For ZF, put $C=(I+100G/N)/101$. The product is

$$
\prod_{i=1}^M\left[1+\frac{b_i}{M[C^{-1}]_{ii}}\right].
$$

Logs to base two give the released statistical scores. These are the same objectives as the [source-based implementation](../grids.py). The shared kernel expects unnormalized gain and absolute noise. Supply $b_i\,10^{-11}$ and $10^{-11}$ respectively. For MRT store a separate phasor for each direction difference. For ZF store user waves and the factor $\sqrt{100/101}$. The code also recomputes every surviving placement with the direct statistical formulas.

### Enumeration and precision

1. The Python and MATLAB operands originate separately in [fullgrid_search.py](fullgrid_search.py) and [grid_fields.m](grid_fields.m). Each uses the same recovered directions and gains. Their axes, gains, waves and phase differences are compared before screening.
2. The [C screen](../../../strict/validation/two-timescale-ma-20261229/sets/sets.c) groups translations and central inversions of increasing tuples. It does not group arbitrary rotations or mirror images. For a normalized bounding rectangle of index spans $a,b$ there are $(D-a)(D-b)$ translations per orientation. A centrally symmetric shape has one orientation, the other shapes have two. The population including multiplicities is independently checked by graph counting or a column transfer calculation in [orbits.py](../../../strict/validation/two-timescale-ma-20261229/sets/orbits.py).
3. Four vector lanes process two layouts and the two implementations of each layout. Every lane has separate coefficients, maxima and shortlists for each objective. The search is single-threaded. For five-user ZF a bound from one neighboring column can screen a shape before full factorization.
4. The [shared error analysis](../../../strict/validation/two-timescale-ma-20261229/sets/PROOF.md) assumes IEEE binary64, round to nearest, disabled fast math and disabled floating-point contraction. A relative product allowance of $10^{-6}$ is inside the retained window of $10^{-5}$. The gap of these constants also covers the $10^{-11}$ bit/s/Hz deployment tolerance. The maximum product can differ from a near-tie by a factor of at most $2^{10^{-11}}$ at that tolerance. Every short-listed shape is re-expanded at **all** allowed shifts and orientations. The finite trigonometric values need not respect the ideal symmetry exactly.
5. Python compares the resulting positive rational products exactly on each language's frozen operands. [MATLAB](check_fullgrid.m) separately regenerates its operands and uses [integer products](../../../strict/validation/two-timescale-ma-20261229/sets/exact_grid.m), requiring exact integer conversion after multiplying by $2^{128}$. The exact winner, number of exact ties and SHA-256 digest of the reduced positive numerator and denominator separated by `/` must match the Python calculation on those same MATLAB operands. This is an independent final comparison following a shared C screen.
6. `strict` is the lexicographically earliest **exact** maximizer on each language's finite operands. `chosen` preserves the deployment convention of the earlier $D=3,4$ search. Take the lexicographically first increasing tuple whose score differs from the maximum by at most $10^{-11}$ bit/s/Hz. The code uses the base-two logarithm of the ratio of the exact maximum to the candidate product, converted to double for this last near-tie comparison. This convention avoids choosing an arbitrary translation solely through a last-bit difference. The main `grid` row uses the Python `chosen` tuple at every resolution, irrespective of its achieved rate.

The result establishes full coverage for this **statistical** model subject to the stated screen arithmetic. The exact comparison refers to the surviving binary64 operands. It makes no assertion about exact evaluation of trigonometric functions on the real numbers.

## Short-timescale evaluation

In the [channel model](../channels.py), the realized array channel with unit noise is

$$
H_{pi}=\frac{10\sqrt{b_i}V_{pi}+Z_{pi}}{\sqrt{101}}.
$$

The archived $Z$ is the pre-scaled field in the two `fields-*.json` files. Fresh scattering uses the same seeded PCG64 construction as [the earlier ordered experiment](../finite.py). For zero-based layout $g$ the seed sequence is `[241005912, 2, g]`. Each draw has two $8\times7$ real normal blocks. Combine the real and imaginary parts, scale by $\sqrt{b_i/2}$, and take the leading $N\times M$ block. All designs on a given layout see exactly the same scatter samples. There are 10 archived draws and 1,000 independently generated draws per layout.

MRT scales the complete channel by its Frobenius norm. ZF uses $W_0=H(H^HH)^{-1}$ and normalizes every column to squared norm $1/M$. Python forms the ZF directions by QR decomposition. MATLAB solves the normal equations. Both check total transmit power and ZF leakage, then compute

$$
R=\sum_i\log_2\left(1+\frac{|(H^HW)_{ii}|^2}{1+\sum_{j\ne i}|(H^HW)_{ij}|^2}\right).
$$

No trajectory, mean rate or scatter realization from this step enters the preceding search. The public tables average draws within each geometry, then average 50 geometry means. Standard errors divide the sample standard deviation of the 50 means by $\sqrt{50}$. For comparisons, form each layout's difference first. `conditional_se` measures fresh-scatter Monte Carlo variation conditional on those layouts and selected arrays. It uses the square root of the mean within-layout variance divided by $50\times1000$.

## Which order is evaluated?

The statistical objective is unchanged by permuting antenna labels. An archived scatter realization assigns different fields to the different labels. A permutation can change the realized score even on the same set of sites. The primary curve assigns increasing site indices to successive antennas. The controls retain the earlier search's own ordering and a version with the same sites sorted. A reversal of the new deployment isolates the effect of exchanging antenna labels.

The $3\times3$ grid is a separate check. [The retained ordered experiment](../finite.py) considered all $9!/(9-N)!$ labeled arrays on each layout and the original ten samples. It also compared all $N!$ labelings of the statistical set. The present calculation reevaluates both alternatives on those ten draws and on the independent thousand without reselection. Higher resolutions have no claim of maximizing the finite-sample rate over every labeling.

If $(D_{\rm fine}-1)$ is divisible by $(D_{\rm coarse}-1)$, the finer grid contains every coarse site. The maximum statistical value cannot decrease in exact arithmetic. Each such layout pair is checked to $10^{-8}$ bit/s/Hz. This argument does not apply to non-nested grids or to the realized rates, which evaluate a different objective.

## Controls and interpretation

The [source continuous design](../continuous.py) starts at a two-row lattice of pitch 1.6 in the centered box. The sequential minorant iterations for MRT and ZF use the first accepted relative stop of $5\times10^{-5}$. The [refined design](../grids.py) compares [joint constrained updates](../accelerate.py) from pitches 0.5 and 1.6 on the statistical objective. Both continuous algorithms translate the centered box to the physical region after optimization. The six-antenna shift is 0.4 wavelengths in the vertical direction. The stationary lattices keep their origin at zero for both array sizes. Each fits inside its respective region. The continuous and stationary designs retain their own antenna labels across all grid resolutions.

For each control the fixed locations are recovered from the earlier implementation or built directly from the stated pitch. Every physical score is recomputed with the same power and beam rule as the grid search. The discrete choices need not underperform a continuous optimizer that stopped at a local solution. Neither continuous algorithm certifies a global maximum. These curves compare solution quality under different computational budgets. A search over billions of feasible placements serves as a numerical benchmark.

The fresh draws are independent across antenna labels in this model. A realized field stays with its label while alternative arrays on one layout are compared. The implementation has no spatially continuous diffuse field tying identical physical sites across label changes. In distribution the independent scatter law is invariant under relabeling and under a common translation of the array. A finite paired bank need not share that invariance. The ordering diagnostic uses held-out scatter on the same geometries, so it measures generalization to new fast channels conditional on those geometries.

If $\bar R_g$ is the average over $L$ fast draws at layout $g$, the plotted standard error is

$$
s_{\mathrm{layout}}=\sqrt{\frac{1}{B(B-1)}\sum_{g=1}^B(\bar R_g-\bar R)^2},
\quad B=50.
$$

For a paired difference, replace $\bar R_g$ by the difference of layout means. With $L=1000$, `conditional_se` instead uses $\sqrt{\sum_g s_g^2/(B^2 L)}$, where $s_g^2$ is the sample variance across the $L$ draws. Curves share both layouts and fast draws. Pointwise standard errors do not give simultaneous bands over a grid sweep.

## Independent checks

[The portable MATLAB routine](portable_fullgrid.m) needs only the public geometry, archived fields, chosen site indices and rate records. It recomputes the layout means on the ten archived draws and checks each statistical score with an independent calculation. [The full MATLAB routine](check_fullgrid.m) uses a second implementation for the physical returns, checks each paired draw of the main grid and the four controls against the Python exchange arrays, and separately evaluates the two ordered alternatives at $D=3$ against their layout means. It also recomputes the exact integer products of all surviving MATLAB placements. The [offline Python tests](test_fullgrid.py) link the published curves to the layout data and the MATLAB summaries.

## Why statistical and simulated values can differ

The ZF placement criterion uses the factor $N-M=1$ in these panels. One can see its scale in the pure line-of-sight limit. Hold $V$ fixed with full column rank, let $G=V^H V$, and take the Rician factor to infinity. Then $C$ tends to $G/N$. The effective SNR inside the statistical rate tends to

$$
\frac{b_i}{M N [G^{-1}]_{ii}} .
$$

For the actual deterministic channel $V\,\mathrm{diag}(\sqrt b)$ with equal power among normalized ZF columns, the received SNR is

$$
\frac{b_i}{M [G^{-1}]_{ii}} .
$$

That limiting factor of $N$ illustrates why the plotted physical ZF rates can exceed the statistical objective. It is neither an exact correction at a finite Rician factor nor a license to multiply a sum rate by $N$. Rescaling the SNR inside each logarithm can change the ranking of arrays with different trade-offs among users. This experiment keeps the same published statistical model for all placement methods and uses physical rates for the comparison.

## Reproduction cost

On one AVX2 host the complete paired search ran serially in seven pieces. The C screen took about 1,058 seconds in total. The search including setup, count checks, candidate expansion and exact comparisons took about 1,126 seconds. Generating the MATLAB statistical fields took 15 seconds. Python scatter export and physical scoring took 34 seconds. The full independent MATLAB checks took 291 seconds across three pieces. These are elapsed measurements for the recorded runs, excluding queue time and earlier production of the input banks and control arrays. Different processors and numerical libraries will give different timings.
