# Figure 9 with finite subpanels

[Geometry and amplitude](../INSTANT.md) · [Geometry factors](geometry.csv) · [Sum rates and paired errors](rates.csv) · [Cell sum](finite_sum.py) · [Independent MATLAB check](check_cells.m)

![Sum rate with two laws for diffuse scattering](aperture.svg)

## What is being tested

The area gain $A/(\lambda d)$ assumes that voltages across one reflecting subpanel add coherently in the desired direction. A 2 m subpanel spans 80 wavelengths. A single phase per subpanel cannot generally make every path from every cell arrive at every terminal in phase. The blue curve retains the ideal approximation in [the physical-parameter sweep](../INSTANT.md). Orange and green change the within-panel coherence and solve the beam and 25 phase controls again. The direct reference disables reflection. Only the last two curves change between the left and right views.

The physical reconstruction uses 25 tilted subpanels, $L=1,\ldots,7$, $200\times20L$ cells **per subpanel** at a 1 cm pitch and a wavelength of 2.5 cm. This is a different size convention from the archived run with 600 to 4,200 elements **over the whole surface**. Each geometry uses six terminals on a 10 m ring, a 12 dB satellite factor, a 0 dB ground factor, 100 W and ten protected links at +3 dB. All six rate terms include noise and mutual interference.

## Finite sum

Let $x$ denote a subpanel centre, $c_n$ the displacement of cell $n$ in its tilted plane and $a$ an endpoint. Write $\delta_n(a)=\|x+c_n-a\|-\|x-a\|$. The departure and arrival use the **sum** of path lengths. Python rationalizes this difference of distances. MATLAB splits the displacement into parallel and perpendicular components and adds a curvature correction.

With $N=4000L$, $k=2\pi/\lambda$, incident feed centre $s$, ring centre $o$ and user $u$, the two geometric voltage factors are

$$
h_{\rm flat}(u)=\frac{1}{N}\sum_n e^{-ik[\delta_n(s)+\delta_n(u)]},\qquad
h_{\rm focus}(u)=\frac{1}{N}\sum_n e^{-ik[\delta_n(u)-\delta_n(o)]}.
$$

Uniform drive applies no internal compensation. A fixed bias $k[\delta_n(s)+\delta_n(o)]$ focuses at the centre of the ring. This assumes a preconfigured phase profile inside a subpanel. All users and realizations see the same profile. Neither method adds adaptive cell controls. The centre of the satellite feed array approximates the incident direction. `feed_radians` reports the largest per-feed phase discrepancy. `mean_power` averages $|h|^2$ over 150 user and panel pairs with equal weight.

Let $\mu$ be the deterministic panel contribution on the ground hop and $B-\mu$ the diffuse voltage. Replace $B$ by

$$
B' = h\mu + \sigma(B-\mu).
$$

The left chart holds diffuse variance at the panel scale ($\sigma=1$). The right assumes independent, equal-variance cell contributions averaged in voltage ($\sigma=1/\sqrt N$). Gaussian innovations are shared across comparisons. This controls one modeling choice at a time. Both retain common per-panel amplitudes, the original separable satellite hop and the same power and receiver constraints. Neither resolves radiation patterns, polarization, element coupling, shadowing or measured spatial correlation. The ideal curve is a reference without a general bound on a re-optimized nonconvex objective.

## Numerical checks

Each setting uses the same 1,000 channel IDs as its references. For each new design, [the joint solver](../joint.py) receives up to 600 steps. A reported pass requires both simplex gap and phase-gradient norm at most $10^{-5}$. `blocked` and `cap` count separate failure modes. Retain all feasible endpoints, including those that miss the stop. Paired differences subtract the indicated reference on the same realization. Their standard errors use the sample deviation of differences divided by $\sqrt{1000}$. A win exceeds the reference by more than $10^{-7}$ bit/s/Hz.

From this directory run `python -B replay_sum.py --level 7 --control focus --draws 1000 --save new.csv` for a new solve. Controls are `flat`, `focus`, `flat-independent` and `focus-independent`. For the saved comparison, `python -B compare_sums.py` reloads each phase and share, solves again for prices without using saved prices, checks optimality residuals, downlink sum, total power and SINR margin and reconstructs the tables and chart. Add the parent folder to the MATLAB path and run `check_cells` to validate the cell geometry and 28,000 terminal designs in a second implementation.

The [separate second-order check](../refinement/README.md) revisits all missed stopping tests without changing this comparison.


### Numerical size of the effect

At 28,000 cells per panel the direct rate is 18.9345 and the ideal panel gives 36.5256 bit/s/Hz. With panel-level diffuse power the uniform and centre-focused designs give 33.1085 and 34.3923. With independent cells these fall to 20.1268 and 24.1375. Focusing raises mean coherent power from 0.00689 to 0.35044 in this geometry. The scattering assumption matters even more than the deterministic phase correction in this example.

All 28,000 new solves met both first-order thresholds. The largest reported absolute discrepancy among the geometry and physical validations in [MATLAB](native.json) is below $2\times10^{-11}$. These are model sensitivity results. They do not identify the actual spatial correlation of a deployed panel.
