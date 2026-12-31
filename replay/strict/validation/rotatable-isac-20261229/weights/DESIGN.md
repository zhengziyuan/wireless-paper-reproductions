# The 37 weights of Figure 17

[Results](README.md) · [Endpoint controls](../fixed/METHOD.md) · [Path visibility](../gates/README.md) · [Marker recovery](../curves/README.md)

## Objective and common inputs

Use the reconstructed weight grid 0.1 through 0.9 in tenths, 1 through 9, 10 through 90 in tens and 100 through 1,000 in hundreds. The BS has four elements on a 2 × 2 panel, exponent 2, two communication users, 1 W total power and two nonzero target bins on the 66-direction array. Within each channel the two direct paths per user, positions, noise, initial beam, and angle limits are the same for all weights. We recover the exact 30 dBm scene at weight 10. The previous [100 endpoints](../fixed/README.md) in each implementation reappear at this point.

The direct-link computation disables only the two paths between the BS and RIS and fixes the BS angles to zero. Its objective is $R - \rho E$, with throughput $R$ and normalized pattern error $E$. With pattern vector $p$ and target $t$, refitting the amplitude to $(p^T p)/(p^T t)$ gives

$$
E=1-\frac{(p^Tt)^2}{(t^Tt)(p^Tp)}.
$$

The two nonzero target weights give $t^Tt=2$. The communication and sensing terms retain their relative scale. Weight multiplies the gradient and the quadratic curvature of the sensing surrogate. Inverting the original matrix by a direct solve at the returned multiplier checks the eigensystem and scalar bisection for the first update. We also check feasibility and complementarity. The reported residuals are in [inputs.json](inputs.json).

Each channel starts anew at each weight. The inner block allows 10,000 updates and uses the original signed relative objective or relative displacement test at $10^{-6}$. Alternating optimization allows 500 blocks with a signed relative utility threshold $10^{-5}$. A capped inner block remains in the record even when the outer test passes. We keep every returned design when computing a mean. The measured terminal gradient, power residual, and original stopping decision answer different questions.

## Independent comparisons

Both implementations solve each new direct configuration. A separate evaluation rebuilds the fields from the physical directions and evaluates both terminal designs. The full matrix derivative is checked by varying the beam in a fixed complex direction and refitting the amplitude. MATLAB also forms an independent matrix gradient and compares the projected residual on the power ball. Each archived witness carries the channel index followed by four diagnostics per endpoint. The order is channel field, normalized metric error, relative gradient error and scaled projected-gradient difference.

A candidate obtained at one weight remains feasible at all the others on the same channel. The `support` object scores every channel's 37 actual solutions at all 37 weights. A gain above $10^{-6}$ supplies a feasible competitor. We leave the original algorithm's solution unchanged. A separate calculation compares the 37 mean scores obtained by choosing one alternative weight for all channels. These controls test global optimality and cannot replace the original termination rules.

A stricter [comparison](competition.py) excludes alternatives and target runs that miss any stopping condition. It reconstructs both objectives from the saved beams and scores each competitor at power at most $(1-10^{-12})P$, scaling down only when needed. The original returned target retains its actual power, including any numerical excess. Uniform positive power scaling changes the rate. It also scales the fitted amplitude by the same factor, so NMSE stays fixed. [The counts and ten largest improvements](interior.json) retain the same $10^{-6}$ gain test. A larger score demonstrates a better feasible solution on this channel. It supplies no proof of the global maximum.

## Comparing the two fixed-BS curves

There is no direct-only curve among the four plotted traces in Figure 17. We can test a necessary condition on each of the two fixed-BS traces. For a blocked channel both phase updates and all permitted rotation updates stop immediately at every outer iteration. Hence every blocked channel has the same direct-link trajectory at the same weight. Only the 56 blocked channels can be transferred in this way.

Sum their individual rates and divide by 100. This gives a lower bound on the mean for a complete reflecting run because the other channels have nonnegative rates. The normalized error for any returning solution with positive target overlap lies in $[0,1]$ by Cauchy–Schwarz. The analogous partial sum lower-bounds the mean error. Adding 0.44 bounds it above. We repeat this check using only transferred channels with all original termination tests passed. Remaining channels then contribute an interval of the corresponding wider length.

The comparison allows the original coordinate tolerance, $2\times10^{-5}$ of each axis range. It tests every visible marker against every weight. Surviving this test does not associate a marker with a particular weight. A marker or a weight can also be missing from the plotted path. The reconstructed input bank and the visible paths cannot identify the original channel draws or the authors' treatment of unfinished runs.
