# How the six-user reconstruction works

[Experiment guide](README.md) · [Parameter provenance](SOURCES.md)

The model retains a separate stream from every serving satellite to each terminal. Satellites cooperate through their beamformers. The receiver adds powers from distinct streams. A single phase vector serves all satellite paths through the RIS dedicated to a terminal. Simulations condition on one orbital snapshot.

## Finite-Rician channel

For a fixed satellite and user, write the effective column as

$$
h=d+\epsilon+(A+Z)\Phi(r+\eta),
\qquad \Phi=\operatorname{diag}(\phi),\quad |\phi_k|=1.
$$

The three independent zero-mean proper Gaussian terms have per-entry variances $v_d$, $v_A$ and $v_r$. Direct and reflected means are $d$, $A$ and $r$. The same $r+\eta$ is used across satellites and on the GEO interference path at this user. Entries of $Z$ are independent. Each panel serves its designated terminal only. The simulations follow the code's idealized, independent linear power coefficients. A served user and the protected terminal share coordinates. Their deterministic directions therefore coincide on each satellite. Their diffuse terms are independent in this statistical model. Spatially correlated scattering, pointing errors and imperfect instantaneous CSI would need extra assumptions.

Let $m=d+A\Phi r$, $B=v_r AA^H$ and $f=v_d+v_A(\|r\|^2+Mv_r)$. Then

$$
C=fI+B,\qquad Q=\mathbb E[hh^H]=C+mm^H.
$$

The GEO contribution uses this same expression with one row. Each user's fixed denominator term $b_i$ equals the GEO second moment plus unit receiver noise. On the protected link $\Psi_j$ is the direct second moment. Long-link normalization by $k_BT B_\mathrm{w}$ occurs once.

With a deterministic adaptive beam $w_{ju}$, satellite $j$ contributes $|m_{ju}^H w_{ju}|^2$ to the desired signal at user $u$. Its interference and channel uncertainty there equal

$$
\sum_{i\ne u}|m_{ju}^Hw_{ji}|^2+\sum_i w_{ji}^H C_{ju} w_{ji}.
$$

For all three beam families, sum the desired powers to form a numerator. Sum the interference and uncertainty terms and add $b_u$ to form the denominator. This use of mean amplitudes represents a receiver decoding from statistical channel knowledge. The non-coherent streams do not introduce cross-terms between different satellites.

The statistical matched beam uses $\sqrt{p}\,m$. Its expected transmit power is $p\|m\|^2$. The two-timescale matched beam uses $\sqrt{p}\,h$, with transmit power $p\,\mathrm{tr} Q$ in expectation. The corresponding desired powers are $p\|m\|^4$ and $p(\mathrm{tr}Q)^2$. For different receiving and scheduled terminals the TTS cross term per unit $p$ is $\mathrm{tr}(Q_iQ_u)$. For a common terminal it is $\mathbb E\|h\|^4$. TTS protection uses $p\,\mathrm{tr}(\Psi_j Q_{ju})$.

### Fourth moment without a large subtraction

Condition on $r+\eta$. Write $q=\|d+A\Phi(r+\eta)\|^2$ and $F=v_d+v_A\|r+\eta\|^2$. The conditional channel has isotropic noise $FI$. The conditional mean and variance of $\|h\|^2$ are $q+NF$ and $NF^2+2Fq$. Hence

$$
\begin{aligned}
\bar q &= \|m\|^2+\mathrm{tr} B, \qquad \mathbb E F=f,\\
\mathrm{Var}(q)&=\mathrm{tr}(B^2)+2m^HBm,\\
\mathrm{Var}(F)&=v_A^2v_r(2\|r\|^2+Mv_r),\\
\mathrm{Cov}(q,F)&=v_Av_r\{\mathrm{tr} B+2\mathrm{Re}[m^H A\Phi r]\},\\
\mathrm{Var}(\|h\|^2)&=\mathrm{Var}(q)+2f\bar q+Nf^2
       +2(N+1)\mathrm{Cov}(q,F)+N(N+1)\mathrm{Var}(F).
\end{aligned}
$$

[moments.py](moments.py) uses this variance directly in the interference denominator. [replay.py](replay.py) and [check_six.m](check_six.m) instead combine the raw conditional fourth moment $q^2+2(N+1)qF+N(N+1)F^2$ with the independent cross-user moments. [An exact quadrature test](test_design.py) uses five values for each of five primitive complex variables. It matches the complex normal moments up to bidegree $(2,2)$ for each variable, which suffices for this product channel.

In the direct-only limit the self-variance is $2v_d\|d\|^2+Nv_d^2$. The archived TTS expression omitted one $v_d\|d\|^2$. That single change accounts for a material part of the direct TTS gap at 0 dB. [Historical coefficients](historical_terms.py) keep the old convention available for comparison.

## Max–min power step

With RIS phases fixed, let $x_k\ge0$ be the transmit power of stream $k=(j,u)$. Define $S_{ki}$ as the desired power at user $i$ per transmitted watt divided by $b_i$. Only entry $u$ can be nonzero in that row. Let $D_{ki}$ be the corresponding total received power, including the desired term, divided by $b_i$. Let $L_{k0}$ be GT leakage per transmitted watt divided by the interference limit. $L_{kj}=1/P_j$ for the transmitting satellite and the remaining satellite entries vanish.

The fractional objective $\xi=\gamma/(1+\gamma)$ increases with the SINR $\gamma$. A common feasible $\xi$ obeys

$$
(S-\xi D)^Tx \ge \xi \mathbf 1,\qquad L^Tx\le \mathbf 1.
$$

Use nonnegative vectors $t$ over terminals and $\rho$ over resources, each of unit sum. Multiply the first inequalities by $t$, use $x^TL\rho\le1$, and obtain

$$
\xi\le\frac{x^TSt}{x^T(Dt+L\rho)}
\le\max_k\frac{(St)_k}{(Dt+L\rho)_k}.
$$

This is an upper bound for every such price pair. It also applies to adaptive precoding by maximizing the last quotient over every unit beam direction. For satellite $j$ that quotient has rank-one numerator and positive definite denominator

$$
R_j=\sum_i (t_i/b_i)Q_{ji}+\rho_0\Psi_j/I_\mathrm{max}+\rho_j I/P_j.
$$

The maximizing direction is proportional to $R_j^{-1}m_{ju}$. The maximum is $(t_u/b_u)m_{ju}^H R_j^{-1}m_{ju}$. No solver-specific variables are needed to reconstruct it.

[power.py](power.py) first tries the GT-only budget using a semismooth Newton step. When additional budgets bind, the adaptive solver refines the price vectors using a small SLSQP epigraph problem. For fixed directions, a parameterized linear program and its dual derivative update the common target. A returned design is rescaled into its budgets, measured by direct signal and interference evaluation, and paired with its independently valid price bound. The relative gap test is $(\mathrm{upper}-\mathrm{achieved})/\max(1,\mathrm{upper})\le 2\cdot10^{-7}$. A local solver status alone never certifies a power allocation. These are floating-point bounds with explicit residuals, conditional on the phase vector and adopted channel law.


## Passive control

The [three methods](angles.py) retain the paper's different information requirements.

- **AP-AO** starts with the direct adaptive solution. For a given active beam, changing one user's RIS affects only that receiver's SINR. The code optimizes each angular subproblem, then resolves the active max–min allocation. Stop at relative objective change below $10^{-5}$, with a cap of 100 outer iterations.
- **MR-PA** uses the AP-AO phase vector and re-solves the power allocation for the selected matched beam. Statistical and two-timescale matching reuse the same phases.
- **MR-TS** starts from the corresponding no-panel allocation. A smooth fixed-coefficient phase solve at $\mu=1$ precedes one power refresh. The resulting coefficients are held fixed during ten phase solves at $\mu=1,1/2,\dots,1/512$. The final power step enforces every budget. This uses a predetermined continuation in place of an unspecified count of repeated equal-temperature solves. The stable soft minimum shifts the exponents by the current minimum. The full squared interference residual follows the paper's objective. The supplied older implementation used the squared positive part.

Angular coordinates parameterize the product of complex circles. Analytic gradients drive L-BFGS with a Euclidean angular gradient norm limit of $10^{-6}$ and at most 3,000 iterations per block. Each experiment uses three candidate starts. The first aligns each user's strongest direct mean and reflected mean on one link. The other two use PCG64 phase streams generated by NumPy from integers $[3460068,1]$ and $[3460068,2]$. The starts are paired across methods and operating points of equal dimension. All outcomes, including intermediate residual misses, participate in the report. Candidates passing the block tests have priority, with objective as the tiebreaker. If none pass, the selected endpoint remains identified as unresolved.

A block gradient is measured on that block's output. After the next active step the passive gradient can change. The AP record therefore includes the final fixed-beam phase gradient too. Relative improvement alone does not establish joint stationarity.

### Additional design options

The **joint refinement** in [joint.py](joint.py) differentiates through the optimized active value on regular solution branches. Write $n_i$ and $d_i$ for the unnormalized desired power and complete denominator, and $l$ for resource usage divided by its limits. At a differentiable solution with $\lambda_i=t_i/b_i$ the envelope expression is

$$
d\gamma=\frac{\sum_i\lambda_i(d n_i-\gamma\,d d_i)-\gamma\rho^T d l}{\sum_i\lambda_i d_i}.
$$

The expression uses the current primal and dual solutions. It proposes phase updates and can change abruptly on a change of active links. For AP the starting point is AP-AO. For MR the starting point is the better of the PA and TS endpoints. Each new point undergoes a fresh power allocation. We retain the best certified feasible trial from at most 60 L-BFGS iterations, and report optimizer status, residual and unresolved power trials. This is a separate, more costly design with extra opportunities to improve the objective.

The **association diversity** control in [routes.py](routes.py) addresses a symmetry of the six-user example. The outer satellites are equidistant from each equatorial terminal. For each of their four joint assignments, align the two equatorial paths to the designated satellite and the others to the satellite on their side of the equator. Start regular AP alternation at the resulting feasible active solution. No association is enforced after initialization. Retain the better certified AP design or the joint seed and transfer the resulting phases to fresh MR power allocations. A better adaptive minimum can lower performance after a transfer to a different beam family. The report keeps both outcomes.

### Budget continuation

A higher power or GT limit preserves every feasible solution at the preceding limit when the other settings are fixed. Local phase optimization at each point can nonetheless switch to a poorer solution. [budget.py](budget.py) starts with the joint refinements and processes each such sweep in ascending order. At every higher limit it solves the power problem afresh for the preceding retained phases. A second candidate is the independently optimized design at the new limit. The better certified design carries its phases to the next step. We retain the new local design on ties within $10^{-8}$.

The [incremental records](budget.json) store both scores, the identity of the preceding phase design and the new coefficients and prices whenever it wins. For a replacement, replay reconstructs the phases at the source point and checks the full received powers and budget at the current point. The method uses no article readings. A decline exceeding $10^{-6}$ triggers a verification failure. Power and interference controls with matching geometry are eligible. Changing the Rician factors or array shape changes the model, so those sweeps have no analogous guarantee. The original curves remain in the comparison for inspection.

## Sample check

[sampling.py](sampling.py) generates 1,000 draws of all primitive complex Gaussian fields per configuration after design. The seed sequence is $[3460068,2026,J,N,M]$, with PCG64 and blocks of 50. Identical exogenous draws feed every method at that configuration. The same dimension key also couples the signed and folded angle variants. One random RIS-user vector serves all satellites in each draw. TTS beams use the instantaneous effective channel. The TTS power and protection limits are expectations.

For a complex desired amplitude $z$, use $(|\sum z|^2-\sum|z|^2)/(L(L-1))$ to estimate $|\mathbb E z|^2$ from $L$ draws. Sum these estimates over satellites to obtain the numerator. The denominator uses sampled total received power minus this estimate. This estimates a ratio of moments. Averaging instantaneous logarithms would answer a different question. The ratio itself still has finite-sample bias.

Each standard error uses the first-order influence function of the ratio at the analytic moments. Its numerator contribution for one amplitude is $2\mathrm{Re}[\overline{\mathbb E z}\,z]-|\mathbb E z|^2$. We also store standard errors of the paired differences against the corresponding direct beam. Correlated settings and multiple user checks make isolated large standardized errors possible. The sampling table is an uncertainty diagnostic. It never filters or rescales the analytic curves.

## Computation-time protocol

[grouped_time.py](grouped_time.py) times one deterministic start with joint refinement disabled. It precomputes the same inputs as the single-call version for each kernel. After one warm-up per kernel, five groups rotate the configurations and method order. Each group repeats the kernel until both process CPU and wall clocks have accumulated at least 0.5 seconds. The [group records](grouped.json) retain the actual elapsed times, evaluation counts, last achieved objective and per-call times. The [main chart](figure-13.svg) shows the median of those five per-call measurements for each quantity. This amortizes the CPU timer's observed 15.625 ms increments.

The earlier [single-call control](figure-13-single.svg) remains available in [diagnostics.py](diagnostics.py) and [timings.json](timings.json). It warms each configuration once and rotates the order of the three configurations over the next five repeats. Within each configuration, raw channel construction is outside the timers. Each method stores wall and process CPU times in seconds. Both plots convert the new times to milliseconds. The original wall and CPU bar readings are in seconds. A zero CPU entry can result from timer resolution.

The `median` value is the median time inside that method's own kernel. `inclusive` takes the median after adding prerequisite kernel times within each repeat. AP-AO includes direct AP initialization. TS includes the corresponding direct MR solve. PA includes direct AP initialization and AP-AO. These controls isolate the cost of transferring an existing phase vector from the cost of acquiring it. The benchmark excludes Monte Carlo draws, I/O, one-off channel setup and chart generation. The article and local timing experiments use different hardware, numerical libraries, stopping conditions and solvers.

## Inspect a design

Each file in `results/base` or `results/signed` contains a list. The first and last case IDs in each filename are inclusive. The same IDs under `samples` select the paired checks. The [sweep definition](sweep.py) maps each figure, zero-based ordinal and series to its case. Several panels share a case. The sum-rate panel also reuses the design.

```python
from replay import iter_bank, replay

point = next(r for r in iter_bank("signed") if r["id"] == 29)
print(point["settings"])
print(point["methods"]["AP-AO"]["sinr"])
print(replay(point))
```

- `t` and `rho` are the two price vectors. `coeff` holds the satellite-by-user matrix of transmit watts for unit AP directions or scalar $p$ for unnormalized matched beams. `angles` contains radians, one row per user. PA inherits AP-AO phases. MR-Route inherits AP-Route phases.
- `sinr`, `power` and `gt` are per-user linear SINRs, per-satellite watt loads and normalized aggregate interference. `value` is the minimum. `upper`, `gap` and `certified` refer only to the power allocation at that phase vector.
- `control.trials` for AP-AO and TS retains one diagnostic record per start. `winner` is zero-based. `failed` counts gradient misses, and `max_power_gap` includes intermediate power steps. The winning AP trace also includes the outer convergence record. Joint stores the optimizer status, gradient and objective before refinement. A nonzero optimizer status is retained even when the accepted design improves.
- `associations` records all four alternative AP starts. `choice` gives the two selected satellite indices, numbered 1 to 3. A pair of zeros retains the AP-Joint design. The matched power transfer is solved anew either way.
- `samples` contains estimates and standard errors. `paired_se` uses matched exogenous draws for that method and the no-panel version of the same beam family. Repeated architecture labels and shared seeds preclude treating all comparisons as independent replications.
- The `aperture` folder contains a smaller sensitivity study. Its 96 probe indices identify the two 48-setting alternative single-satellite grids. These records contain only AP-AO and MR-TTS-TS. The separate [sample file](aperture-samples.json) uses the same 1,000 underlying random draws per setting as the main SST comparison. The alternative layout has dense and MATLAB checks. No direct contrasts are calculated on this subset.

## Scope

The new solver replaces repeated quadratic-transform subproblems for the fixed-phase blocks. The phase-design principles, non-coherent power combination, finite-Rician moments, max–min criterion, and separate protection and power budgets remain explicit. The simulation steps and random starts here are a new reproducible protocol. The [earlier study](../../strict/validation/cooperative-figures-20261229/README.md) retains the original algorithm-oriented calculations, implementation history and source limitations.
