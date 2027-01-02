# A service floor for each hotspot stream

[100 W sweep](../INSTANT.md) · [Paired results](rates.csv) · [Solver](reserve.py) · [Checks](service_rates.py) · [Independent downlinks](check_minimum.m)

A sum-rate objective can leave a hotspot terminal with essentially no service. In the baseline joint design, 13.42% of the 6,000 user-channel pairs have spectral efficiency below $10^{-7}$ bit/s/Hz. Choosing the highest sum across three algorithms on each channel increases this fraction to 16.02%. This extension changes the service requirement explicitly.

![Average sum rate and mean per-channel minimum](rates.svg)

## Scope and comparison

We use the Figure 4b reconstruction with six hotspot users, ten protected users, 100 W total power, a 20 dB satellite factor, a 0 dB terrestrial factor and a +3 dB minimum SINR for each protected user. All 1,000 realizations are shared. Each design is allowed to adapt to its realization. There is no claim of a fixed statistical guarantee on future fades.

Each positive floor $r$ applies to **all six users on each draw**. We independently start the 600-step joint optimizer with the original phases and uniform shares. The numerical target in the reduced problem is $10^{-5}$ for both the simplex gap and the norm of the phase gradient. Feasible outputs at a stop or a budget limit remain in the mean. The zero row uses the previous unconstrained [joint returns](../transferred/case-11.json) and [user rates](../transferred/users-11.json).

`paired` subtracts the zero-floor sum on the same draw. `paired_se` uses the sample standard deviation of the 1,000 differences divided by $\sqrt{1000}$. The approximate simultaneous intervals use Student quantiles with 999 degrees of freedom and Bonferroni allocation across four differences. The $10^{-7}$ threshold for wins and ties also exceeds the rounding uncertainty of six archived components. Sample uncertainty concerns fading at this fixed geometry. It excludes changes to geometry and model error.

The optional `pool_mean` inspects all five **complete** designs on each draw. It retains the best sum among designs meeting the requested floor within $10^{-8}$. This adds search budget and supplies a nested set of achievable values. It never combines rates from different phase or precoder vectors. A single local solve has no corresponding monotonicity guarantee as the floor increases.

## Results

In 763 of the 1,000 unconstrained draws at least one terminal receives less than $10^{-7}$ bit/s/Hz. For the four positive floors, MATLAB independently checked [all 24,000 user rates](native.json). Every channel meets its own floor to numerical precision.

| Floor per user | Mean sum | Mean weakest rate | Difference from zero floor | Paired SE | Original stops |
|---:|---:|---:|---:|---:|---:|
| 0 | 23.4209 | 0.4651 | — | — | 981 |
| 0.25 | 22.9957 | 0.7826 | −0.4252 | 0.0208 | 980 |
| 0.50 | 22.9682 | 1.0889 | −0.4528 | 0.0230 | 987 |
| 1.00 | 22.9457 | 1.4817 | −0.4752 | 0.0267 | 980 |
| 1.50 | 22.8898 | 1.7302 | −0.5311 | 0.0292 | 993 |

For these local designs the mean cost of the largest tested floor is about 2.27% of the unconstrained sum. The simultaneous interval for the paired change is [−0.6041, −0.4581] bit/s/Hz. On 173 individual draws the constrained search returns a higher sum than the zero-floor search. This is evidence of search dependence. The globally attainable unconstrained maximum cannot be lower. The best feasible member of the five-run pool illustrates this distinction.

## How the lower bounds enter the optimizer

Let $F$ collect the 16 effective rows at fixed surface phases, with the protected users first. Noise is normalized to one. Use the virtual uplink powers $p$ and unnormalized MMSE directions

$$
V=(I+F^H\operatorname{diag}(p)F)^{-1}F^H,\qquad R=FV,\qquad d_i=R_{ii}.
$$

The achieved SINR is $p_i/\alpha_i$, where $\alpha_i=1/d_i-p_i$ is the minimum interference plus noise for a unit-gain receive filter. Each target $q_i$ is $10^{0.3}$ on a protected link and $2^r-1$ on a hotspot link. Let $s$ have ten leading zeros and six nonnegative shares summing to one. We optimize the distribution of the surplus $t$ after satisfying the required rates.

$$
p_i=q_i\alpha_i+t s_i,\qquad \mathbf{1}^T p=P.
$$

With the current directions, $M_{ij}=|R_{ji}|^2/d_i^2$ for $i\ne j$, $M_{ii}=0$ and $e_i=\|V_{:i}\|^2/d_i^2$. At fixed filters the input requirement is $Mp+e$. Solve two right-hand sides using the same matrix

$$
C=I-\operatorname{diag}(q)M,\qquad
Ca=q\odot e,\quad Cb=s,\quad
t=\frac{P-\mathbf{1}^Ta}{\mathbf{1}^Tb},\quad p=a+tb .
$$

Recompute the receivers and repeat to residual tolerance. A failed warm receiver is replaced by a zero-forcing upper-power initialization. A negative surplus calls for a minimum-power refinement before any feasibility decision. Phase trials with no positive surplus are rejected. [The initialization screen](checks.json) also probes harder thresholds.

At $r=1.5$, the original phases exceed the power allowance in six of the 1,000 channels. For any start requiring at least $100-10^{-6}$ W, we first minimize the total power needed to attain all targets. Set $t=0$ and iterate the minimum-power filter equations to convergence. The derivative of **minus** this power uses the same phase Jacobian with coefficient $c_i q_i/d_i^2$, where $C^T c=\mathbf{1}$. Move by at most 0.25 radians per component, halving the trial until it passes a sufficient-decrease test on required power. Stop as soon as there is positive headroom with the stated margin. This initialization costs additional filter solves, reported separately. It avoids dropping difficult channels or weakening their targets. If it fails, the program stops without publishing a conditional mean. Infeasibility at one phase does not establish infeasibility at all phases.

To obtain derivatives, write $f_i=p_id_i$, $J_{ij}=\delta_{ij}d_i-p_i|R_{ij}|^2$, and let $w_i$ be zero on protected links and $1/((1-f_i)\ln2)$ on hotspot links. The envelope derivative of $\alpha$ with respect to $p$ is $M$. Solve

$$
C^T v=J^T w,\qquad C^T c=\mathbf{1},\qquad
\lambda=v-c\frac{s^T v}{s^T c}.
$$

The share gradient is $t\lambda$ on the last six entries. The coefficient of a channel-induced change in $d_i$ at fixed prices is $p_iw_i-\lambda_i q_i/d_i^2$. This replaces the coefficients in the unconstrained phase derivative. The [joint solver](../joint.py) uses safeguarded inverse-BFGS steps and a direct simplex test to reconsider coordinates with zero share.

## Reproduce and verify

From this directory run `python -B deliver.py --target 1 --draws 1000 --output new-run`. A shorter run takes the same initial channel IDs. `python -B service_rates.py` tests zero-floor equivalence, central differences, the admission screen, the complete cold reconstruction at each saved phase and share, and the plotted table. The [MATLAB test](check_minimum.m) reconstructs the complex channels, recovers each downlink beam matrix from prices and checks all user rates, total power and surplus shares. Add the parent directory to the MATLAB path. Its role here is a physical check of the returned designs.

The [separate second-order check](../refinement/README.md) revisits all missed stopping tests without changing this comparison.

