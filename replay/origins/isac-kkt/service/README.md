# An orientation comparison at the same sensing requirements

[Joint model](../README.md) · [Final choices](margin.csv) · [Paired statistics](margin.json) · [Full states](margin/) · [Original two-start experiment](service.csv) · [Solver](constrained.py)

![Paired rates under the same profile and power requirements, after feasible starts and selective continuation](margin.svg)

At 30 dBm, b = 2, the locked solution averages **4.986 bit/s/Hz**. Joint rotation averages **9.048** with the same sensing requirements on every paired draw. This comparison is conditional on the chosen locked references. An error threshold close to one or a small reference power can make the requirement weak.

## Question

A low normalized pattern error can coexist with weak illumination. Here the communication objective is the physical sum rate, subject to three sensing constraints. This comparison uses the same 100 channels, four transmit antennas, two users, 36 reflecting elements, 30 dBm and directional exponent 2. For each channel, take the local second-order solution of the **fixed orientation** problem at weight 10 (setting 46). This reference defines the largest admissible normalized pattern error $E_0$ and the two minimum powers $p_{1,0},p_{2,0}$ at the two marked angular samples. The reference is available to all four designs.

$$
\max R\quad\text{subject to}\quad E\le E_0,\quad p_1\ge p_{1,0},\quad p_2\ge p_{2,0}.
$$

The powers are raw illumination values before any fitting of pattern amplitude. Each reference has its own thresholds. A reference that illuminates one direction weakly sets a weak floor there. This experiment does not certify continuous coverage over the two target windows.

## Matched search budget

![First experiment with exactly two starts per mode](service.svg)

[Two starts](service.csv) · [Initial statistics](service.json) · [Physical states](results/)

- **Fixed** keeps both orientations locked. The complex precoder and surface phases can still change.
- **BS** enables the base-station orientation. **RIS** enables the reflecting-surface orientation. **Both** enables each. For an enabled side each Euler component lies in $[-\pi/2,\pi/2]$.
- Every setting gets two SLSQP starts per channel and at most 240 iterations per start. The first repeats the exact feasible reference. The second perturbs the normalized beam and phases with a seed fixed by channel, then samples the allowed angle box. No solution from a competing rotation policy is imported.
- The objective and all constraint derivatives use real beam coordinates, physical phase increments and free Euler angles. The beam has unit norm at 1 W. The phase magnitude is enforced by construction. Final candidates are renormalized, clipped and checked through the independent physical evaluation. A feasible intermediate can survive an unsuccessful exit. The original reference remains available in every setting.
- The comparison accepts at most $10^{-8}$ scaled deterioration in each sensing constraint. Error uses the larger of 0.1 and $E_0$ as its scale. Power uses the larger of 1 and its own reference. The solver also requires total overlap above $10^{-14}$.

The plotted horizontal value is the result of **re-optimizing the locked design under these same constraints**. It can exceed the rate used to set the constraints. `gain` is the rate difference from this re-optimized locked result, paired by channel. Positive and negative counts use $10^{-6}$ bit/s/Hz as the tie threshold. Each displayed standard error uses the sample standard deviation of the 100 differences divided by ten.

## Numerical audit

`chosen` is −1 for the original reference and 0 or 1 for the two searches. The table retains the SLSQP status, iteration and evaluation counts for both starts. Among numerical ties in rate the search prefers lower residuals. The diagnostic projects onto the beam tangent plane and uses nonnegative least squares for the active sensing and angle constraints. It checks complementarity, feasibility and the stationarity defect. The threshold is $10^{-4}$ in the reported first-order units. A feasible point can miss this threshold. Such points are retained, with the miss visible in the table.

From this folder run `python -B constrained.py new-results --start 1 --stop 100` to repeat all paired searches from the saved complex references. Both endpoints of this seed interval are inclusive. `--reference PATH` uses a regenerated folder containing `angular-046.mat`. Run `python -B service_report.py` to recompute all 400 designs, compare the selected rates with the two starts and verify the chart. MATLAB `check_service` reconstructs the fields and all three requirements independently from the common channel inputs, reference and saved beams.

## Feasible starts and additional solver effort

The initial joint search loses to the locked result on one channel and can return a lower rate than a single-axis option on 22. The larger angular boxes contain those smaller models. To separate a search failure from a loss due to hardware, [carry the locked solution](nested.py) into both single-device searches and carry both of those into the joint search. Normalize the beam before scoring and project its derivative onto the unit sphere. Continue each unresolved input up to 450 steps. Select the best feasible rate to within $10^{-8}$ and use optimality residuals to break ties. This gives [the second experiment](nested.csv). It can spend more work on the larger models. The two-start experiment above remains the equal-budget control.

The reference NMSE ranges from 0.006016 to 0.999999566. For $s$ the 66 sampled powers, $d$ the desired profile and $s_0$ the reference, fitting the amplitude analytically gives

$$
E(s)=1-\frac{(d^Ts)^2}{\|d\|^2\|s\|^2}.
$$

Both marked powers are positive. For $c=d^Ts_0/\|s_0\|$, the original upper limit $E(s)\le E(s_0)$ is equivalent to $d^Ts-c\|s\|\ge0$. Near unit error, subtracting the two NMSEs loses precision. [The final search](finish.py) uses this norm constraint and the derivative $d-cs/\|s\|$. It preserves both power floors and rechecks feasibility with the original physical measures. Only unresolved cases and newly feasible submodels receive more work, with up to four rescaled starts of at most 720 steps each. Seven starts ran in total in this last step.

| Accepted design | Mean rate | Change from locked, paired SE | Higher / tied / lower | Regular / adjacent tests passed |
|---|---:|---:|---:|---:|
| Locked | 4.98587 | 0 | 0 / 100 / 0 | 100 / 100 |
| BS | 7.45356 | +2.46768 ± 0.21594 | 98 / 2 / 0 | 96 / 100 |
| RIS | 5.77244 | +0.78657 ± 0.11226 | 63 / 37 / 0 | 100 / 100 |
| Both | 9.04793 | +4.06205 ± 0.27252 | 99 / 1 / 0 | 97 / 100 |

The joint gain over the re-solved locked baseline goes from +3.27846 to +4.04030 to +4.06205 bit/s/Hz. This last number reports the best feasible candidate pool with the stated tie rule. Its nonnegative improvement over embedded designs follows from the selection rule. It does not establish global optimality or universal superiority.

**Near visibility boundaries.** The b = 2 voltage law contains $\max(0,z)$ with direction cosine $z$. At a grazing path one ordinary gradient is an incomplete local diagnostic. [The sector test](sides.py) takes $|z|\le10^{-7}$ as a possible contact. It partitions the two angular tangent coordinates at each device by the ray normals, applies each attainable set of one-sided derivatives, includes the corresponding half-space constraints and uses the largest residual. Beam, power and error constraints remain active in every sector. After the last pass, 393 of 400 states meet the ordinary test and 400 meet this adjacent-sector diagnostic. The largest adjacent residual is below $7.82\times10^{-5}$. The seven ordinary misses (BS channels 17, 59, 71, 95 and joint channels 16, 32, 86) have grazing magnitudes below $10^{-10}$. The sector check describes the limiting kink to numerical tolerance. The ordinary residuals at the stored floating-point states remain in the table.

Independent [MATLAB checks](margin-check.json) of all 400 final states differ by less than $4.7\times10^{-11}$ for the rates, NMSE and powers. The worst scaled sensing shortfall is below $2.4\times10^{-9}$. The illumination constraints apply at two points. A [separate solid-angle experiment](../sector/README.md) tests two nonzero neighborhoods.

### Verify and rerun

From this directory run `python -B service_report.py`, `python -B nested.py` and `python -B finish.py`. In MATLAB run `check_service(0)`, `check_service(1)` and `check_service(2)`. To run all three stages in new folders, keeping the common physical reference fixed, use

~~~sh
python -B constrained.py trial-initial --start 1 --stop 100
python -B nested.py --input trial-initial --solve trial-nested
python -B finish.py --initial trial-initial --nested trial-nested --solve trial-final
~~~

Add `--reference DIR` to the first command to use regenerated locked beams. The final folder contains per-channel states, the table, statistics and a new scatter plot. Solvers can terminate on different local branches. Compare feasibility and paired scores as well as return codes.

