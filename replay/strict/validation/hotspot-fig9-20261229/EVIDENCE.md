# Figure 9 evidence format

## Scope of the earlier checkpoints

The earlier Python run studied seven subsurface sizes at 4,000-element intervals from 4,000 to 28,000. It used six hotspot users, ten protected users, 16 feeds and streams, 100 W, 25 subsurfaces, satellite and ground Rician factors of 12 and 0 dB, and a 3 dB SINR floor. Its model fixes the center positions for the 28,000-element geometry. Each of the two RIS link amplitudes scales by the square root of the area ratio. The cascaded field therefore scales by the area ratio. The reconstructed geometry is documented in [scenario_geometry.py](scenario_geometry.py).

| Elements per subsurface | Saved / required | Returned | Earlier failures | Accepted solver records | Inaccurate status | AO phase updates |
|---:|---:|---:|---:|---:|---:|---:|
| 4,000 | 1,000 / 1,000 | 996 | 4 | 135,848 | 105,510 | 38,292 |
| 8,000 | 279 / 1,000 | 279 | 0 | 34,698 | 25,035 | 9,413 |
| 12,000 through 28,000 | Unverified / 5,000 | — | — | — | — | — |

The first two counts refer to contiguous zero-based indices. The final five sizes have no terminal record in this checkpoint set. The original launch record alone gives no count for those settings. Neither earlier sample set supports a mean over all required and valid draws.

The 1,275 returned samples account for 7,650 stored outcomes across the four solved schemes and the two AO budget endpoints. The check uses all 16 recorded SINRs, total power and the sum of the six hotspot rates. It also compares the first signed relative stop with the recorded stop and tests residuals. The stored RGD criterion history and final gradient norm cannot reconstruct every gradient. Original precoder matrices are unavailable for most earlier outcomes. The checks on those rows operate on observables and recorded diagnostics.

The 170,546 solver records count one accepted active or phase subproblem each, without adding budget prefixes again. The solver marked 130,545 as `optimal_inaccurate`. These warnings remain even when the independent threshold checks on recorded quantities succeed. The maximum observed primal and bound residuals were about 3.39 × 10⁻⁶ and 9.53 × 10⁻⁶, both below the 10⁻⁵ threshold. Successful returned samples include 47,705 AO phase solves with 1,000 Gaussian draws each. The stored counts and bounds do not contain the complete randomization arrays.

## Read an earlier row

Each page in `data-ELEMENTS-FIRST.json` contains at most 40 indices. The compact record uses these orders.

| Field | Entries |
|---|---|
| `observations` | AO, two-stage, no RIS, random RIS, AO at 20, AO at 100 |
| One observation | Total power in watts, HU sum rate, six linear HU SINRs, ten linear protected SINRs |
| `flags` | Physical constraints, convergence, primal gate, QT/SDR bound gate, complete valid sample |
| `stops` | The four independently solved schemes, in the same order |
| One stop | Number of AO or QT updates, final signed relative gain, minimum earlier relative gain (the threshold when no earlier gain exists), smallest absolute-scale increment, RGD gradient norm and iteration count (zeros if inapplicable) |
| `checks` | One entry per observation |
| One numerical check | Largest primal relative violation, largest recorded QT/SDR bound violation, accepted solver calls with an inaccurate status, accepted solver calls |

Failed rows retain their index, block, partial history length, failure step and fixture digest. No surrogate values enter those rows. [extract.py](extract.py) shows how each raw checkpoint was checked before reducing it. The private checkpoints and native environment stay outside the repository.

## Four phase failures

Indices 356, 398, 403 and 824 stopped in phase updates 18, 53, 22 and 21. The saved inputs include the original direct and cascaded channels, active precoder, receiver, incident phase and 1,000 complex normal columns. Starting from the preceding generator states reproduces the supplied direct and cascaded fields and every normal column exactly in the recorded environment. The generator cursor after all 200 possible draw blocks also matches. A separate physical calculation checks the beamformer, protected SINRs and receiver before changing the phase. The shared cursor for the 279 overlapping indices agrees at both aperture sizes. Equal generator positions by themselves imply no equality of channel gains.

[The new solver](lifted.py) works on the original complex, positive-semidefinite, unit-diagonal matrix V of order 26. A normalized factor search proposes feasible matrices. The certificate is a bound on the **full SDP**, including matrices of higher rank. Let D be the derivative of its concave sum of logarithms at V. If the diagonal matrix formed by y minus D is positive semidefinite, then every feasible matrix T satisfies

```text
F(T) ≤ F(V) + trace(D (T − V))
     ≤ F(V) + sum(y) − trace(D V).
```

The solver shifts the diagonal by the Frobenius residual of a positive-semidefinite approximation and a floating-point margin. [check_lift.py](check_lift.py) builds the beam sums in a second way, checks the slack eigenvalues and verifies this upper bound numerically. This is a double-precision certificate. The tolerance for the gap is 10⁻⁷. All four observed gaps are below 6.4 × 10⁻¹⁰. Every selected phase was chosen after evaluating the incumbent and all 1,000 draws with the Hermitian principal square root. When the lifted solution has numerical rank one, nearly identical randomized phases can exchange order across linear algebra libraries. The replay checks feasible phases and the achieved value.

Solving these four SDPs addresses one failed subproblem in each interrupted sample. Any completed continuation must also retain the valid prefix, take the remaining AO steps, check both budget endpoints and solve the other three methods. Its evidence is recorded separately.
