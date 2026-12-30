# Figures 17 and 18 · Location errors

[User locations](users.json) · [Antenna locations](stress.json) · [Paper coordinates](vectors.json) · [Nominal designs](../README.md)

**两幅图分别检验用户定位和天线执行误差。** 图 17 在设计时使用有误差的用户坐标，再回到真实信道算速率。图 18 先用真实用户位置设计阵列，再把执行误差加到每根天线上。图 18 的曲线保留实际偏移后违反间距或移动边界的样本。下方另列违反数量。

The simulations cover both arrays (4 antennas serving 3 users and 6 serving 5), MRT and ZF, at 20 dB Rician factor, 1 W and a 4 × N wavelength region. Each ordinate averages 100 geometries, each evaluated on 1,000 channel draws. There are 204 ordinates in each language per figure. Both include the same 200 zero-error geometries from Figures 7 and 8. The zero point does not trigger another optimization.

The 51 amplitudes include all 11 previously configured settings. Each component of the error is independently uniform on the signed interval from −a to +a. The pseudorandom state is restored across amplitudes, so each direction is kept and rescaled. This is a reconstruction choice. Python and MATLAB also use common geometry and fading inputs. Standard errors use the 100 geometry means. Paired standard errors refer to the change from the matching zero point.

## Comparison with the paper

The largest discrepancies occur at zero error on six of the eight curves. The starting rate, as well as the sensitivity to error, needs to be reconciled. The table gives reconstructed means at both endpoints and the largest signed difference from the paper in bit/s/Hz. The two languages give the same values at the displayed precision.

| Figure | N | Receiver | Rate at zero error | Rate at 1 m or 0.05 λ | Largest signed gap by magnitude | Error level at that gap |
|---|---:|---|---:|---:|---:|---:|
| 17 | 4 | MRT | 15.124601 | 14.953409 | +8.092535 | 1 m |
| 17 | 4 | ZF | 20.938851 | 20.955601 | −2.165742 | 0 m |
| 17 | 6 | MRT | 14.842130 | 14.620700 | −7.337722 | 0 m |
| 17 | 6 | ZF | 28.871340 | 29.020461 | −6.362735 | 0 m |
| 18 | 4 | MRT | 15.124601 | 12.889915 | +7.934270 | 0.021 λ |
| 18 | 4 | ZF | 20.938851 | 20.883590 | −2.165642 | 0 λ |
| 18 | 6 | MRT | 14.842130 | 12.949336 | −7.337671 | 0 λ |
| 18 | 6 | ZF | 28.871340 | 28.794189 | −6.362677 | 0 λ |

The endpoint changes for Figure 17 are all smaller than twice their paired standard errors. The MRT changes for Figure 18 exceed ten such errors on both arrays. The check uses paired geometries and makes no assumption of independence between the 51 levels. Neither figure passes the paper comparison.

## Figure 17

![Design with uncertain user locations](users.svg)

For each of 50 positive error amplitudes from 0.02 to 1 m, [estimate.py](estimate.py) perturbs all three Cartesian user coordinates, then recomputes distance, gain and angles. The channel samples used for scoring stay at the **true** locations. No expanded observation at another amplitude enters the design.

[Python](block_moves.py) and [MATLAB](user_arrays.m) update antennas in order, starting with the same centered array. Each uses up to 10,000 sweeps. The first relative increase below 5 × 10⁻⁵ ends a design. Each preceding increase must meet or exceed that threshold. Checks cover each coordinate’s primal feasibility, the concave lower bound, the accepted improvement and a supporting-plane upper bound over the entire feasible polygon. The [independent review](../coordinates.py) reconstructs intermediate states from consecutive sweeps.

When two faces bind, the optional shortcut decomposes the gradient at their intersection into two nonnegative multiples of the normals plus a residual. It charges both weighted slacks and maximizes the residual over the containing box. If this fails the original tolerances, the scalar solver handles the coordinate. Some earlier cells used that scalar fallback immediately. Both paths have the same acceptance tests.

* [Four controls](scalar-comparison.json) compare complete scalar and batched trajectories at the first geometry, 0.5 m. The largest coordinate difference is below 3.28 × 10⁻¹⁴ wavelengths.
* [Vertex controls](vertex-control.json) compare both paths at six antennas, geometry 2 (zero-based), all 50 positive levels and both modes. The first stopping sweeps agree and the final locations differ by at most 8.24 × 10⁻¹⁴ wavelengths. The five maxima per mode are terminal location difference, objective difference, gap divided by tolerance, and scalar calls per trajectory with and without the shortcut. The two counts sum the calls separately.

The compact records start with `50*g + level - 1`. Four entries in [FIELDS](users.py) order follow, for Python MRT, Python ZF, MATLAB MRT and MATLAB ZF. Each contains terminal locations and a SHA-256 digest of the ordered path of little-endian doubles. The last two numbers bound the largest paired sample differences for MRT and ZF. Checks across platforms use numerical tolerances.

### A paired discrepancy at 0.10 m

With six antennas, geometry 41 and MRT, 28 draws differ by more than 10⁻⁶ bit/s/Hz. The largest discrepancy is 1.636483 × 10⁻⁶ on draw 457. All indices start at zero. The two terminal locations differ by up to 1.140029 × 10⁻⁷ wavelengths and their means differ by 2.51 × 10⁻⁸ bit/s/Hz. The two archived paths and both fresh runs stop after 356 sweeps. The [original scalar and single-case checks](user-gaps.json) also compare three rate evaluators at each of the four terminals. Their maximum disagreement at a common location is below 6.04 × 10⁻¹⁴ bit/s/Hz. The check isolates the effect of evaluating two nearby designs. It does not identify a single arithmetic operation as the cause.

Run `python -B user_gap.py` with the original source directory present to repeat the controls. [The discrepancy table](user-gaps.json) keeps the indices, all four terminal arrays and both pairwise distance matrices.

## Figure 18

![Mechanical position error](stress.svg)

After optimizing the nominal array, [displacement.py](displacement.py) applies the same independent x and y offsets to the paired designs. The amplitude rises from 0 to 0.05 wavelengths in steps of 0.001. All 1,000 channel samples use those actual positions. Digital beams use the disturbed channel. Clipping or reoptimizing the positions would change the experiment.

A realized array fails the geometry check if the nearest separation falls more than 10⁻⁶ wavelengths below 0.5 or an antenna exceeds a box face by more than 10⁻⁶ wavelengths. The bottom panels count a geometry once if either condition holds. Separate counts and the most adverse margins are available in [stress.json](stress.json). The nominal positions pass the original constraints. The rate averages include the full population.

The Python and MATLAB checks each flag **10,990 of 20,400** realized arrays. By array and receiver these counts are 2,310 (4, MRT), 2,241 (4, ZF), 3,192 (6, MRT) and 3,247 (6, ZF). The counts include all amplitudes, with the zero-error entries counted once.

The six-antenna MRT pair at geometry 41 already differs at zero amplitude. Its nominal positions differ by up to 4.373781 × 10⁻⁷ wavelengths. Applying the same offset preserves that difference. Over all 51 levels, 36,964 of its 51,000 paired rates differ by more than 10⁻⁶ bit/s/Hz. Of these, 647 occur at zero error. The largest gap is 9.851927 × 10⁻⁶ at 0.024 wavelengths on draw 762. The [scalar replay](motion-gaps.json) reproduces the Python nominal array after 374 sweeps. The three evaluators at the same locations agree within 8.89 × 10⁻¹⁴ on this control. Run [motion_gap.py](motion_gap.py) to rebuild it.

## Recompute

Use Python 3.12 in this directory. The tests check both arrays and rebuild all ordinate statistics offline.

```sh
python -B test_users.py
python -B test_stress.py
python -B users.py
python -B stress.py
```

The optional `--all-draws` switch on either script regenerates instantaneous rates for every stored terminal. `users.py --redesign` solves all positive levels for the first geometry on each array. Adding `--all-draws` repeats that optimization for every geometry. [direct_check.py](direct_check.py) calls the original scalar optimizer for the four controls. The MATLAB kernels [user_arrays.m](user_arrays.m), [user_receiver.m](user_receiver.m) and [displacement_samples.m](displacement_samples.m) take the same numerical inputs.

To run one complete native example from this folder, target an unused file outside the repository.

```sh
python -B position_case.py 6 0 /path/to/case.json
```

```matlab
result = position_example('/path/to/case.json')
```

The returned errors distinguish replay at the stored MATLAB positions from a fresh design. Identical positions across all machines are not assumed. The example checks all 51 antenna offsets and both nominal designs, plus both modes at the 50 positive user-error levels.


Both native examples were run at geometry 0. The maximum fresh location error was below 1.93 × 10⁻¹³ wavelengths and all fresh rate errors were below 3.91 × 10⁻¹⁴ bit/s/Hz.
