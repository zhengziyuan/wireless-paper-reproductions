# Rotatable-array ISAC

[图 2–17 的原曲线、效用恒等式和感知界](curves/README.md)　按预印本 v2 的 186 组坐标核算，功率、阵元和用户数三类扫描的 120 组全部符合效用公式。旋转范围扫描中有 16 组超出读图余量。关闭整条反射路径时，固定基站的 21 项无 RIS 读数中有 18 项低于重建网格的 NMSE 下界。该结论依赖两个扇区的位置和感知路径的处理方式。

[Four fixed geometries and designs](endpoints.json) · [Gradient and line-search diagnostics](diagnostics.json) · [MATLAB check](matlab-check.json) · [Earlier 60 inputs](earlier/summary.json)

**复核结论**　图 3、5、7 对应的 b = 2 功率扫描中，新复核了 014、045、145、159 的 27 个可用终态。014 和 045 的 95 次线搜索试探全部用 80 位和 100 位十进制精度复算。045 原来的 80 次拒绝中有 69 次满足原 Armijo 判据，但沿原剩余预算继续的历史记录仍未收敛。先前的 60 个输入另列，共 285 个返回状态和 75 个缺失状态。数据集有交集，不可相加成新样本数。

**[Blocked paths and equivalent settings](gates/README.md).** An initially blocked two-path bridge keeps the phases and free RIS angles stationary when the BS is fixed. The earlier direct solutions therefore also determine 2,254 reflecting-surface slots across the power, aperture and user sweeps. The same reasoning applies to repeated settings in the rotation and weight scans.

The [Figure 17 weight sweep](weights/README.md) covers all 3,700 direct-link solutions in each language. Both solvers meet every stopping rule on 3,645 runs. The blocked paths extend this evidence to 7,844 of 22,200 scheme and channel combinations. The four original traces all include a reflecting surface.

## Three questions with different answers

1. **Can the fixed physical states be checked?** Yes. [The Python implementation](fields.py) rotates path directions into each array frame. [The MATLAB check](check_isac.m) uses elemental rotations and separate user, bridge and sensing sums. Both exclude each user's desired stream before adding interference. The 27 available states were checked for power, phase modulus, angular limits, both SINRs, 66 pattern entries, rate, amplitude, NMSE and utility. The largest scaled difference across stored and recomputed fields was below 1.7 × 10⁻¹² using the scale `max(1, |stored|)`.
2. **Do the retained algorithms reach all stopping criteria?** Only 15 of these 27 designs have both outer and inner stopping flags. The data preserve a further three slots without a state. A numerical replay can succeed on a nonconverged state.
3. **Is this a published power curve?** No. At each of five powers the target is 100 realizations, with six methods per realization. Other ISAC sweeps use their own scenario populations. The work here addresses individual failures and a historical subset. No average over surviving runs is reported.

| Case | dBm | Sample index | Source | Returned / requested | Full stored stop |
|---|---:|---:|---|---:|---:|
| 014 | 26 | 14 | Python | 6 / 6 | 4 |
| 014 | 26 | 14 | MATLAB | 6 / 6 | 4 |
| 045 | 26 | 45 | Python, separate cold run | 5 / 6 | 1 |
| 145 | 28 | 45 | Python | 4 / 6 | 2 |
| 159 | 28 | 59 | Python | 6 / 6 | 4 |

All use four BS antennas, 36 RIS elements, two users, six streams and 66 target angles. Ordinals are 1. both arrays rotate, 2. BS rotates, RIS fixed, 3. BS fixed, RIS rotates, 4. both fixed, 5. BS rotates without RIS, 6. BS fixed without RIS. Each lane of 014 retains failed stops for 3 and 5. The Python fixed-BS no-RIS state is an earlier verified baseline. It has no RIS update or free angle and was checked against the same effective controls. The current self-contained MATLAB replay evaluates the stored states from both languages.

## Case 014

**Before the QCQP.** The original second W update at ρ = 10 failed the positive-definiteness guard. Its error message mentions a possible zero-ρ singularity, which does not describe this input. The actual positive shift of 3.40546 × 10⁻⁹ disappears on all four binary64 diagonal additions. The Hermitian matrix reconstructed from the stored lower triangle has minimum eigenvalue −1.39477 × 10⁻⁷. The unrounded expression is a rank-one positive semidefinite matrix plus the positive shift. In an independent solve of that expression the unconstrained power is 0.388807 W under the 0.398107 W limit. Keeping only the structured left side and inserting the rounded dense right side gives 415.57 W **before** enforcing the constraint. The precision of both sides matters. [Inspect the saved coefficients](qcqp014.json) and [verify both solves](fixed_q.py).

**The rotation return.** At AO block 6, PGA iteration 659, the original binary64 test rejected 14 steps and accepted the last. Full-path evaluations at both precisions accept all 15 with the original gradient and Armijo constant. The projected norm, about 1.195 × 10⁻⁶, exceeds 10⁻⁶. No stop threshold was relaxed.

**Different states give different residuals.** The later saved arithmetic variant uses a 5,000-iteration safety cap and a 10⁻¹⁰ PGA relative-step tolerance. It has 12 W returns, 12 phase returns and 12 rotation returns. Both phase and angle residuals satisfy 10⁻⁶ at all their respective block returns. Recomputing amplitude at the joint final state gives a phase RMS of 3.324 × 10⁻⁴ and a rotation projected norm of 2.811 × 10⁻⁶. We make no joint stationarity claim. The W residual and complementarity are diagnostics without an author-defined absolute KKT threshold.

## Case 045

At phase call 53, iteration 371, the RCG ascent slope is positive. All 80 recorded attempts failed the original test. At step 2⁻¹¹, the recorded objective change is −2.024 × 10⁻¹¹, while the physical calculation gives +5.520 × 10⁻¹¹, above the required 1.722 × 10⁻¹⁴. The small denominator loses precision when the desired signal is subtracted from total power. The fixed retractions, including their actual binary64 radii, give 69 acceptances at both 80 and 100 decimal digits.

The separate continued phase history used the remaining 129 iterations. Its final normalized gradient was 8.946 × 10⁻⁵. The original 10⁻⁶ test still fails.

For a separate six-scheme cold run, the first scheme failed without a terminal state. [The other five](cold045.json) retain 2,005 AO decisions and 6,015 block records including 505 absent phase blocks. There are 1,499 phase caps, 27 rotation caps, and 1,465 rotation stops on small steps with final projected gradient above the original bound. The replay checks the stopping arithmetic and the count of 130,808 W subproblems. It makes no assertion about every intermediate QCQP solution.

## Earlier results at 26 dBm

The [earlier subset](earlier/summary.json) covers realizations 0–59 from an older Python sweep. It overlaps the 014 and 045 diagnostics. Across its 360 scheme slots, 285 returned designs and 75 failures are preserved. Of the failures, 66 are phase line searches, five are the positive-definite guard, and four have zero sensing overlap. No score is assigned to an undefined optimal amplitude. Only 14 realizations have all six full stopping flags.

Every retained design is reevaluated with explicit interference summation. Five stored SINR comparisons fail the archived component bound `10⁻⁷ + 10⁻¹⁰ |reference|`. These are ordinals 2, 3 and 4 of realization 14, ordinal 3 of 49, and ordinal 2 of 59. The independent direct sum meets the bound on the same inputs. The original failures remain in the data. The earlier files contain the field inputs and returned metrics plus compact MP checks, with no optimizer histories. A prefix digest identifies the metrics object. The original large files were not hashed again.

## Run locally

The normal replay uses NumPy. From this folder, run the following commands.

```sh
python -B fields.py
python -B historical.py
python -B stops.py
python -B test_isac.py
```

The optional full-path and fixed-Q reruns use mpmath 1.4.1. They replay the saved trials at both precisions without any new optimization. The saved [80-digit](isac-mp80.json) and [100-digit](isac-mp100.json) differences are checked in the normal tests.

```sh
python -m pip install mpmath==1.4.1
python -B precision.py --digits 80
python -B precision.py --digits 100
python -B fixed_q.py
```

In MATLAB, run `check_isac` here. It checks the states and trial fields and applies the thresholds to retained high-precision changes. The multiprecision recomputation itself is in Python. The first MATLAB attempt encountered an unrecognized JSON field name before evaluating the first state. A field-name lookup fixed the reader. No state or threshold changed.

The [simulation code](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/rotatable-isac) and retained source packets are pinned to one revision. The [014 block returns](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/isac014-stable-increment-firstscheme-returned-evidence-20261020-v1), [014 fixed operands](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/isac014-rho10-failed-Q-saved-MP-20261020-v1), [045 trial arrays](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/isac045-actual-line-search-20261017) and [045 cold run](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/validation/isac045-cold-six-scheme-negative-20261017) are distinct inputs. To cross-check the compact stop tables with the last packet, use `python -B stops.py --archive PATH_TO_COLD_RUN_DIRECTORY`.
