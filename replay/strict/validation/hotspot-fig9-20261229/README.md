# Hotspot satellites · Figure 9 initial checkpoints and continuations

**Numerical scope.** The [lifted solver](lifted.py) includes the additive one in the constant of each log argument. Its cone bounds apply to that relaxation. When testing rounded phases, comparing the resulting argument with one can discard a weak positive increment that passes a comparison made before adding one. The recovered source makes the latter comparison. See the [source-order check](../../../origins/hotspot/qrcontrast/README.md) and the [affine control](../../../origins/hotspot/rounding/README.md) for separate experiments on the six-stream 100 W case. The records here retain their original settings.

[图 9](aperture/README.md) 七档各 1,000 个样本，Python 和 MATLAB 分别有 6,973、6,967 组满足全部停止条件。 本页保留换机前的记录和四处修复。完整结果见[七档对照表](aperture/README.md)。

[Original checkpoints and method](EVIDENCE.md) · [4,000 elements](results-4000.json) · [8,000 elements](results-8000.json) · [Inputs for the four interrupted phase steps](recovery.json)

**图 9 与统计 CSI 图 10 使用不同的场景。** 图 9 按瞬时信道、六名热点用户、十名受保护用户和卫星 Rician 因子 12 dB 核算。七档各需 1,000 个样本。原有 Python 记录覆盖首档 1,000 条、第二档 279 条。首档的四处失败和修复证据分开存放。其余五档在这套检查点中没有可确认的终态。

## Bounds on all seven settings

[Channel-by-channel upper bounds](../hotspot-instantaneous-20261229/BOUNDS.md) now cover the seven aperture sizes with 1,000 realized channels each. On this reconstruction, all 35 source means exceed the relevant bound even after accounting for the graphical reading interval. The minimum margin is 5.143 bit/s/Hz. The no-RIS term is common to the seven sizes, the random phase is fixed on each realization, and the joint upper bound permits all possible unit-modulus phases. These inequalities give separate information about the model and leave the optimization counts above unchanged.

## Offline checks

Use the [replay dependencies](../../../README.md) and run here from Python 3.12.

```sh
python -B instant.py
python -B test_instant.py
python -B recover_one.py 356 --solve
```

The last command regenerates the input and all 1,000 Gaussian candidates and solves a full lifted subproblem. Replace 356 with 398, 403 or 824 for the other original failures. Omitting `--solve` checks the supplied certificate without optimization. No evidence file is overwritten.

For the MATLAB check, choose an unused output filename. From the same folder run

```sh
python -B export_matlab.py comparison.mat
```

and in MATLAB run

```matlab
results = check_instantaneous('comparison.mat')
```

This re-evaluates all available original sum rates and protected-user tests, four primal and dual matrix pairs and the Gaussian selections. The MATLAB calculation uses the same physical inputs as Python. It provides an independent numerical check of the recorded states. It does not establish an independently optimized native Monte Carlo curve.

## Reading the files

The [model](setup.json) lists the scenario parameters and disclosed numerical choices. [Evidence notes](EVIDENCE.md) explain the compact row layout, earlier stopping tests, solver warnings and the gap bound. The original instantaneous solver sources are in [the full package](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/3c90ac18549e82651c3ee5ac411a60a0ae71056c/strict/hotspot-satcom). The chapter model and its reconstructed coordinates remain separate from the [journal Figure 10 exercise](../hotspot-fig10-grid-20261229/README.md).
## Numerical agreement

The [MATLAB receipt](matlab-replay.json) gives a maximum absolute difference of 3.56 × 10⁻¹⁵ bit/s/Hz or less in the 7,650 rate sums. Its maximum physical difference for the four phase endpoints is below 2.85 × 10⁻¹⁴. The largest independently checked dual gap is below 6.4 × 10⁻¹⁰. MATLAB exited successfully. The headless process also logged a Java editor-service warning while shutting down. The solver warnings in [the evidence notes](EVIDENCE.md) have a separate numerical origin.
## First setting after continuation

**4,000 单元这一档已补齐 Python 的 1,000 个样本。** 早先 996 个有效样本不变，另四例从各自的中断处接续。下表保留每个输入的一票，且区分按 20 步、100 步读出的结果和收敛终点。398、403 两个样本的第 20 步保留了和速率及约束残差，未保留逐用户向量。没有用补算结果覆盖旧失败记录。

| Scheme | HU sum rate (bit/s/Hz) | Sample standard error |
|---|---:|---:|
| No RIS | 4.850184 | 0.015617 |
| Random RIS | 5.095052 | 0.018001 |
| AO, budget 20 | 6.137597 | 0.021058 |
| Two-stage | 6.450791 | 0.007926 |
| AO, budget 100 | 6.796665 | 0.015268 |
| AO, stopping test | 6.796713 | 0.015269 |

[Full precision](completed.json) · [Recompute the means](completed.py) · [Continue a stored run](solve_tail.py)

The [continuation](continuation.py) retained every previous successful active and phase step. It used the saved active update at the interrupted step, its original 1,000 Gaussian draws, then the remaining original draw sequence. All four AO paths reach their first signed relative stop. A budget endpoint uses that earlier stop if reached before its budget. No traces are padded. The three other methods were missing from each failed sample. They were run on the same channels and checked against the original initialization rate. The no-RIS method uses its own initializer.

| Index | Recovered AO steps, inclusive | AO at stop | Two-stage | No RIS | Random RIS |
|---:|---:|---:|---:|---:|---:|
| 356 | 18–20 | 7.400798 | 6.320203 | 4.656939 | 5.851305 |
| 398 | 53–57 | 6.885766 | 6.177365 | 5.448474 | 5.328227 |
| 403 | 22–41 | 7.488320 | 6.984394 | 5.301706 | 5.316702 |
| 824 | 21–42 | 6.858240 | 6.476406 | 4.731012 | 5.185021 |

Across 50 added phase solves the largest numerical upper gap was 2.76 × 10⁻⁹ or less. In sample 824 the first search for a certifiable matrix stalled at step 28. A [second search](polish.py) used damped Newton steps on phase angles with domain checks. It still had to meet the same bound on the full semidefinite cone. The [failed search](rejected-824.json) is recorded separately. Active and baseline optimization returned another 158 inaccurate-status warnings. They are included in the counts.

The 20-step values for samples 398 and 403 come from the original retained AO histories. In both cases the accepted active solver recorded zero for the maximum of zero, the relative power excess and the largest protected-user SINR shortfall. The passive step changes only the hotspot channels. Its beamformer and protected-user channels remain fixed. These records bound power and protected SINR at step 20. They cannot reconstruct the 16 individual SINRs or original beamformer at that step. Sample 824 stores step 20 as the input of step 21. Sample 356 reaches its first stop on step 20.

To repeat just the interrupted phase and its follow-up calculations, run the following here in a full repository checkout. The numerical replay above needs only the ordinary replay dependencies. The optional fresh optimization uses CVXPY and the original package.

```sh
python -m pip install cvxpy==1.9.3 clarabel==0.11.1 scs==3.3.1
python -B recover_one.py 356 --solve
python -B solve_tail.py 356 --solve
```

The second command solves the failed SDP again. The third starts from its stored certified state, then runs the missing AO updates and the three comparators. It keeps output in memory. Fresh solvers can differ in rounding. A changed initialization or a missing certificate is reported as an error. These continuations complete the first Python aperture setting. The [full sweep](aperture/README.md) preserves this history and adds the remaining settings together with independent MATLAB solves. Chart discrepancies remain.
