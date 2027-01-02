# Sensing Figure 4 from a numbered random start

[Executable](fresh_sector.py) · [Signal model](../ECHO_MODEL.md) · [Phase optimization and angular bounds](../peaks/METHODS.md) · [Published panel values](../peaks/targets.csv)

Begin in **`replay/origins/mis`** in the repository checkout. Use the Python packages listed in [the replay requirements](../../../requirements.txt) and one BLAS thread. For example, in PowerShell run

```powershell
$env:OPENBLAS_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
```

## Full calculation from the model and random seed

```sh
python -B regenerate/fresh_sector.py all sector-run
```

Use a new output directory. This is the entry point for the **power-protected, continuous-sector** panel. Its solver input comes from [the strict sensing implementation](https://github.com/zhengziyuan/wireless-paper-reproductions/tree/f7c3b25b3dd763ef3b45e4553a0c403cc00c218e/strict/mis-sensing) and [its corrected settings](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/f7c3b25b3dd763ef3b45e4553a0c403cc00c218e/strict/mis-sensing/settings_corrected.json) at the repository root. With a custom folder location, add `--strict PATH_TO_STRICT_MIS_SENSING`. The strict Python solver here belongs to the research source tree. The separate `replay/strict/validation` directory stores earlier results.

The command consumes no saved design, selected SINR solution, earlier chart or archive ranking. It reconstructs the specified one-based start 851. It does not repeat the earlier comparison among 6,000 starts. The starting index is an experimental choice retained from that comparison. This calculation covers one protected Figure 4 path and leaves the alternative controls in the existing gallery unchanged.

## Shorter route using the public input phases

```sh
python -B regenerate/fresh_sector.py all provided-phase-run --from-witness ../../strict/validation/mis-sensing-fig3-20261229/selections.json
```

This explicitly takes the Python SINR solution for start 851 from the [validation packet](../../../strict/validation/mis-sensing-fig3-20261229/selections.json). It verifies the circle constraints, probability simplex and relaxed and rounded SINRs. The phase optimization and angular search for Figure 4 still run in full. This route isolates sensitivity to the incoming phase pair.

For either route the optional command

```sh
python -B regenerate/fresh_sector.py compare sector-run
```

compares the completed calculation with the public archive. Substitute the directory actually used. The comparison reads the earlier states and intervals after optimization, and writes `comparison.json`. It reports wrapped phase differences, schedule changes, sweep lengths, the change in each mesh score and an interval for the final change in continuous PSLR. All changes subtract the archived value from the new value. A difference interval containing zero does not resolve an improvement.

## Inspecting intermediate results

For one stage at a time, use this sequence in place of `all`. The commands use exclusive outputs. A later stage reads its immediate predecessor and preserves the other candidates.

```sh
python -B regenerate/fresh_sector.py start staged
python -B regenerate/fresh_sector.py contrast staged
python -B regenerate/fresh_sector.py warm staged
python -B regenerate/fresh_sector.py second staged
python -B regenerate/fresh_sector.py ridge staged
python -B regenerate/fresh_sector.py refined staged
python -B regenerate/fresh_sector.py tracked staged
python -B regenerate/fresh_sector.py local staged
python -B regenerate/fresh_sector.py report staged
```

| Stage | Computation and checks |
|---|---|
| `start` | Draw 850 complete initializations before drawing the requested one. The Park–Miller stream has seed 241219071. Each start uses 225 placement weights, 400 phase draws, then 256 phase draws. An independent random jump checks the phases. Solve the corrected relaxed SINR problem with 30 outer steps and a cap of 4,000 inner iterations per step. |
| `contrast` | Starting from the resulting phases, use 14 smoothing levels, up to two cycles at each level and 70 phase iterations per cycle. Keep the best achieved hard 60 × 60 score. Lock its nine positions and use **each** desired target power at this stage as a separate lower bound. |
| `warm`, `second` | Carry out up to 900 working-set steps and 1,150 tangent steps on the nine fixed positions. Test the target power floors after restoring feasibility. |
| `ridge`, `refined` | Use 750 steps with ridge searches and 650 with interpolated field samples to locate additional competing directions. An independent angular enclosure tests each phase design. |
| `tracked` | Use a reproducible budget of 217 iterations. The older wall-limited pass recorded 216 accepted steps and one reset under a nominal cap of 600. The new iteration limit makes the stopping rule independent of elapsed time. |
| `local` | Allow 1,000 local iterations with a full angular check every 10 steps and extra checks when indicated. The active equality correction runs for up to 45 iterations when its entry tests hold. |
| `report` | Independently check both grids, the continuous region, power floors, gradients, angular witnesses and controls. Export the single physical phase pair chosen for the protected plot. |

A cap or a small predicted improvement can end a stage without a stationarity pass. The strict SINR test, the smoothed contrast gradient and the later constrained phase test refer to different objectives. `start.json` records the initialization mode, numerical versions and the local phase packet hash. For the fresh route it includes the initial variables and strict solver hashes. The generated `initial/mis-sensing-fig3-20261229/selections.json` carries only this run's SINR state, diagnostics and compact outer history. This name lets the existing contrast code read the new result through its ordinary interface.

## What is measured

One 16 × 16 layer moves over a 20 × 20 layer, leaving 25 possible offsets. A single pair of unit-modulus phase arrays serves all nine target directions. The offset index is zero-based, with row and column equal to the quotient and remainder on division by five. The polar angles are 30°, 50° and 70° from the array normal, with azimuths 0°, 45° and 90° within each group. Labeling this coordinate as an elevation from the array plane would change the field.

For target $k$, let $P_k(q)=10^{-7.388}|F_k(q)|^4$ be the two-way echo at direction $q$ using the selected offset for $k$. The declared normalization uses a 30 dBm transmitter and unit receiver noise for a single pulse repetition interval. The reference coefficient is an explicitly assumed inverse-watt value. The protected objective uses

$$
R_k = \frac{P_k(q_k)}{10^{-12}+\sup_{q\in D_k} P_k(q)},\qquad
\mathrm{SINR}_k = \frac{P_k(q_k)}{1+\sum_{i\ne k} P_k(q_i)}.
$$

The objective maximizes the weakest $R_k$. The second quantity counts all eight interferers at the current displacement and reports service under the noise model. The alternative archive coefficient in separate columns rescales both signal and interference. Protecting each desired echo does not enforce a SINR floor.

The scan spans azimuth 0°–90° and polar angle 30°–70°. Competing directions fall outside the rectangular ±22.5° by ±10° guard. The discrete scans also include the eight other targets. The two uniform grids of side 60 and 121 are generally non-nested. The continuous bound includes guard-edge limits. It uses independent angular subdivision at a width of 0.001 dB for the earlier stages and 0.0000025 dB for the final stages. [A tighter check](../peaks/tight_sector.py) examines the equality-polished design when one is available. Bounds are numerical enclosures for **fixed phases and offsets**. They do not bound all possible designs.

The selector first finds the highest continuous lower endpoint. If any candidates within $10^{-8}$ dB of it pass the log-ratio checks, the smallest gradient residual among those passing designs wins. Selection does not substitute a different phase pair or offset for any individual target. These stages add substantial search effort over the 60 × 60 calculation.

| Output under the destination | Meaning |
|---|---|
| `contrast/path-sinr-851-70-2.json` | The finite-grid candidate, optimization trace, locked schedule and power thresholds. |
| `peaks/floor851-*.json`, `checks/` | Retained phase arrays and stage checks, including unsuccessful exits. |
| `peaks/enclosures.json`, `peaks/controls.json`, `peaks/targets.csv` | Continuous bounds, control comparison, per-target powers, SINR and floor slack. The same [panel reader](../main_echo_figures.py) loads the selected physical design. |
| `sector.json` | Selected ID, stage diagnostics, weakest SINR and continuous PSLR interval. |
| `charts/echo-04.svg`, `charts/echo-04.csv` | Two-way echo relative to the desired signal, 60 × 60 peak labels and the sector bounds. |
| `charts/echo-04-gain.svg`, `charts/echo-04-gain.csv` | Full-hemisphere one-way power maps normalized by each sampled maximum. Separate columns report regularized and unregularized PSLR. A sampled gain maximum is a separate measurement from the bounded continuous competitor. |


## Verified full-start run

[Machine-readable checks](scope.json) cover the fresh route and the comparison performed **after** selection. Six manually started, independently verified jobs ran the same public functions. They completed without a wall-clock cutoff in about 1,004 seconds of exclusive wall time, excluding queueing. The calculation used NumPy 2.3.5 and SciPy 1.18.1. The earlier validation manifest records NumPy 2.5.3 and a different hash for the strict runner. The solver files and corrected settings in this run are identified by SHA-256 in the check record. File hashes may depend on line endings. There is no requirement for identical floating-point branches across machines.

On the strict solve, the minimum achieved relaxed SINR was 64.977227852 in linear units. The solver recorded 3,317 inner history entries over 30 outer updates, with 0 inner cap exits. The projected residual was 8.774e-7 against 1.259e-6. The fixed index does not imply the best attainable score over initializations.

The initial contrast solve used 28 subproblems. All 28 exhausted 70 iterations and the gradient norm for the retained smooth model was 504.7837. Its hard-grid result was 28.9209326 dB at 60 × 60 and 27.0707899 dB at 121 × 121. The continuous sector gave [23.9497443, 23.9504067] dB. This gap between point sampling and continuous scanning motivates searching directly for competing directions.

| Stage and exit | Completed | Weakest continuous PSLR (dB) | Log-ratio gradient norm |
|---|---:|---|---:|
| warm · `iteration_cap` | 900 | [31.199736385, 31.200736262] | 1.145e-2 |
| second · `limited_model_gain` | 113 | [31.950181494, 31.951181070] | 3.211e-2 |
| ridge · `limited_model_gain` | 93 | [32.303440906, 32.304043566] | 6.092e-3 |
| refined · `limited_model_gain` | 197 | [32.912166716, 32.913164871] | 1.750e-3 |
| tracked · `iteration_cap` | 217 | [33.083698299, 33.083700797] | 8.113e-4 |
| local · `residual` | 142 | [33.128688219, 33.128690720] | 1.394e-10 |
| fixed · `first_order` | 1 | [33.128690718, 33.128690720] | 2.485e-15 |

Counts are stage-specific. The working-set budget includes resets and exchanges, while the final equality solve counts active-set updates. The last row adds one accepted equality update. The gradient column uses the stage model. The following independent check uses the stored angular witnesses and re-evaluated fields. The selected design is `floor851_fixed`. Its weighted log-ratio complementarity proxy is 2.865e-10, with gradient norm 7.401e-15. For the unlogged ratio, the corresponding values are 5.889e-7 and 1.539e-11. The continuous checks bound the complementarity proxies above by 3.024e-10 and 6.308e-7, respectively. A conservative upper bound is not an exact residual.

The physical state has slots `18, 0, 1, 20, 4, 8, 23, 9, 10`. The weakest protected echo is 4.02500727 at zero-based target 7. The lowest single-PRI SINR across all targets is 6.00315803 dB at target 7. Its two grid PSLRs, each minimized over the nine targets, are 33.12869072 and 33.12869072 dB.

The comparison found a maximum wrapped SINR-state phase change of 2.775e-17 rad, a maximum schedule-weight change of 0 and a relaxed SINR change of 0. The archived and fresh strict iteration histories agree in the recorded per-sweep lengths and exits. Across 8 matched contrast and phase stages, the largest wrapped phase change was 2.775e-17 rad. The maximum absolute grid-score difference was 0 dB. Slot choices agree. Only the `tracked` stopping label changed, as expected from its fixed budget. The final difference interval is [-0.00000000128, 0.00000000128] dB.

## 中文复算说明

在仓库的 `replay/origins/mis` 下执行 `python -B regenerate/fresh_sector.py all sector-run`。程序按随机流生成第 851 个初值，完成该起点的 SINR 求解、固定九个偏移量、主瓣功率保底优化、连续角域检查和两组图表导出。该起点来自早先的筛选，本次只验证这一条完整求解链。若使用 `--from-witness`，则直接读取已公布的 SINR 相位和松弛调度，省去第一段求解。需要与已发布记录逐级核对时，在生成完毕后执行 `python -B regenerate/fresh_sector.py compare sector-run`。

此次从头计算得到的保底设计为 `floor851_fixed`。最弱连续扇区峰旁瓣比为 [33.128690718, 33.128690720] dB，九方向最小单周期 SINR 为 6.003158 dB。连续区间只约束这组相位和位置的实际最差旁瓣。离散网格上的高分本身不保证没有漏峰，求解器触及迭代上限也不代表已经收敛。

## Rechecking the exact public solver

The [original six-stage run](scope.json) used a local copy of the strict solver. Its `run.py` also retained one list of start records inside `ris_baselines`. That routine is not called for the protected sliding design. The other five inputs match the public files exactly.

The [separate check with the public sources](public-seed.json) records all six Git blob IDs, source digests and the SHA-256 of the numerical input passed to the angular calculation. A new start from the public settings repeated all 30 outer iterations, with 3,317 stored inner entries. Its complete `selections.json`, including phases, weights, residuals, slot choices and the retained iteration history, was byte-identical to the one used by the original six-stage calculation. Only the program fingerprint changed. This checks the input to the following five stages. It does not count them twice.

From `replay/origins/mis` use a fresh directory as follows.

~~~sh
python -B regenerate/fresh_sector.py start public-check
python -B regenerate/check_seed.py public-check
~~~

Run `python -B regenerate/check_seed.py` without a directory to verify the recorded comparison and [saved state](public-selection.json) with a separate scalar sum over 9 directions, 25 locations and 400 cells. Check against the recorded versions of Python and the numerical libraries if phase or iteration hashes change.
