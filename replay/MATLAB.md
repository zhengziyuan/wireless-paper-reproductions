# Checking saved results with MATLAB

[Replay guide](README.md) · [MATLAB entry point](verify_native.m) · [Figure inventory](coverage/README.md)

从 `replay` 目录运行 `r = verify_native();`，可用基础 MATLAB 离线核查六篇论文的部分数值记录。下面列出实际检查范围。脚本从仓库读取复数波束、几何参数、逐用户记录和终止信息，不需要 Python、CVX、编译器或论文原图。它会检查保存的失败是否与计算一致。检查通过仍可能意味着论文曲线有偏差。

The [movable-array replay](origins/ma/README.md) includes a small two-design archive check, a grid check of 26,000 rates, a slow-update replay across ten trajectories and a conditional-rate comparison. See `r.two_timescale_ma` after running the suite. The [rotatable-array replay](origins/isac/README.md) verifies one stored channel in each of 450 configurations and 1,000 rows of the random-input bank. The full offline validation of all 45,000 principal and rear-response endpoints has its [own report](origins/isac/matlab.json).

The [signed-direction downlink study](origins/coop/updated/README.md) reconstructs 960 three-satellite designs and 192 single-satellite alternatives. In `r.cooperative_satcom.signed`, the residuals compare the six user SINRs, power and leakage at fixed saved states. For [ISAC candidate refinement](origins/isac-polish/README.md), `r.rotatable_isac.refined` reconciles the 16,210 transferred entries and checks the fields before and after the first transfer per nonempty target, 732 states. The complete offline field checks have separate [before and after](origins/isac-polish/native.json) and [additional selections](origins/isac-polish/rescan-native.json) records.

The [matching-beam restart study](origins/coop/spherical/pool/finish/matching-bound/continuation/README.md) checks the actual returned phases as well as distinct best trials. `r.cooperative_satcom.mr_stops` covers 492 controls, 2,952 user SINRs and the angular stationarity decisions. This step reconstructs the geometry and power equations from the saved commands. It does not need to call the Python optimizer.

For the [assigned outage limits](origins/hotspot/risk-target/README.md), run `report = check_risk();` separately from `origins/hotspot/risk-target`. This contribution is outside `verify_native`. It independently checks 6,750 probabilities at the original powers and both sides of two numerical brackets, using a counting method.

The integrated visibility check passes the data directory and the boundary selector separately to `check_angles`. An earlier integration attempt passed the selector as the folder and stopped. The corrected suite completed in base MATLAB R2022b.

## Quick start

From the repository root run

```matlab
cd replay
r = verify_native();
disp(r.hotspot_satcom)
```

In the same directory, run one paper with its full ID, for example

```matlab
r = verify_native('rotatable-isac');
disp(r.rotatable_isac.direct)
```

[The full R2022b report](matlab-record.json) covers all six papers. The largest scaled error in the 11,200 fixed direct ISAC endpoints is below 6.70 × 10⁻¹². For 63 earlier endpoints the complete W block history is unavailable. The report preserves this count. The function reads the checked-in source and data under this directory. Each paper has its own checks. Each call restores the MATLAB path even when a numerical assertion fails. Run it in a clean MATLAB session. The scripts avoid new optimizer runs and write no result files. For a separate integrity check of all files use `python -B replay/verify.py --files-only` from the repository root.

## Checks of the revised studies

The compact verifier reads numerical states from the release. It reconstructs physical quantities and checks the stated finite budgets. A separate optimization in MATLAB is available for the sliding-surface communication study. A MATLAB field check of a Python design answers a different question from running the solver again.

| Study | What the default MATLAB call verifies | Further calculations |
| --- | --- | --- |
| [Satellite hotspots](origins/hotspot/INSTANT.md) | Rebuild received powers, protection decisions, frame statistics and continuation trials. Check 10 phase-independent power bounds, 37 pitches, the 29 service slots, 567 group choices and 511 subsets. The [common-command check](origins/hotspot/pitch/static/README.md) adds 21 curves and two transition brackets. | [Recompute from the input bank](origins/hotspot/replicate/independent/README.md) and [repeat the protected-user analysis](origins/hotspot/theory/README.md). The +3 dB admission test uses the absolute threshold, including after phase changes. |
| [Cooperative satellites](origins/coop/propagation/README.md) | Check each of 1,152 designs in the main geometry and two controls, 152 refinement paths at 24 settings under two input conventions, 1,536 [mounting controls](origins/coop/mount/README.md) and eight endpoints after a price restart or separation step. The [height study](origins/coop/elevated/README.md) adds 768 endpoints and two intermediate controls. The [finite-distance study](origins/coop/spherical/MATLAB.md) adds 1,152 endpoints and another 1,152 with pooled starts, plus 480 matched endpoints. Evaluate all 216 AP bound cases and 120 [refined matched-beam designs](origins/coop/spherical/pool/finish/matching-bound/README.md), including the single-satellite price partitions. | Use [source-only solving](origins/coop/guarded/README.md) to rerun power and phases. [Refinement](origins/coop/polish-figures/README.md) has separate timing and stopping records. |
| [Movable antennas](origins/ma/README.md) | Recompute 61,000 local design checks, the first of the new fading samples at both sites for 61 settings and 50 layouts, 4,400 integrated equal-power scores, and four layouts with 2,816 initial scores and 88 refined choices. Check [grid](origins/ma/fullgrid/README.md) and [continuous](origins/ma/restart/README.md) designs. Check 11 [aperture cases](origins/ma/inverse/aperture/README.md) and 352 masks on a subset of layouts. | The [fading report](origins/ma/robust/README.md) includes full sample checks. For every [geometry-only start](origins/ma/inverse/MULTISTART.zh.md), run `check_multistart(0:99,true)` from `origins/ma/inverse`. |
| [Rotatable arrays](origins/isac-kkt/README.md) | Check 39,000 joint selections and 1,170 witness checks. Recompute the 1,831 new [incoming and outgoing pairs](origins/isac-kkt/receiving/README.md), the compatible exchanges and each follow-up round. Test illumination, angle quantization, and all 600 [fixed-pose sector designs](origins/isac-kkt/sector/README.md). The [coupled-angle check](origins/isac-kkt/receiving/coupled/RUN.md) samples 28 keys. Independently evaluate 3,600 cold and 2,400 additional starts in the [bridge model comparison](origins/isac-kkt/bridge/README.md), including 185 two-path mismatch tests. The [continuation check](origins/isac-kkt/bridge/continuation/README.md) adds 18,000 scores. One of 660 perturbation comparisons differed at a numerical cutoff before continuation. The final checks agreed. | Angular summation is repeated for 12 first-pass states and six strict states by default. Run `check_solid(0,600,true)` and `check_interval(0,600,true)` from `origins/isac-kkt/sector` for all integrations. Use [regeneration](origins/isac-kkt/regeneration/README.md) for the large complex state exchanges. |
| [Sliding surface, communication](origins/mis/LINKS.md) | Evaluate 930 channel and setting records, 859 independent MATLAB results, 1,000 relaxed starts, 14 two-direction cases, 127 stationary controls and 4,266 travel-constrained values. For [joint path and phase design](origins/mis/travel/joint/README.md), check 2,115 controls before and after the extra optimization. | Follow the [rebuild sequence](origins/mis/regenerate/README.md) to rerun the [independent MATLAB solver](origins/mis/independent/README.md). The separate rows include additional comparisons outside the basic 859 jobs. |
| [Sliding surface, sensing](origins/mis/ECHO.md) | Check 300 echo states, both 12,000-trial [restart records](origins/mis/allstarts/README.md), continued designs, power normalization, local and sector checks, and 592 [phase offsets](origins/mis/sensing-theory/README.md). Rebuild [the two propagation legs](origins/mis/illumination/README.md) for 810 electronic and 48 sliding designs with plane waves, and 540 electronic and 48 sliding designs at finite distance. | [Generate the paths](origins/mis/regenerate/README.md) before comparing the [two coefficient conventions](origins/mis/regenerate/SECTOR.md). The two start records reuse the same initial conditions. |

The native checks compare physical fields, selected designs and numerical inequalities. Use Python to repeat the integer interval proofs for [satellites](origins/coop/spherical/pool/finish/matching-bound/interval/README.md), [movement budgets](origins/mis/travel/joint/interval/README.md) and [quantized sensing](origins/mis/illumination/ceiling/README.md).

## Earlier checks also retained

| Paper ID | Inputs and checks |
|---|---|
| `mis-communications` | Ten [retained beam designs](strict/validation/mis-communications-20261229/README.md). Rebuild fields and angular curves, the binary minimum and the projected stopping measure. |
| `mis-sensing` | [Three selected starts](strict/validation/mis-sensing-fig3-20261229/README.md), including two caps. Check the [90 defined closed forms and 2 singular cases](strict/validation/mis-sensing-closed-20261229/README.md), 58 further settings and 212 v1 SINR readings under the single-PRI assumption. The 140 excesses here use the looser bound. The separate [position test](strict/validation/mis-sensing-closed-20261229/pairs/README.md) excludes 145. |
| `rotatable-isac` | [27 available diagnostic states and line searches](strict/validation/rotatable-isac-20261229/README.md), 186 utility identities, and all 106 trade-off markers. Rebuild [5,600 distinct direct endpoints per language](strict/validation/rotatable-isac-20261229/weights/README.md) from the path directions and gains. Check power, rate, pattern error, utility, means, standard errors and each available block history. |
| `two-timescale-ma` | [Figures 19 and 20](strict/validation/two-timescale-ma-20261229/sets/README.md). Read all 2,600 grid and geometry pairs and classify 5,200 pairs of selected arrays for MRT and ZF. Recheck index order, candidate counts, nested-grid scores, means, standard errors and plotted differences. The exhaustive ranking itself belongs to the separate search code. |
| `cooperative-satcom` | [2,256 aggregates](strict/validation/cooperative-figures-20261229/README.md) across both languages and 36 timing bars. The original computer timings are historical data. The [six-user study](origins/coop/README.md) checks 3,724 designs in two angle conventions, 192 designs for an alternative 4 × 12 aperture and the two phase increments in eight single-satellite geometries. |
| `hotspot-satcom` | [Figure 10, case 13](strict/validation/hotspot-fig10-case13-20261229/README.md). Check six Python starting runs in MATLAB, including projector spectra, SINR, power, phase derivatives and quadratic-transform tightness. Also compare both [Figure 7 label assignments](strict/validation/hotspot-instantaneous-20261229/factor-ten/README.md) against the published numbers. On the [recovered layouts](origins/hotspot/README.md), solve 63 restricted direct cases by bisection. Rebuild 165 selected designs and 165,000 paired trials, 33 admission solutions and 21 exclusion certificates. |

For sample generation, complete optimization, compiled accelerators and checks that require exchanging solver inputs between Python and MATLAB, follow each paper's linked guide. The [per-figure inventory](coverage/README.md) keeps these tasks separate from the checks in this entry point.
