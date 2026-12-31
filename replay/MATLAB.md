# Checking saved results with MATLAB

[Replay guide](README.md) · [MATLAB entry point](verify_native.m) · [Figure inventory](coverage/README.md)

从 `replay` 目录运行 `r = verify_native();`，可用基础 MATLAB 离线核查六篇论文的部分数值记录。下面列出实际检查范围。脚本从仓库读取复数波束、几何参数、逐用户记录和终止信息，不需要 Python、CVX、编译器或论文原图。它会检查保存的失败是否与计算一致。检查通过仍可能意味着论文曲线有偏差。

The [movable-array replay](origins/ma/README.md) includes a small two-design archive check, a grid check of 26,000 rates, a slow-update replay across ten trajectories and a conditional-rate comparison. See `r.two_timescale_ma` after running the suite. The [rotatable-array replay](origins/isac/README.md) verifies one stored channel in each of 450 configurations and 1,000 rows of the random-input bank. The full offline validation of all 45,000 principal and rear-response endpoints has its [own report](origins/isac/matlab.json).

The [signed-direction downlink study](origins/coop/updated/README.md) reconstructs 960 three-satellite designs and 192 single-satellite alternatives. In `r.cooperative_satcom.signed`, the residuals compare the six user SINRs, power and leakage at fixed saved states. For [ISAC candidate refinement](origins/isac-polish/README.md), `r.rotatable_isac.refined` reconciles the 16,210 transferred entries and checks the fields before and after the first transfer per nonempty target, 732 states. The complete offline field checks have separate [before and after](origins/isac-polish/native.json) and [additional selections](origins/isac-polish/rescan-native.json) records.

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

## Scope

| Paper ID | Inputs and checks |
|---|---|
| `mis-communications` | Ten [retained beam designs](strict/validation/mis-communications-20261229/README.md). Rebuild fields and angular curves, the binary minimum and the projected stopping measure. |
| `mis-sensing` | [Three selected starts](strict/validation/mis-sensing-fig3-20261229/README.md), including two caps. Check the [90 defined closed forms and 2 singular cases](strict/validation/mis-sensing-closed-20261229/README.md), 58 further settings and 212 v1 SINR readings under the single-PRI assumption. The 140 excesses here use the looser bound. The separate [position test](strict/validation/mis-sensing-closed-20261229/pairs/README.md) excludes 145. |
| `rotatable-isac` | [27 available diagnostic states and line searches](strict/validation/rotatable-isac-20261229/README.md), 186 utility identities, and all 106 trade-off markers. Rebuild [5,600 distinct direct endpoints per language](strict/validation/rotatable-isac-20261229/weights/README.md) from the path directions and gains. Check power, rate, pattern error, utility, means, standard errors and each available block history. |
| `two-timescale-ma` | [Figures 19 and 20](strict/validation/two-timescale-ma-20261229/sets/README.md). Read all 2,600 grid and geometry pairs and classify 5,200 pairs of selected arrays for MRT and ZF. Recheck index order, candidate counts, nested-grid scores, means, standard errors and plotted differences. The exhaustive ranking itself belongs to the separate search code. |
| `cooperative-satcom` | [2,256 aggregates](strict/validation/cooperative-figures-20261229/README.md) across both languages and 36 timing bars. The original computer timings are historical data. The [six-user study](origins/coop/README.md) checks 3,724 designs in two angle conventions, 192 designs for an alternative 4 × 12 aperture and the two phase increments in eight single-satellite geometries. |
| `hotspot-satcom` | [Figure 10, case 13](strict/validation/hotspot-fig10-case13-20261229/README.md). Check six Python starting runs in MATLAB, including projector spectra, SINR, power, phase derivatives and quadratic-transform tightness. Also compare both [Figure 7 label assignments](strict/validation/hotspot-instantaneous-20261229/factor-ten/README.md) against the published numbers. On the [recovered layouts](origins/hotspot/README.md), solve 63 restricted direct cases by bisection. Rebuild 165 selected designs and 165,000 paired trials, 33 admission solutions and 21 exclusion certificates. |

For sample generation, complete optimization, compiled accelerators and checks that require exchanging solver inputs between Python and MATLAB, follow each paper's linked guide. The [per-figure inventory](coverage/README.md) keeps these tasks separate from the checks in this entry point.
