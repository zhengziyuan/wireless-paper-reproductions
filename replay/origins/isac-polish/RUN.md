# Run and audit the supplementary experiment

Use this directory together with its sibling [isac](../isac/). Keep the primary study unchanged. The scripts use the same [Python dependencies](../../requirements.txt) as the primary experiment. Archived numerical work used single-threaded linear algebra. MATLAB R2022b with no additional optimization toolbox is sufficient for independent checks.

## Check the release or solve one transferred example

From this directory run

~~~sh
python -B test_polish_origin.py
python -B test_polish_origin.py --deep
python -B run_refinement.py example 42 --exchange sample.mat
python -B transfer_charts.py
python -B transfer_charts.py --output redrawn
~~~

The standard test rebuilds the primary selection and transfer statistics, checks every paired score and verifies the archived MATLAB receipts. It independently evaluates the first transferred channel of each of the 366 nonempty settings, before and after the pass, along with its original source. For power-sensitive targets it also reconstructs wanted and interfering power from those beams. The test checks the additional comparison and every SVG. The deeper test rejects perturbed inputs and performs six fresh one-channel searches. The example command runs one new search with an optional local MAT exchange. Destination 42 is the dual-rotation case at 30 dBm with $b=2$ and $\rho=10$.

The chart renderer uses only the standard library, [drawing.py](../isac/drawing.py) and four numeric files. It checks byte identity by default. The output command writes a new set of figures to an unused charts folder.

For an independent check, in MATLAB from the same directory run

~~~matlab
audit = review_transfers();
disp(audit.peak)
disp(audit.rescan)
live = verify_states('sample.mat');
disp(live.peak)
~~~

The first command independently reconstructs the target rate and NMSE for every selected start using source scores, recomputes the 390 setting means, checks the stopping flags and rescans the additional candidate scores. It evaluates physical fields and projected derivative diagnostics on 732 public representative states. The final two states come from the live exchange. The [archived MATLAB result](native.json) covers all 32,420 before and after states. It was computed before compression. Rechecking the representatives alone samples those states.

## Rebuild from fresh beam matrices

Use a fresh directory for each trial. Start in this directory.

~~~sh
python -B ../isac/rebuild.py all ../primary-run --mat
python -B run_refinement.py study ../primary-run ../target-pilot --pilot --mat
python -B run_refinement.py study ../primary-run ../target-one --id 42 --mat
python -B run_refinement.py study ../primary-run ../target-run --mat
python -B transfer_charts.py --source ../target-run
~~~

The first command runs the entire physical study, including historical diagnostics that read `isac/reference-v2.json`. To omit those diagnostics, **replace only that command** with the following block. Run either route once, then execute the remaining commands beginning with `run_refinement.py` from this directory.

~~~sh
cd ../isac-kkt
python -B -m regeneration.primary ../primary-run
cd ../isac-polish
~~~

The [channel-only route](../isac-kkt/regeneration/README.md) writes the same required input format, including complex matrices. The fresh state files are necessary for a full experiment. The primary CSVs omit most complex beam matrices. The pilot and single-ID commands are optional smaller checks on the new primary run. A destination with no eligible transfer requires no extra steps. The full target command first checks the candidate bank, then uses a single pass per transferred start. It writes the tables, representative examples, additional signal components, secondary comparison and all charts. The pilot configurations also occur once in a full run. Do not add pilot counts to the full counts. This stage supplies a starting bank for the [first joint selection](../isac-kkt/README.md). The [combined figures](../isac-kkt/receiving/final/README.md) include additional optimization at the receiving settings.

For a new MATLAB check over **every** fresh before and after state, use the primary verification routine on the local exchange files.

~~~matlab
addpath('../isac','-begin');
files = dir('../target-run/exchange/*.mat');
paths = arrayfun(@(x) fullfile(x.folder,x.name),files,'UniformOutput',false);
audit = verify_states(paths);
disp(audit.count)
disp(audit.peak)
records = dir('../target-run/exchange/after-*.mat');
after = arrayfun(@(x) fullfile(x.folder,x.name),records,'UniformOutput',false);
rescored = review_rescan(after,'../target-run');
disp(rescored.peak)
~~~

The last command takes the newly optimized matrices selected at other settings, applies the actual amplitude scaling and evaluates fields and derivatives at the receiving configurations. It reads after-only exchange files from the very same target run. The released [MATLAB record](rescan-native.json) documents the same check on the archived search.

For a full rebuild, the native state count should be twice the new transfer count. The released tests check the archived configuration and its specific counts. Fresh searches need not have the same history under different BLAS implementations or floating-point tie breaks. Reuse the same prepared primary directory to compare destination-search changes without introducing another realization of the underlying optimizer.

## How files connect

| File | Meaning |
|---|---|
| [policy.json](policy.json) | Configuration order and the single target-domain search policy |
| [scores/](scores/) | One row per transferred channel. The setting ID is zero-based and the channel seed is one-based |
| [examples/](examples/) | First transferred channel per nonempty target. Original beam and before/after states. Complex arrays are paired flattened real and imaginary rows, in Python row order |
| [signals/](signals/) | Desired powers for two users followed by both interference powers, excluding thermal noise, on the new designs in the only family with a power sweep |
| [summary.json](summary.json) | Stop and constraint checks, changed inputs, gain thresholds and derivative diagnostics |
| [settings.csv](settings.csv) | The 390 unique physical settings, with 100-channel means, standard errors and paired differences |
| [axes.csv](axes.csv) | The same results mapped to each plotting coordinate, including repeated configurations |
| [methods.csv](methods.csv) | Within each axis and scheme, gain including unchanged designs and conditional on changed designs |
| [pairs.csv](pairs.csv) | Matched-channel difference of dual rotation minus the named reference scheme before and after the extra pass |
| [native.json](native.json) | MATLAB componentwise errors and scores on full batches. IDs start at 2000 before and 3000 after, plus the destination ID |
| [fields/](fields/) | Full physical scores and three derivative residuals whenever a newly refined state is chosen at a different destination |
| [rescan-fields.json](rescan-fields.json) | Diagnostic quantiles for these additional transfers, before any further optimization |
| [rescan-native.json](rescan-native.json) | MATLAB field checks for every such case, with IDs starting at 4000 plus the destination ID |
| [rescan.json](rescan.json) | Order checks before and after the second finite comparison, plus the cost of that comparison |
| [rescan-sources.csv](rescan-sources.csv) | Final witness for every destination and seed. Codes below 390 identify an original state. Codes from 1000 to 1389 identify a refined state at code minus 1000 |
| [rescan-settings.csv](rescan-settings.csv), [rescan-axes.csv](rescan-axes.csv), [rescan-pairs.csv](rescan-pairs.csv) | Results after testing both solution banks. Gains in the first two tables are relative to the direct extra pass |

Within a score row, `independent` is the original target utility. `before_*` comes from the source re-evaluated at the target. `after_*` describes the final retained design. `source_stop` was measured under the source objective. `stop` is the new objective stop. `last` and `small` record final relative gain and the consecutive count. `calls` counts line trials, `misses` counts exhausted searches, `restricted` counts angle holds, and `dropped` counts discarded curvature pairs. `attempt_delta` is measured before the round-off safeguard. `retained` flags restoration of the starting arrays. Additional overlap safeguards appear in the example files for the corresponding setting.

Quantile arrays use 50%, 90%, 99% and maximum in order. The five gain thresholds in the JSON are $10^{-8}$, $10^{-3}$, 0.01, 0.1 and 1. Up/down counts use tolerance $10^{-8}$ and count numerical direction. A lower NMSE is preferable.

## 中文复核入口

先在本目录运行 `python -B test_polish_origin.py --deep` 和 `python -B run_refinement.py example 42 --exchange sample.mat`。MATLAB 中运行 `audit = review_transfers();` 复核逐项选择、统计和代表解，再运行 `live = verify_states('sample.mat');` 检查新的两端物理解。需要全量重算时，先按上面的第一条全量命令产生带复波束的主实验，再运行目标设置上的追加求解。不要把示例数量与完整检查数量相加。

同一个设置 ID 可能出现在不同横坐标中。统计独立设置数量应使用 settings.csv。逐图读取曲线请使用 axes.csv。额外候选比较单独存放在 rescan 系列文件中。原主实验和本实验采用相同的信道编号。
