# 从几何和种子重算 MIS 感知图 2、3、5、6

[English](#independent-replay-of-sensing-figures-2-3-5-and-6) · [完整入口](../README.md) · [模型](../../ECHO.md) · [感知推导](../../sensing-theory/README.md)

只需重画已存设计时可用[图集入口](../../../../redraw.py)。本实验把两种增益归一化下的全部相位和位移从头求出。求解只读取[几何设置](../../../../strict/validation/mis-sensing-closed-20261229/settings.json)的第一个场景。原有筛选、终点、图表只在新计算完成后进入比较。

## 命令

在完整仓库的 `replay/origins/mis/regenerate` 目录执行。安装仓库指定的 NumPy、SciPy，先固定单线程，在全部阶段保持同一套数值库。开始前应使用新目录名 `paths-run` 和 `local-check`。以下用 PowerShell 设置环境变量，在其他系统上设置同名变量。

~~~powershell
$env:OPENBLAS_NUM_THREADS="1"
$env:MKL_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
~~~

~~~sh
python -B fresh_paths.py screen paths-run
python -B fresh_paths.py leaders paths-run
python -B fresh_paths.py follow paths-run --mat
python -B fresh_paths.py repair paths-run
python -B fresh_paths.py figures paths-run
python -B independent-echo/compare_paths.py paths-run --output local-check
~~~

`screen` 和 `follow` 支持整块分段。例如 `--first 0 --last 1` 处理第 0 块。每一阶段均须完整覆盖半开区间 $[0,188)$ 才能进入后续阶段，分段之间不要更改种子、块边界或求解器。每次 `follow` 都加 `--mat`，已完成的块不能重复提交。不要并发写同一目录。若不导出相位，省略 `--mat` 并在比较命令中追加 `--examples-only`，此时仅能物理重算保留的代表终点和未通过终点。

独立 MATLAB 复算在相同目录运行，使用单计算线程。这里必须向 [check_all](../../allstarts/check_all.m) 显式传入本次新产生的文件列表。

~~~matlab
addpath('../allstarts')
d = dir(fullfile('paths-run','mat','block-*.mat'));
assert(numel(d)==188)
files = arrayfun(@(r) fullfile(r.folder,r.name),d,'UniformOutput',false);
q = check_all(files);
assert(q.designs==12000 && q.trials==12000 && q.first==0 && q.stop==6000)
assert(max(q.max_errors)<1e-7)
disp(q)
~~~

若暂时没有运行完整计算，使用下面的短命令校验本目录摘要与仓库中保留的公开记录。它重算已公开的相位示例、所有修复终点和图表坐标，核对分块指纹。完整的 12,000 个相位向量只在本地的 MAT 交换文件中可取，短命令无法重新核验未公开的向量。

~~~sh
python -B independent-echo/compare_paths.py --require-match
~~~

## 哪些量独立检查过

1. [输入](scope.json)包含 20×20 和 16×16 阵面、波长的三分之一间距、30 dBm、九个方向和两套系数。单 PRI 使用 $\kappa=10^{-73.88/10}$，恢复系数使用 $\kappa=(0.04\times0.0016)^2/0.001$。每个系数使用相同的 6,000 个起点。187 个块各 32 个起点，末块 16 个。试验编号从 0 开始。每次先消耗 225 个历史位置随机数，再生成 656 个相位。新算法直接在 25 个整数位移中选择，不把历史位置随机数当作松弛变量。独立连续递推的整数序列与逐块跳转和求解器的相位输入分别核对。
2. [短程筛选](../../ensemble.py)保留 30 轮外迭代，每轮至多 8 步内更新。当前可行值、历次最优可行值和用于刻画最弱目标的辅助标量分开保留。[逐起点延续](../../allstarts/refine_all.py)重放原分块并检查每个起点的筛选值。376 个块内领跑者直接复用本次运行算出的延续结果，其余起点全部按同一规则继续。先至多 900 步拟牛顿更新，未通过者再获至多 80 步曲率更新。[补算](../../allstarts/terminal.py)只对仍未通过的终点按 400、900、400 的上限依次继续，通过即止。所有有限预算结果照常计入。
3. [独立功率和导数](batch_inputs.py)逐个位移显式叠放阵面。记 $F_{ks}$ 为方向 $k$、位移 $s$ 的复场，$p_{ks}=\kappa |F_{ks}|^4$，$D_{ks}=1+\sum_{j\ne k}p_{js}$。先查每个方向的已选位移 $s_k$ 是否达到 $\max_s p_{ks}/D_{ks}$。在选定位移上计算 $f_k=\log(p_{k s_k}/D_{k s_k})$。设 $a_{ks}=w_k\mathbf{1}_{s=s_k}$，$w$ 是单纯形乘子。将同一位移上的有用项和干扰项合并，可得加权对数目标对每项功率的导数

$$
\frac{\partial\sum_k w_k f_k}{\partial p_{js}}
=\frac{a_{js}}{p_{js}}-\sum_{k\ne j}\frac{a_{ks}}{D_{ks}} .
$$

未选中的第一项按零处理。若相位 $x$ 在该方向上贡献的场为 $v$，则 $\partial p_{js}/\partial x=-4\kappa |F_{js}|^2\operatorname{Im}(\overline{F_{js}}v)$。第一层对 25 个位移求和，第二层只取各位移的重叠单元再求和。检查对数最低值、相位梯度二范数、加权松弛量和离散位移最优性。停止阈值是梯度范数至多 $10^{-5}$ 且 $\sum_k w_k(f_k-\min_i f_i)\le 10^{-6}$，物理重算容差 $10^{-7}$ 独立于停止阈值。证据针对给定位移分支的一阶条件。它不能排除其他局部解或离散并列分支的改善。

4. [图表核对](inspect_tables.py)覆盖 9 个 CSV。图 2 是解析二次相位。图 3 同时报告筛选和最终选中设计。单程增益图按 91×361 网格检查最大功率和归一化，网格最大值不构成连续角域上界。图 5、6 始终描述前 30 轮，独立检查按起点加权的对数轨迹、线性均值及显示变换。线性正违约量在每条轨迹上先取正部再求均值。显示中的对数下限不改动 CSV 原值。图 4 的扇区目标及保护条件另见[连续角域试验](../SECTOR.md)。

## 结果和复算边界

本次测试使用 Python 3.12.16、NumPy 2.3.5、SciPy 1.18.1 和 MATLAB R2022b。以下数值为九个目标中的最小 SINR，单位 dB。括号内是零基起点编号。

| 归一化 | 图 2 解析相位 | 图 3 筛选 | 图 3 全起点延续 |
|---|---:|---:|---:|
| 单 PRI | 0.805007 | 17.945220（3071） | 18.088470（2993） |
| 恢复的系数 | 13.312081 | 36.315417（3777） | 37.061660（237） |

短程排序只保留第 1 名会漏掉两个最终胜者。它们在短程解中分别排第 4、317。两套模型中有 63/188、100/188 个块的首位发生改变。两套系数同时影响有用信号和目标间干扰，应在同一行内比较设计的变化。

单 PRI 在等预算下有 5,975 个终点满足判据，剩余 25 个补算后全部通过。恢复系数下等预算的 6,000 个终点全部通过。短程重放的各项已记误差均为零。对 12,000 个新向量，Python 独立重建最大绝对误差低于 $1.17\times10^{-14}$，MATLAB 低于 $1.02\times10^{-14}$。补算终点由 Python 验证。公开基准保留 401 个等预算向量，可直接重算。图表坐标重算的最大绝对差低于 $2.48\times10^{-10}$，按各列原单位计。

对照本仓库已有实验，全部起点的筛选、延续、补算后分数及等预算位移、乘子、停止标志均相同。所有 23 份图表文件的文本相同。唯一记录差异见 [curvature.json](curvature.json)。第 144 块恢复系数的第 4635 号起点在曲率更新后的自然对数值同为 8.358090855323496。换算后的 `after` 为 36.29872737713024 和 36.29872737713025 dB，相差一个浮点间隔。因此曲率记录有 187/188 块指纹相同。[逐字段核验](curvature_delta.py)只替换该标量就能重建新指纹，包含相位在内的其余字段均不变。

- [blocks.csv](blocks.csv) 的每行对应两种系数的同一块。流指纹取 881 个原始整数乘实际起点数，按无符号 32 位小端存放。交换指纹对两模型依次排列的 688 列矩阵按小端双精度行序取 SHA-256，不包含 MAT 文件头。其余指纹取排序键的紧凑 JSON，去除筛选计时，按块和模型整理领跑者及曲率补算。没有触发曲率更新的状态记为空。
- [plots.csv](plots.csv) 核对 14 个 SVG 和 9 个 CSV 的 UTF-8 文本，统一为 LF 换行。[summary.json](summary.json) 保留两次实验的统计、差异、配套文件指纹和独立误差，[native.json](native.json) 是 MATLAB 对本次全部等预算终点的检查。公开基准不含所有终点相位，所以相位只比较双方都有的记录，公开的分数、权重、位移和停止标记则逐一对照。
- `--require-match` 只允许自然对数和其余字段均相同、派生 dB 值相差最多四个浮点间隔的情形。本次通过。`--require-exact` 要求所有可比记录的规范化指纹相同，因此在本次对照中会按预期报错。不同后端可能改变局部分支和胜出编号。未达到该严格复现等级时先核对物理残差和共同起点下的目标值，再解释差异。判据不以论文图上的读数为准。

## Independent replay of sensing Figures 2, 3, 5 and 6

Run the commands above from `replay/origins/mis/regenerate` in a complete checkout. Use the repository's NumPy and SciPy versions, one BLAS thread and the same backend throughout. Start with a new directory. The [driver](../fresh_paths.py) reads the first geometry in [settings](../../../../strict/validation/mis-sensing-closed-20261229/settings.json) and derives all phases, schedules and solver histories from the portable stream. Reference data enter only after the new experiment is complete.

The intervals for `screen` and `follow` are zero-based and half-open. For example, `--first 0 --last 1` selects block zero. Complete all 188 blocks in each stage. Export every continuation with `--mat` for the independent MATLAB check. Supply its full list of new files to `check_all`. The `--examples-only` comparison is available for a run made without MAT files. It cannot reconstruct the omitted phases. The command without a path validates the compact release records and the publicly retained examples. Use `--require-match` to permit at most four floating-point spacings in the derived dB field with all other comparable records unchanged. Use `--require-exact` for identical normalized common records.

Both coefficients use the **same 6,000 starts**. The 30-sweep control uses at most eight inner updates per sweep. Every trial receives the same continuation rule, up to 900 quasi-Newton steps and up to 80 curvature steps on a missed stop. Reuse of the 376 newly computed leaders avoids duplicate work. Only the remaining misses receive up to 400, 900 and 400 additional steps, stopping when the checks pass. Reported stopping tests concern the selected branch and provide no guarantee of global optimality.

An independent checker forms all 25 physical apertures. It differentiates the weighted log SINR by grouping target and interference sensitivities at each shift, using the formula above. The four reported absolute errors, in order, cover minimum log SINR, weighted gradient norm, weighted slack and discrete optimality. The physical tolerance is $10^{-7}$. The stopping thresholds are $10^{-5}$ for the gradient norm and $10^{-6}$ for slack. MATLAB separately reconstructs all uniform-budget endpoints. Python also checks the additional repair states.

The tested stack was Python 3.12.16, NumPy 2.3.5, SciPy 1.18.1 and MATLAB R2022b. The table above gives minimum SINR in dB for the analytical, screening and fully refined designs in that order. Parentheses give zero-based trial IDs. The final single-PRI design reached **18.088470 dB** from trial 2993. The recovered coefficient gave **37.061660 dB** from trial 237. Compare designs within the same normalization. The winners ranked fourth and 317th at screening. In 63 and 100 of the 188 blocks respectively, continuation changed the best trial.

The uniform checks passed on 5,975 single-PRI and 6,000 recovered-coefficient endpoints. The 25 remaining cases all passed after repair. Independent maximum errors over all 12,000 uniform vectors were below $1.17\times10^{-14}$ in Python and $1.02\times10^{-14}$ in MATLAB. The reference retains 401 uniform vectors. The two experiments agreed on every reported score, uniform schedule and multiplier, and stopping flag. All 23 figure files had matching text.

The [single differing curvature record](curvature.json) is trial 4635 in block 144 under the recovered coefficient. Its natural-log return was identical. Only the derived `after` value changed by one floating-point spacing, from 36.29872737713025 to 36.29872737713024 dB. [Replacing this field alone](curvature_delta.py) recovers the new record digest. Accordingly `--require-match` passes and `--require-exact` rejects the comparison.

The nine tables are tested directly. The analytical design, short-budget winner and final winner have separate labels. The one-way gain maxima are sampled on a 91 by 361 mesh. They do not bound the continuous sector. Figures 5 and 6 describe only the 30 screening sweeps. Linear quantities are computed before averaging. See the [separate Figure 4 experiment](../SECTOR.md) for the protected continuous-sector design.

Each [block row](blocks.csv) includes SHA-256 digests of the little-endian unsigned 32-bit stream, the new 688-column little-endian float64 exchange matrix in row order, and each normalized JSON record. Screening time is excluded. Leader packets are regrouped by block and coefficient. Missing curvature records use a null placeholder. [Plot hashes](plots.csv) cover UTF-8 figures and tables with LF endings. All reported scores, schedules, weights and flags are comparable. Only jointly available phases can be compared against the published reference. Differences caused by numerical libraries should be assessed using physical checks and paired values before interpreting changes in the winning trial.
